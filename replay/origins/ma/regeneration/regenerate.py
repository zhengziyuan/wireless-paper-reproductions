"""Regenerate MA primary figures without reading comparison results."""
from __future__ import annotations

import argparse
import json
import platform
import time
from hashlib import sha256
from pathlib import Path

import numpy as np
import scipy

from make_snapshot import INPUTS, validate_inputs
from source_point import NOMINAL, actuator, changes, keys, point, position_scan
from grid_from_inputs import (divisions, enumerate_rows, grid_tables, orbits,
                              pilot_scores, score_grid, sequence)
from channels import load_bank, require
from curves import panel
import plots

PANELS = {
    "convergence": ((3, 4), plots.convergence),
    "power": ((5, 6), lambda source: plots.main_curves(source, 5)),
    "factor": ((7, 8), lambda source: plots.main_curves(source, 7)),
    "area": ((9, 10), plots.area),
    "users": ((11, 12), plots.users),
    "spatial": ((13, 14, 15, 16), plots.correlation),
    "position": ((17, 18), plots.errors),
}
PILOT = ("p-100-30", "p-6-30", "m-8-100-3", "k-4-40")


def figure_set(request):
    """A shared SVG is regenerated in full, including all of its panels."""
    figures = set(request)
    require(figures and figures.issubset(range(3, 21)), "primary figure number")
    for group, _ in PANELS.values():
        if figures.intersection(group):
            figures.update(group)
    return sorted(figures)


def write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = data if isinstance(data, str) else json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n"
    with path.open("xb") as fp:
        fp.write(raw.encode("utf-8"))


def store_points(root, samples):
    for key, data in samples.items():
        require(key == data["results"]["key"], "point name")
        for group, content in data.items():
            write(root/group/(key+".json"), content)


def store_position(root, scans, reserves):
    for (n, start), case in scans.items():
        write(root/"errors"/f"n{n}-{start:02d}.json", case)
    if reserves:
        write(root/"drift.json", dict(rows=[reserves[n] for n in sorted(reserves)]))


def plot_sweeps(root, figures, samples):
    """The only panel reads here are records just written into the new output tree."""
    corrected = changes(samples)
    source = {}
    for f in sorted(figures):
        if f < 19:
            name = f"fig{f:02d}"
            source[name] = panel(root, f, corrected)
            write(root/"curves"/(name+".csv"), source[name])
    for name, (group, draw) in PANELS.items():
        if set(group).issubset(figures):
            write(root/"plots"/(name+".svg"), draw(source))


def scan_cases(samples, bank, starts):
    result = {}
    for n, key in NOMINAL.items():
        for start in starts:
            require(start in range(1, 51, 10), "position block")
            result[n, start] = position_scan(samples[key], bank, range(start, start+10))
    return result


def grid_commands(root, counts, bank, library, fields, pilot, include_order, progress):
    """Resolve each discrete maximum from its operands, never from a saved shortlist."""
    require(library is not None, "build the local C library and pass --library for grid figures")
    kernel = orbits.library(library)
    grid = root/"fullgrid"
    packets = {}
    for n in counts:
        packets[n] = {}
        for d in ([4] if pilot else divisions(n)):
            progress(f"grid N={n}, D={d}")
            rows = enumerate_rows(n, d, kernel, fields)
            packets[n][d] = rows
            write(grid/f"sets-{n}-{d:02d}.json", dict(n=n, d=d, rows=rows))
    if pilot:
        report = {n: pilot_scores(n, records[4]) for n, records in packets.items()}
        write(grid/"pilot.json", report)
        return
    progress("continuous positions and paired grid scoring")
    history = sequence(bank)
    scores = {n: score_grid(n, packets[n], bank, history[str(n)], include_order) for n in counts}
    for n in counts:
        write(grid/f"checks-{n}.json", scores[n]["checks"])
    for name, content in grid_tables(scores).items():
        write(grid/name, content)


def identity():
    return dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                inputs=INPUTS, layouts=50, paired_draws=10, direction="folded")


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def generate(output, *, figures=None, setting=None, library=None, fields=None,
             pilot=False, include_order=True, progress=print):
    """Start a new run. No path for a previous run or comparison sheet is accepted."""
    began = time.perf_counter()
    validate_inputs()
    if pilot:
        require(setting is None and figures is None, "pilot is a separate experiment")
        sweep, selected, counts = [3, 4], list(PILOT), [4, 6]
    elif setting:
        require(figures is None and setting in keys(range(3, 19)), "primary setting")
        sweep, selected, counts = [], [setting], []
    else:
        sweep = figure_set(range(3, 21) if figures is None else figures)
        selected = keys(sweep)
        counts = [n for n in (4, 6) if 17+n//2 in sweep]
    if counts:
        require(library is not None and Path(library).is_file(), "grid figures require --library")
        if fields is not None:
            for n in counts:
                for d in ([4] if pilot else divisions(n)):
                    require((Path(fields)/f"operand-{n}-{d:02d}.mat").is_file(), "missing MATLAB operand")
    else:
        require(library is None and fields is None, "no grid calculations requested")
    root = Path(output).resolve()
    root.mkdir(parents=True, exist_ok=False)
    bank = load_bank()
    samples = {}
    for key in selected:
        progress("new point "+key)
        samples[key] = point(key, bank)
    store_points(root, samples)
    if 17 in sweep or pilot:
        progress("noisy user observations and guarded actuators")
        measurements = scan_cases(samples, bank, [1] if pilot else range(1, 51, 10))
        reserves = {n: actuator(samples[k], bank) for n, k in NOMINAL.items()}
        store_position(root, measurements, reserves)
    plot_sweeps(root, sweep, samples)
    if counts:
        grid_commands(root, counts, bank, library, fields, pilot, include_order, progress)
    output_files = {p.relative_to(root).as_posix(): digest(p) for p in sorted(root.rglob("*"))
                    if p.is_file()}
    manifest = dict(**identity(), pilot=pilot, settings=selected, figures=sweep,
                    library=digest(library) if counts else None, matlab=fields is not None,
                    ordering=bool(include_order and counts and not pilot),
                    elapsed=time.perf_counter()-began, outputs=output_files)
    # Written only if every requested calculation, guard and chart succeeded.
    write(root/"complete.json", manifest)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="new output directory")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--figures", type=int, nargs="+", choices=range(3, 21))
    selection.add_argument("--key", choices=sorted(keys(range(3, 19))))
    selection.add_argument("--pilot", action="store_true", help="four points and two 4x4 grids")
    parser.add_argument("--library", type=Path, help="locally compiled sets.c for Figures 19 and 20")
    parser.add_argument("--fields", type=Path, help="optional fresh prepare_fullgrid operands")
    parser.add_argument("--skip-order", action="store_true", help="omit exploratory D=3 ordering analysis")
    args = parser.parse_args()
    run = generate(args.output, figures=args.figures, setting=args.key, library=args.library,
                   fields=args.fields, pilot=args.pilot, include_order=not args.skip_order)
    print(f"Completed {len(run['settings'])} settings and {len(run['figures'])} full figures "
          f"in {run['elapsed']:.1f} s")


if __name__ == "__main__":
    main()
