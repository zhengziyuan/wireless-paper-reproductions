"""One explicit stage of the combined ISAC reconstruction.

Run this file directly in a fresh Python 3.12 process. See README.md for
input-only prerequisites. A result is complete only if stage.json exists.
"""
import argparse
import contextlib
import hashlib
import json
import os
from pathlib import Path
import re
import runpy
import sys
import time

HERE = Path(__file__).resolve().parent
ORIGINS = HERE.parents[2]
BASE = HERE.parent / "independent" / "isolate.py"
COLD = runpy.run_path(str(BASE))
need, digest = COLD["need"], COLD["digest"]
ADDITIONS = {
    "selected": "grazing visibility",
    "extension": "gather direction extend overlap precision review scatter",
    "receiving": "scope retune review_reception transfer report_receive",
    "receiving/rounds": "exchange_loop summary_rounds",
    "receiving/corners": "inspect_angles escape active_box recheck box_report",
    "receiving/final": "settle",
}
ROUTINES = {
    "screen": "screened",
    "additional": "paired",
    "destination": "paired",
    "exchange": "offers",
    "rounds": "repeated",
    "corners": "boundaries",
    "merge": "merged",
    "physical": "endpoints",
}
PREREQUISITES = {
    "screen": set(),
    "additional": {"screen"},
    "destination": {"screen"},
    "exchange": {"screen", "additional", "destination"},
    "rounds": {"screen", "additional", "destination", "exchange"},
    "corners": {"screen", "destination", "exchange"},
    "merge": {"screen", "exchange", "rounds", "corners"},
    "physical": {"screen", "additional", "destination", "exchange", "rounds", "merge"},
}


def dump(obj):
    return json.dumps(obj, sort_keys=True, ensure_ascii=True,
                      allow_nan=False, separators=(',', ':')).encode()


def stamp(obj):
    return hashlib.sha256(dump(obj)).hexdigest()


def inventory(stage):
    """Extends the independent study's *input* inventory, never its solutions."""
    src = COLD["files"]()
    for group, names in ADDITIONS.items():
        for name in names.split():
            key = Path("isac-kkt") / group / (name+".py")
            src[key] = ORIGINS / key
    for name in ["fresh_inputs", ROUTINES[stage]]:
        key = Path("isac-kkt/regeneration/combined") / (name+".py")
        src[key] = ORIGINS / key
    need(all(p.is_file() and not p.is_symlink() for p in src.values()), "model files")
    return src


def snapshot(root, stage):
    base = {}
    workers = {}
    for name, source in sorted(inventory(stage).items()):
        raw = source.read_bytes()
        if name == COLD["TITLE_FILE"]:
            # The coefficient and channel programs are unchanged. Use the
            # clarified axis caption even with a pre-publication checkout.
            raw = COLD["run_source"](raw).replace(COLD["RUN_TITLE"], COLD["PUBLIC_TITLE"])
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(raw)
        code = hashlib.sha256(raw).hexdigest()
        need(digest(path) == code, "snapshot copy")
        target = workers if name.stem == ROUTINES[stage] else base
        target[name.as_posix()] = code
    need(len(workers) == 1, "one stage")
    return base, workers


def check_path(file, root):
    absolute = file.resolve()
    need(absolute.is_relative_to(root.resolve()) and file == absolute
         and file.is_file() and not file.is_symlink(), "unlinked file below supplied root")
    return absolute


def permitted(stage, name):
    """Numerical inputs for the first joint selection."""
    if stage == "primary":
        return name == "run.json" or name.startswith(("selection/", "scores/")) and name.endswith(".csv")
    return (name in ("policy.json", "rescan-settings.csv", "rescan-sources.csv")
            or name.startswith(("signals/", "scores/")) and name.endswith(".csv"))


def selection_inputs(options):
    # Ordinary rolling.py directories have the files at their root. The
    # independent interval commands put them under results/.
    sources = {}
    for folder in options.joint:
        for part in (folder, folder / "results"):
            for name in part.glob("run-*.json"):
                key = name.stem[4:]
                need(re.fullmatch(r'[0-9]{3}', key) and int(key) < 390, "local file")
                need(name.name not in sources, "unique joint ID")
                sources[name.name] = check_path(name, folder)
                mat = name.with_name("angular-"+key+".mat")
                sources[mat.name] = check_path(mat, folder)
    need(len(sources) == 780, "390 complete local matrices and diagnostic records")
    return sources


def upstream(options):
    """Resolve and authenticate data without opening any model or plot code."""
    step = options.stage
    prior = {}
    control = {}
    sources = {}
    for p in options.prior:
        path = check_path(p/"stage.json", p)
        record = json.loads(path.read_bytes())
        group = record["stage"]
        need(record["schema"] == 1 and group in PREREQUISITES[step], "unexpected predecessor")
        tag = digest(path)
        need(tag not in control, "duplicate stage receipt")
        control[tag] = path
        prior.setdefault(group, []).append((p/"data", record, tag))
        for name, expected in record["outputs"].items():
            # No charts or plot coordinates are available to a downstream stage.
            if name.endswith(".svg") or name == "coordinates.csv":
                continue
            file = check_path(p / "data" / name, p/"data")
            need(file.suffix in (".json", ".csv") and digest(file) == expected, "predecessor data")
            sources[f"{tag}/{name}"] = file
    need(set(prior) == PREREQUISITES[step], "provide the required predecessor stages")
    need(all(len(q) == 1 for k, q in prior.items()
             if k not in ("additional", "destination")), "one path per completed stage")
    if prior:
        screen = prior["screen"][0][2]
        for group in prior.values():
            for _, record, _ in group:
                need(record["stage"] == "screen" or record["screen"] == screen, "mixed selections")
                for k, tags in record["prior"].items():
                    if k in prior:
                        need(tags == sorted(v[2] for v in prior[k]), "different outputs for "+k)
    local = {}
    if step == "screen":
        for family in ("primary", "transfer"):
            folder = getattr(options, family)
            for p in folder.rglob("*"):
                name = p.relative_to(folder).as_posix()
                if p.is_file() and permitted(family, name):
                    sources[family+"/"+name] = check_path(p, folder)
    if options.joint:
        local = selection_inputs(options)
        sources.update({"joint/"+key: value for key, value in local.items()})
    return sources, control, prior, local


@contextlib.contextmanager
def audit_reads(root, output, tree, entries):
    """Check CPython opens in one fresh process. Not an OS security boundary."""
    import numpy
    import scipy
    import scipy.io
    import scipy.optimize

    sites = {Path(p).resolve() for p in (sys.prefix, sys.base_prefix)}
    for mod in (numpy, scipy):
        sites.add(Path(mod.__file__).resolve().parent.parent)
    need(not any(root.is_relative_to(p) or output.is_relative_to(p) for p in sites),
         "put the experiment outside interpreter and package directories")
    search = [p for p in sys.path if p and any(Path(p).resolve().is_relative_to(q) for q in sites)]
    files = {root/key: key for key in tree}
    source = {str(path): label for label, path in entries.items()}
    parents = {q for f in entries.values() for q in f.parents}
    loaded, opened, blocked = set(), set(), []
    active = True
    writing = os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND

    def hook(event, args):
        if not active:
            return
        if event in ("socket.connect", "subprocess.Popen", "os.system"):
            raise PermissionError("isolated computation")
        if event not in ("open", "os.listdir", "os.scandir") or not args:
            return
        if not isinstance(args[0], (str, bytes, os.PathLike)):
            return
        p = Path(os.fsdecode(args[0])).resolve()
        if p.is_relative_to(output):
            return
        if event == "open" and args[2] & writing:
            raise PermissionError("writes outside new output")
        if p.is_relative_to(root):
            if event == "open" and p in files:
                loaded.add(files[p])
            return
        if any(p.is_relative_to(site) for site in sites):
            return
        if event != "open" and p in parents:
            return
        if str(p) in source:
            opened.add(source[str(p)])
            return
        blocked.append(p.name)
        raise PermissionError("outside allowed input set: " + p.name)

    names = {Path(k).stem for k in tree if k.endswith(".py")} | {"regeneration"}
    prior = sys.path.copy()
    cache = sys.dont_write_bytecode
    need(not (names & sys.modules.keys()), "run each stage in a fresh process")
    need({p for p in root.rglob("*") if p.is_file()} == files.keys(), "closed source snapshot")
    need(not output.exists() and not output.is_relative_to(root), "new output folder")
    model = root/"isac-kkt"
    sys.path[:] = [str(model/"regeneration/combined"), str(model), str(root/"isac-polish"),
                   str(root/"isac"), *(str(model/p) for p in ADDITIONS), *search]
    sys.dont_write_bytecode = True
    record = {}
    sys.addaudithook(hook)
    try:
        sentinel = root.parent/"excluded-reference.svg"
        try:
            sys.audit("open", str(sentinel), "r", os.O_RDONLY)
        except PermissionError:
            pass
        need(blocked == [sentinel.name], "exclusion test")
        blocked.clear()
        yield record
        need(not blocked, "unexpected external data read")
        for name in (names & sys.modules.keys()) - {"regeneration"}:
            need(Path(sys.modules[name].__file__).resolve().is_relative_to(root), "wrong "+name)
        record.update(opened=sorted(loaded), inputs=len(opened), excluded_probe=True)
    finally:
        active = False
        sys.dont_write_bytecode = cache
        sys.path[:] = prior


def parse(argv):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=ROUTINES)
    cli.add_argument("target", type=Path, help="new folder outside the repository")
    cli.add_argument("--prior", nargs="+", type=Path, default=[], help="previous stage folders")
    cli.add_argument("--primary", type=Path, help="primary-run")
    cli.add_argument("--transfer", type=Path, help="target-run")
    cli.add_argument("--joint", nargs="+", type=Path, help="joint local MAT and JSON folders")
    cli.add_argument("--first", type=int, help="inclusive case offset")
    cli.add_argument("--stop", type=int, help="exclusive case offset")
    args = cli.parse_args(argv)
    for name, value in vars(args).items():
        if isinstance(value, Path):
            setattr(args, name, value.resolve())
        elif isinstance(value, list):
            setattr(args, name, [v.resolve() for v in value])
    need(bool(args.joint) == (args.stage in ("screen", "physical")), "joint inputs")
    need(bool(args.primary) == bool(args.transfer) == (args.stage == "screen"), "upstream inputs")
    if args.first is not None or args.stop is not None:
        need(args.stage in ("additional", "destination"), "interval only for local searches")
    need(not args.target.exists(), "select an unused path")
    return args


def execute(args):
    start = time.monotonic()
    step = args.stage
    entries, controls, prior, local = upstream(args)
    incoming = {k: digest(p) for k, p in sorted(entries.items())}
    joint = stamp({key: value for key, value in incoming.items() if key.startswith("joint/")})
    target = args.target
    root, out = target/"model", target/"data"
    target.mkdir(parents=True)
    base, worker = snapshot(root, step)
    if prior:
        for part in prior.values():
            for _, info, _ in part:
                need(info["base"] == stamp(base), "different physical implementation")
        if step == "physical":
            need(prior["screen"][0][1]["joint"] == joint, "joint bank changed")
    with audit_reads(root, out, {**base, **worker}, entries) as audit:
        out.mkdir()
        module = __import__(ROUTINES[step])
        values = module.run(args, out, prior, local)
    files = {p.relative_to(out).as_posix(): digest(p) for p in sorted(out.rglob("*")) if p.is_file()}
    note = dict(schema=1, stage=step, base=stamp(base), worker=worker,
                runner=digest(Path(__file__)), inventory=base, reads=audit, joint=joint,
                inputs=stamp(incoming), input_count=len(incoming),
                prior={k: sorted(v[2] for v in part) for k, part in prior.items()},
                screen=prior["screen"][0][2] if prior else None, result=values,
                seconds=time.monotonic()-start, outputs=files)
    with (target/"stage.json").open("xb") as f:
        f.write(dump(note)+b"\n")
    print(step, json.dumps(values, allow_nan=False))
    return note


if __name__ == "__main__":
    execute(parse(None))
