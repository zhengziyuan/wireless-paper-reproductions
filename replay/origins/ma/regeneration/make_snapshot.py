"""Copy the code and the three numerical inputs into a new, empty tree."""
from __future__ import annotations

import argparse
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MA = Path("origins/ma")
STRICT = Path("strict/validation/two-timescale-ma-20261229")
INPUTS = {
    "geometry.json": "6550bba29d7c92b64eb4aae23aa03c665d536a2fdd6450d715b3ec10fc3d230f",
    "fields-00.json": "115921bef8f53208963f1072a964af2a417cb3811351e8167464e68650ce041c",
    "fields-25.json": "d140e367d337de966c6b811f9d8c810a7f281fee4c6d1adaa950d63ca102e58c",
}
BASIC = ("accelerate archive channels contacts continuous coordinate_exact curvature curves "
         "fast_fixed finite grids historical improve measurement metrics plan plots "
         "power_challenge qtransform quad_beam recheck retain_fixed sensitivity user_policy")
GRID = "fullgrid_search fullgrid_rates fullgrid_report fullgrid_plot"
AUX = "physics models/block_moves sets/models sets/orbits lattice/ranking lattice/portable six-antenna/six"
TOOLS = "make_snapshot regenerate source_point grid_from_inputs test_regeneration"


def files(root=ROOT, scripts=HERE):
    """Return an explicit map. No recursive glob of a checkout is allowed."""
    entries = [MA/(k+".py") for k in BASIC.split()]
    entries.extend(MA/"fullgrid"/(k+".py") for k in GRID.split())
    entries.extend(MA/"fullgrid"/(k+".m") for k in ("prepare_fullgrid", "grid_fields"))
    entries.extend(STRICT/(k+".py") for k in AUX.split())
    entries.append(STRICT/"sets"/"sets.c")
    entries.extend(MA/"inputs"/k for k in INPUTS)
    pairs = {v: Path(root)/v for v in entries}
    for k in TOOLS.split():
        pairs[MA/"regeneration"/(k+".py")] = Path(scripts)/(k+".py")
    return pairs


def validate_inputs(root=ROOT):
    """Refuse a different scattering bank or geometric convention."""
    for name, digest in INPUTS.items():
        path = Path(root)/MA/"inputs"/name
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("Unrecognized input bytes: "+name)


def check_tree(destination):
    expected = files(destination, destination/MA/"regeneration")
    observed = {p.relative_to(destination) for p in destination.rglob("*") if p.is_file()}
    if observed != set(expected):
        raise ValueError("Snapshot inventory differs from the explicit allowlist")
    if {p for p in observed if p.suffix not in (".py", ".m", ".c")} != {
            MA/"inputs"/x for x in INPUTS}:
        raise ValueError("Unexpected data in model snapshot")
    validate_inputs(destination)


def copy(destination, root=ROOT, scripts=HERE):
    destination = Path(destination).resolve()
    inventory = files(root, scripts)
    validate_inputs(root)
    destination.mkdir(parents=True, exist_ok=False)
    for relative, source in inventory.items():
        path = destination/relative
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(source.read_bytes())
    check_tree(destination)
    return destination/MA/"regeneration"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    print("Clean source and input snapshot at", copy(args.destination))
