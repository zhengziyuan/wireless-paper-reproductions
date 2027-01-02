"""Build an ISAC model tree from a closed source and input inventory."""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
from pathlib import Path
import sys

ORIGINS = Path(__file__).resolve().parents[3]
SCRIPTS = {
    "isac": "beam budget channels comparison design drawing experiments frozen "
            "model plan polish records revised",
    "isac-polish": "improve rescan rescan_fields run_refinement transfer_audit transfer_charts",
    "isac-kkt": "checkpoint horizon joint_figures joint_status newton_phase rolling second_order",
    "isac-kkt/regeneration": "primary rebuild",
}
MANIFEST = Path("isac/draws/summary.json")
PROTOCOL = Path("isac-kkt/protocol.json")
FIXED = {
    MANIFEST: "3fd43a82428f780d6e8642b183b7ea660242215d2dd08d765364ec403f06613d",
    PROTOCOL: "e1767d2ae62c4265fbe0f6c8c513e6cdaeaf4d35d7dce88bbb8eec355c12ff70",
}


def need(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def files(root=ORIGINS):
    root = Path(root)
    for name, expected in FIXED.items():
        need(digest(root/name) == expected, "Unrecognized model input: " + str(name))
    mapping = {Path(d)/(k+".py"): root/d/(k+".py")
               for d, modules in SCRIPTS.items() for k in modules.split()}
    mapping.update({name: root/name for name in FIXED})
    for entry in json.loads((root/MANIFEST).read_bytes())["streams"]:
        name = MANIFEST.parent/f"m{entry['m']}k{entry['k']}.csv"
        need(name not in mapping and digest(root/name) == entry["sha256"]
             and (root/name).stat().st_size == entry["bytes"], "Channel input: "+str(name))
        mapping[name] = root/name
    need(len(mapping) == 40 and all(not f.is_symlink() and f.is_file() for f in mapping.values()),
         "Expected 28 Python files, 10 channel tables, the channel manifest and the protocol")
    return mapping


def check(root):
    root = Path(root).resolve()
    expected = files(root)
    tree = list(root.rglob("*"))
    need(all(not p.is_symlink() and p.resolve().is_relative_to(root) for p in tree),
         "Links are not snapshot inputs")
    need({p for p in tree if p.is_file()} == set(expected.values()), "Unexpected snapshot file")
    return {name.as_posix(): digest(f) for name, f in sorted(expected.items())}


TITLE_FILE = Path("isac/revised.py")
RUN_TITLE = b"Maximum angle from the reference pose (degrees)"
PUBLIC_TITLE = b"Absolute limit per Euler angle (degrees)"


def run_source(raw):
    """Recreate one presentation string used for the recorded cold run."""
    need(raw.count(RUN_TITLE) + raw.count(PUBLIC_TITLE) == 1, "Expected one pose caption")
    return raw.replace(PUBLIC_TITLE, RUN_TITLE)


def copy_new(destination, root=ORIGINS, recorded_title=False):
    destination = Path(destination).resolve()
    entries = files(root)
    destination.mkdir(parents=True, exist_ok=False)
    for name, source in entries.items():
        out = destination/name
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("xb") as fd:
            raw = source.read_bytes()
            fd.write(run_source(raw) if name == TITLE_FILE and recorded_title else raw)
    return check(destination)


@contextlib.contextmanager
def gate(root, output, upstream=()):
    """Audit CPython file access for one computation in a fresh interpreter.

    This catches accidental dependencies in the public Python workflow. It
    is not an operating-system sandbox for arbitrary untrusted programs.
    The caller authenticates the files from the preceding computation.
    """
    import numpy
    import scipy
    import scipy.io

    root, output = Path(root).resolve(), Path(output).resolve()
    inventory = check(root)
    need(not output.exists() and not output.is_relative_to(root), "Choose a new output path")
    allowed = {Path(p).resolve() for p in upstream}
    need(all(p.is_file() and not p.is_relative_to(root) for p in allowed), "Upstream inputs")
    dirs = {q for p in allowed for q in p.parents}
    libraries = {Path(p).resolve() for p in (sys.prefix, sys.base_prefix)}
    for m in (numpy, scipy):
        libraries.add(Path(m.__file__).resolve().parent.parent)
    need(all(not root.is_relative_to(p) and not output.is_relative_to(p) for p in libraries),
         "Keep model and output outside interpreter and package directories")
    python = [p for p in sys.path if p and any(Path(p).resolve().is_relative_to(d)
                                                 for d in libraries)]
    touched, reads, denials = set(), set(), []
    active = True
    write_flags = os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND

    def audit(event, args):
        if not active:
            return
        if event in ("socket.connect", "subprocess.Popen", "os.system"):
            raise PermissionError("Network and child processes are outside this check")
        if event not in ("open", "os.listdir", "os.scandir") or not args:
            return
        if not isinstance(args[0], (str, bytes, os.PathLike)):
            return
        path = Path(os.fsdecode(args[0])).resolve()
        if path.is_relative_to(output):
            return
        if event == "open" and args[2] & write_flags:
            raise PermissionError("Only the new output tree may receive writes")
        if path.is_relative_to(root):
            key = path.relative_to(root).as_posix()
            if event == "open" and key in inventory:
                touched.add(key)
            return
        if any(path.is_relative_to(d) for d in libraries):
            return
        if event != "open" and path in dirs:
            return
        if path in allowed:
            reads.add(path)
            return
        denials.append(path.name)
        raise PermissionError("Outside the model and admitted inputs: " + path.name)

    prior, cache = sys.path.copy(), sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    sys.path[:] = [str(root/"isac-kkt"), str(root/"isac-polish"), str(root/"isac"), *python]
    names = {s for row in SCRIPTS.values() for s in row.split()} | {"regeneration"}
    need(not names.intersection(sys.modules), "Use a fresh interpreter without solver imports")
    sys.addaudithook(audit)
    record = {}
    try:
        sentinel = root.parent/"excluded-reference.svg"
        try:
            sys.audit("open", str(sentinel), "r", os.O_RDONLY)
        except PermissionError:
            pass
        need(denials == [sentinel.name], "Access check did not block an excluded reference")
        denials.clear()
        yield record
        need(not denials, "Unexpected read outside clean inputs")
        for name in names.intersection(sys.modules) - {"regeneration"}:
            need(Path(sys.modules[name].__file__).resolve().is_relative_to(root), "Wrong " + name)
        record.update(checked=len(inventory), opened=sorted(touched),
                      previous_files=len(reads), excluded_probe=True)
    finally:
        active = False
        sys.path[:] = prior
        sys.dont_write_bytecode = cache


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("destination", type=Path)
    cli.add_argument("--recorded-title", action="store_true",
                     help="restore the original Figures 14-16 x-axis caption")
    args = cli.parse_args()
    print(json.dumps(copy_new(args.destination, recorded_title=args.recorded_title), indent=2))
