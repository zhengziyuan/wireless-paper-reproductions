"""Record and constrain the local dependencies of each fresh example.

This is a check against accidentally using a previously computed result.
CPython audit events do not report all I/O by native libraries. The separate
source-only run also limits which release files are present in the work area.
"""
from pathlib import Path
from contextlib import contextmanager
from hashlib import sha256
import os
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'coverage'))
from labels import COMM,SENSE,MA,ISAC,COOP,HOT
from graphics_guard import numerical_build

MEASUREMENTS={
    HOT:{'origins/hotspot/instant-inputs.json'},
    COOP:set(),
    MA:{'origins/ma/inputs/'+s for s in ('geometry.json','fields-00.json','fields-25.json')},
    ISAC:{'origins/isac/draws/m4k2.csv'},
    COMM:set(),
    SENSE:{'strict/validation/mis-sensing-closed-20261229/'+s
           for s in ('settings.json','preprint/additional.json')}
}
_ACTIVE=None


def _watch(event,args):
    if event=='wireless.example_check':
        args[0].append(True)
    if _ACTIVE is None or event!='open' or not isinstance(args[0],(bytes,str)):
        return
    entry=Path(os.fsdecode(args[0]))
    if entry.suffix.lower()in ('.py','.pyc','.pyd','.so','.dll'):
        return
    if not entry.is_absolute():
        entry=Path.cwd()/entry
    if not entry.is_relative_to(HERE):
        return
    key=entry.resolve().relative_to(HERE).as_posix()
    allowed,taken,denied=_ACTIVE
    if key not in allowed:
        denied.add(key)
        raise PermissionError('This solver example cannot use '+key)
    taken.add(key)


@contextmanager
def inputs(paper):
    global _ACTIVE
    if _ACTIVE is not None:
        raise RuntimeError('An example is already running')
    if not getattr(inputs,'installed',False):
        sys.addaudithook(_watch)
        inputs.installed=True
    test=[]
    sys.audit('wireless.example_check',test)
    if not test:
        raise RuntimeError('No CPython file-open audit')
    files,denied=set(),set()
    with numerical_build():
        _ACTIVE=MEASUREMENTS[paper],files,denied
        try:
            yield files
            if denied:
                raise RuntimeError('unlisted example input '+', '.join(sorted(denied)))
        finally:
            _ACTIVE=None


def record(files):
    """Record the actual script dependencies under replay/ after the solve."""
    modules=[getattr(m,'__file__',None) for m in list(sys.modules.values())]
    paths={Path(v).resolve() for v in modules if v and isinstance(v,str) and v.endswith('.py')}
    names={p.relative_to(HERE).as_posix() for p in paths if p.is_relative_to(HERE)}
    def digests(items):
        return {k:sha256((HERE/k).read_bytes()).hexdigest()for k in sorted(items)}
    return dict(python_graphics_opens=0,unlisted_release_inputs=0,
                numerical_inputs=digests(files),python_sources=digests(names))
