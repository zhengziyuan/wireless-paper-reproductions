"""Catch accidental use of graphics by a trusted CPython solver or renderer."""
from contextlib import contextmanager
from pathlib import Path
import os
import sys

_GUARD=None
_GRAPHICS=('.svg','.svgz','.eps','.ps','.fig','.pdf','.png','.jpeg','.jpg','.emf','.wmf','.webp')


def _watch_inputs(event,params):
    if event=='wireless.reconstruction_check':
        params[0].append(True)
        return
    if event!='open' or _GUARD is None or not isinstance(params[0],(bytes,str)):
        return
    path=os.fsdecode(params[0])
    if path.lower().endswith(_GRAPHICS):
        _GUARD.append(Path(path).name)
        raise PermissionError('plot input during numerical reconstruction: '+Path(path).name)


@contextmanager
def numerical_build():
    """Catch accidental Python reads of artwork in our trusted renderers.

    Numerical data and solver states remain available. This audit is separate
    from solver isolation. It does not observe direct I/O in native code.
    """
    global _GUARD
    if _GUARD is not None:
        raise RuntimeError('nested reconstruction')
    if not getattr(numerical_build,'installed',False):
        sys.addaudithook(_watch_inputs)
        numerical_build.installed=True
    confirmed=[]
    sys.audit('wireless.reconstruction_check',confirmed)
    if not confirmed:
        raise RuntimeError('CPython open audit is unavailable')
    tried=[]
    _GUARD=tried
    try:
        yield tried
        if tried:
            raise RuntimeError('unexpected graphics read: '+', '.join(tried))
    finally:
        _GUARD=None
