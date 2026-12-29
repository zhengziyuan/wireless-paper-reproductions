"""Exclusive, fail-closed receipt creation for the final-IEEE candidate.

This addresses accidental overwrite of an existing result or partial receipt.
It does not provide a storage quota, a trusted directory lease, reparse-safe
path traversal, runtime/source identity, or directory power-loss durability.
An externally reviewed process and storage guard remain mandatory.
"""
import json
import os
import sys
from pathlib import Path


def save_receipt_exclusive(path, value, *, default=None):
    """Publish one JSON receipt without replacing a result or partial.

    Serialization happens before creating a partial. After the partial has
    been flushed and fsynced, a same-directory hard link atomically creates
    the final name only if absent; the partial name is then removed. If the
    final name already exists or linking fails, the partial is retained.
    A crash after linking can leave both names; callers must treat that as an
    explicit recovery case rather than silently choosing or deleting either.
    """
    path = Path(path)
    partial = path.with_name(path.name + '.partial')
    payload = (json.dumps(value, indent=2, allow_nan=False, default=default)
               + '\n').encode('utf-8')
    session = sys.modules.get('_case13_guard_owner')
    if session is not None and getattr(session, 'notify', False):
        # Count all worker receipts, including the per-start, MC and case files
        # outside the phase stores. Keep room to report a failed save.
        used = getattr(session, 'receipt_bytes', 0)
        remaining = 8 * 1024**2 - used
        if str(path) != session.owner['output']:
            remaining -= 65536
        if len(payload) > remaining:
            raise OSError('worker receipt budget exhausted before write')
        session.receipt_bytes = used + len(payload)
    path.parent.mkdir(parents=True, exist_ok=True)
    with partial.open('xb') as stream:
        if stream.write(payload) != len(payload):
            raise OSError('short receipt write, partial retained')
        stream.flush()
        os.fsync(stream.fileno())
    os.link(partial, path)
    partial.unlink()
