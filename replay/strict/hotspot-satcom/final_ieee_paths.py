"""Workspace-local output preflight for the final-IEEE candidate.

This is not an atomic reservation and does not substitute for the external
single-task storage/process guard and its directory leases.
"""
from pathlib import Path

import os


def data_root():
    parent = os.environ.get('WIRELESS_REPRO_DATA_HOME')
    if not parent:
        raise ValueError('Set WIRELESS_REPRO_DATA_HOME to an existing absolute data directory')
    directory = Path(parent)
    if not directory.is_absolute() or not directory.is_dir() or '..' in directory.parts:
        raise ValueError('Absolute, existing data home required')
    return directory / 'hotspot-final-ieee-v1'



def within_data_root(path):
    candidate = Path(path)
    if not candidate.is_absolute():
        raise ValueError('an absolute path inside the final-IEEE local data tree is required')
    base = data_root()
    root = base.resolve(strict=False)
    if root != base.absolute() or '..' in candidate.parts or candidate.resolve() != candidate.absolute():
        raise ValueError('final-IEEE local root resolves through a redirected path')
    resolved = candidate.resolve(strict=False)
    try:
        relative = resolved.relative_to(root)
    except ValueError:
        raise ValueError('path is outside the final-IEEE local data tree') from None
    if not relative.parts:
        raise ValueError('path must be below the final-IEEE data root')
    return resolved


def partial_for(path):
    path = Path(path)
    return path.with_name(path.name + '.partial')


def require_new_receipt(path):
    path = Path(path)
    if os.path.lexists(path) or os.path.lexists(partial_for(path)):
        raise FileExistsError('refusing to overwrite an existing receipt or partial')
    return path


def require_no_partial(path):
    path = Path(path)
    if os.path.lexists(partial_for(path)) or path.is_symlink():
        raise FileExistsError('existing partial receipt needs review')
    return path
