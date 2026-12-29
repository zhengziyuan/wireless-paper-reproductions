"""One explicitly requested fresh Windows Job for a Figure 10 step.

Use a dedicated empty local data directory and the --inspect operation first.
Each later step needs a reviewed runtime fingerprint and a retained predecessor.
This CLI neither scans old campaigns nor adopts their running processes.
"""
import argparse
import json
import os
import shutil
import sys
from contextlib import ExitStack
from pathlib import Path

HERE = Path(__file__).resolve().parent


def arguments(argv=None):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument('--home', required=True, type=Path, help='dedicated, existing local data directory')
    p.add_argument('--site', type=Path, help='dependency directory, defaults to the active SciPy installation')
    p.add_argument('--u', type=int, choices=range(1, 7), required=True)
    p.add_argument('--satellite-db', type=int, choices=(0, 10, 20), required=True)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument('--inspect', action='store_true', help='print the environment and source identity only')
    group.add_argument('--step', help='one expected step, beginning with scenario')
    p.add_argument('--pin', help='SHA-256 printed by a reviewed inspection')
    p.add_argument('--after', help='NEW for an empty case, otherwise the previous run ID and digest')
    p.add_argument('--confirm-single-writer', action='store_true',
                   help='confirm no unrelated or legacy program can write to this data home')
    a = p.parse_args(argv)
    if a.inspect and (a.after or a.pin or a.confirm_single_writer):
        p.error('inspection does not accept launch flags')
    if not a.inspect and not (a.step and a.after and a.pin and a.confirm_single_writer):
        p.error('a launch requires one step, --after, --pin and --confirm-single-writer')
    return a


def run(a):
    if os.name != 'nt' or not sys.flags.isolated or not sys.dont_write_bytecode or sys.version_info < (3, 12):
        raise SystemExit('Run on Windows with Python 3.12 or newer and flags -I -B')
    home = a.home
    if (not home.is_absolute() or home.resolve(strict=True) != home or not home.is_dir()
            or home == Path(home.anchor) or home.is_junction() or str(home).startswith('\\\\')
            or HERE.parents[1] in home.parents or home in HERE.parents):
        raise ValueError('use an absolute local data directory separate from the code')
    if any(p.name != 'hotspot-final-ieee-v1' for p in home.iterdir()):
        raise ValueError('unexpected file or pending lock in the dedicated data home')
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS',
                'RAYON_NUM_THREADS', 'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
        os.environ[key] = '1'
    os.environ['WIRELESS_REPRO_DATA_HOME'] = str(home)
    if a.site:
        if not a.site.is_absolute() or a.site.resolve(strict=True) != a.site:
            raise ValueError('dependency path must be absolute without redirects')
        sys.path.insert(0, str(a.site))
    sys.path.insert(0, str(HERE))
    import scipy
    import fig10_guard as g
    from bounded_job import sha, encode, utc
    site = a.site or Path(scipy.__file__).resolve().parents[1]
    args = (home, site, a.u, a.satellite_db)
    launcher_sha = sha(Path(__file__).read_bytes())
    if a.inspect:
        with ExitStack() as stack:
            _, _, _, obj, pin = g.context(stack, *args)
            return dict(inspection=obj, pin=sha(encode([pin, launcher_sha])), free=shutil.disk_usage(home).free,
                        job_write_stop=g.WRITE_STOP, early_stop=g.EARLY_FREE, launch=False)

    def admit(task, binding, stack):
        from case13_windows import HeldFiles
        lease = stack.enter_context(HeldFiles(HERE.parents[1]))
        code = lease.hold_and_read(Path(__file__).resolve(), 1024**2)
        if (sha(code) != launcher_sha or sha(encode([task['runtime_and_source'], sha(code)])) != a.pin
                or task['coordinate'] != [a.u, a.satellite_db] or task['after'] != a.after
                or task['step'] != a.step or sha(encode(binding)) != task['runtime_and_source']):
            raise ValueError('unreviewed configuration or step')
        lease.assert_open()
        return dict(stage=task, one_shot=True, reviewed=a.pin, issued_utc=utc(),
                    automatic_restart=False, scientific_pass=False)

    with ExitStack() as stack:
        *_, pin = g.context(stack, *args)
    if sha(encode([pin, launcher_sha])) != a.pin:
        raise ValueError('inspection identity changed')
    return g.execute(*args, a.step, a.after, pin, admit)


if __name__ == '__main__':
    print(json.dumps(run(arguments()), ensure_ascii=True, indent=2))
