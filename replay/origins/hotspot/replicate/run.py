"""Solve the 100 W hotspot experiments using model-only inputs in a new directory."""
import argparse
import os
from pathlib import Path
import sys
import time

# Set these before importing NumPy so timings use a consistent thread policy.
sys.dont_write_bytecode = True
for variable in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS',
                 'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[variable] = '1'

from run_store import MODES, Workspace, require


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='verb', required=True)
    for verb in ('new', 'resume', 'status'):
        cmd = commands.add_parser(verb)
        cmd.add_argument('directory', type=Path)
        if verb == 'new':
            cmd.add_argument('--mode', choices=MODES, default='sample')
            cmd.add_argument('--plan', action='store_true', help='Create a fresh run without solving')
        if verb != 'status':
            cmd.add_argument('--only', help='Compute one named stage whose prerequisites have finished')
    args = parser.parse_args(argv)
    mode = getattr(args, 'mode', None)
    requested = getattr(args, 'only', None)
    plan = getattr(args, 'plan', False)
    if mode is not None and requested is not None:
        require(not plan and requested in MODES[mode].schedule(), 'Unknown stage or conflicting options')
        require(not MODES[mode].schedule()[requested], 'Start with a stage that has no prerequisites')
    work = Workspace(args.directory, mode)
    print(f'{work.study.mode}: {len(work.done)}/{len(work.schedule)} checked stages')
    if plan or args.verb == 'status':
        for name in work.missing():
            pending = [k for k in work.schedule[name] if k not in work.done]
            print(name, 'needs '+' '.join(pending) if pending else 'ready')
        return work
    if requested is not None:
        require(requested in work.schedule, 'Unknown stage. See status.')
        require(requested not in work.done, 'This stage is already complete.')
    tasks = [requested] if requested is not None else work.missing()
    if tasks:
        from fresh_models import calculate
        for name in tasks:
            print('Starting', name, flush=True)
            start = time.perf_counter()
            work.execute(name, lambda out: calculate(work, name, out))
            print(f'Saved {name} in {time.perf_counter()-start:.3f} s', flush=True)
    if 'result' in work.done:
        print('Report', work.root / 'result' / 'summary.json')
    return work


if __name__ == '__main__':
    main()
