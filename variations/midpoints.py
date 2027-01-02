"""Test reuse at every midpoint of Figure 4. Compares three and nine AP-AO starts."""
import argparse
import csv
import io
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import run
from audit_run import ROOT, require

# A separate decision threshold, larger than the inner solver's relative tolerance.
RESOLUTION = 1e-5


def cases():
    for i in range(1,12):
        left,mid,right = i/100,(2*i+1)/200,(i+1)/100
        yield f'x{10*i+5:03d}',(left,mid,right)


def solve(out):
    out.mkdir(parents=True)
    for name,grid in cases():
        print('Solving',*grid,flush=True)
        for kind,xs,starts in [('neighbors',grid,3),('at_target',grid[1:2],9)]:
            dest = out/name/kind
            result = run.run_one('coop',xs,dest,starts=starts)
            run.finish(dest,{'coop':result})


def attempts(rows):
    return [a for r in rows for a in r['details']['trials']]


def summary(out):
    prior = None
    table = []
    for name,grid in cases():
        left,mid,right = grid

        def fetch(kind,xs,n):
            r = run.check(out/name/kind)
            require(set(r)=={'coop'} and r['coop']['values']==list(xs),'specified point')
            q = r['coop']['payload']
            require(q['evidence']['starts']==n,'start budget')
            return q['rows']

        group = fetch('neighbors',grid,3)
        single = fetch('at_target',grid[1:2],9)
        low,current,high = group
        control = single[0]

        def fresh(r):
            d = r['details']
            return r['direct'],d['phase_rad'],d['choices'][0],d['trials']

        if prior is not None:
            require(fresh(low)==prior,'shared boundary mismatch')
        prior = fresh(high)
        d,e = current['details'],control['details']
        require(d['trials']==e['trials'][:3],'common first three starts')
        neighbors,center = attempts(group),attempts(single)
        require(len(neighbors)==len(center)==9,'nine full starts per design')
        initial = d['choices'][0]
        nine = e['choices'][0]
        feasible = [p for p in d['choices'] if 'error' not in p]
        best = max(feasible,key=lambda p:min(p['per_user']))
        require(current['best']==min(best['per_user']),'selected beam')
        # Keep both the measured change and the margins above the respective
        # fixed-phase beam bounds. Never use the bound as an achieved score.
        delta = current['best'] - control['direct']
        tol = RESOLUTION * max(1.,current['best'],control['direct'])
        table.append(dict(
            cap=mid, direct3=current['direct'], neighbors=current['best'],
            direct9=control['direct'], borrowed_from=best['source'], choice=best['kind'],
            gain_over_3=current['best']-current['direct'],
            above_bound_3=current['best']-initial['upper'],
            gain_over_9=delta, above_bound_9=current['best']-nine['upper'],
            tolerance=tol,
            outcome='reuse' if delta>tol else ('direct' if delta < -tol else 'close'),
            pass_3=sum(r['ok'] for r in d['trials']),
            pass_neighbors=sum(r['ok'] for r in neighbors),
            pass_9=sum(r['ok'] for r in center),
            calls_neighbors=sum(r['calls'] for r in neighbors),
            calls_9=sum(r['calls'] for r in center),
            target_retunes=sum(p['kind']=='retuned' for p in d['choices']),
            failed_target_retunes=sum('error' in p for p in d['choices']),
            max_W=max(best['power']), interference=best['gt']))
    s = io.StringIO(newline='')
    w = csv.DictWriter(s,fieldnames=list(table[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(table)
    return s.getvalue().encode('utf8')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument('--output',type=Path)
    group.add_argument('--check',type=Path)
    a = p.parse_args()
    if not __debug__:
        p.error('enable assertions')
    root = (a.output or a.check).resolve()
    if a.output:
        if a.output.is_symlink() or root.exists() or root.is_relative_to(ROOT) or root.is_relative_to(HERE):
            p.error('choose a new directory outside replay and variations')
        for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS',
                  'BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
            os.environ[k]='1'
        solve(root)
        run.write(root/'midpoints.csv',summary(root))
    require((root/'midpoints.csv').read_bytes()==summary(root),'summary changed')
    print('Checked all 11 midpoints, 198 AP-AO starts and two source phases per target.')


if __name__=='__main__':
    main()
