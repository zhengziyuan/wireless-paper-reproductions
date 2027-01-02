"""Optional final equation solve at the last available state of every sensing start."""
import argparse
import math
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import run
import echo_step
from audit_run import require,digest,ROOT,load
from robust_echo import knots,fixed
from sense import _compare,_replay


def prior(trial):
    follow=trial.get('continuation',{})
    if follow.get('status')=='computed':
        return 'continuation',follow
    return 'correction',trial['correction']


def source(q):
    return dict(phase=q['record']['phase'],proof=q['proof'])


def setup(folder):
    verified=run.check(folder)['sense']
    evidence=verified['payload']['evidence']
    points=knots(evidence['pool'])
    chord=echo_step.endpoints(points)
    require(chord['used'],'the two extreme conditions do not suffice here')
    return (evidence['scene'],points,chord,evidence['robust']['trials'],
            digest((folder/'sense.json').read_bytes()))


def generate(inputs):
    # Only an add-on. The original trials and all their stopping records stay unchanged.
    for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS',
              'VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[k]='1'
    sys.path.insert(0,str(ROOT))
    from solve_one import path_to
    path_to('mis')
    from sensing import Echo
    scene,points,info,trials,h=inputs
    # As in sense.compute, 30 dBm initializes the geometry. The actual power
    # and both noise conventions enter refine and fixed through info and points.
    model=Echo(dict(scene,power_dbm=30.))
    entries=[]
    for j,trial in enumerate(trials):
        name,q=prior(trial)
        old=q['record']
        result,echo=echo_step.refine(model,source(q),info)
        proof=fixed(echo,points,q['proof']['stops'])
        echo_step.assess(result,proof['worst_db'],q['proof']['worst_db'])
        entries.append(dict(index=j,from_stage=name,prior_residual=old['residual'],
                  prior_positive=old['positive_tangent'],prior_loss_db=q['proof']['worst_db'],
                  record=result,proof=proof,echo=echo))
    return dict(input_sha256=h,entries=entries)


def verify(inputs,data):
    scene,points,info,trials,h=inputs
    require(data['input_sha256']==h and len(data['entries'])==len(trials),'source')
    for j,(t,r) in enumerate(zip(trials,data['entries'],strict=True)):
        name,q=prior(t)
        require(r['index']==j and r['from_stage']==name and r['prior_residual']==q['record']['residual']
                and r['prior_positive']==q['record']['positive_tangent']
                and r['prior_loss_db']==q['proof']['worst_db'],'starting state')
        record=r['record']
        rebuilt=_replay(record['phase'])
        for a,b in zip(r['echo'],rebuilt,strict=True):
            for u,v in zip(a,b,strict=True):
                require(math.isclose(u,v,rel_tol=3.e-8,abs_tol=2.e-9),'field replay')
        hard=fixed(r['echo'],points,q['proof']['stops'])
        _compare(r['proof'],hard)
        echo_step.verify(record,source(q),info,hard['worst_db'])
        manual=echo_step._diagnose(record['phase'],hard['stops'],info,
                                   record['multipliers'],record['level'])
        require(abs(manual-record['residual'])<2.e-10,'first order check')
        print(j,name,'%.4g -> %.4g  db change %.4g'%(
              r['prior_residual'],record['residual'],hard['worst_db']-r['prior_loss_db']))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument('--out',type=Path)
    group.add_argument('--check',type=Path)
    a=p.parse_args()
    if not __debug__:
        p.error('enable assertions')
    x=setup(a.folder.resolve())
    if a.out and (a.out.is_symlink() or a.out.exists()):
        p.error('use a new file')
    q=generate(x) if a.out else load(a.check.read_bytes())
    verify(x,q)
    if a.out:
        run.write(a.out,run.encode(q))
