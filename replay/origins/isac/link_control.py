"""Sensitivity to disabling only the user side of the reflecting link."""
from channels import inputs
from model import Scene
from plan import layout,GROUPS
from experiments import ALL_SEEDS,BLOCKS,JOINT,optimize,refine,record

# These settings deliberately retain a surface in the sensing model.
# Earlier threshold experiments used zero user-side taps and either
# two mobile arrays or two fixed arrays. Keep their pose pairing here.
KEYS = [(g,x,s)for g in ('power0','power2','array','users','rear-power','rear-array')
        for x in GROUPS[g][1] for s in ('Rot+None','Fix+None')]


def problem(index,ids=ALL_SEEDS):
    points,names = layout()
    direct = names[KEYS[index]]
    g,x,s = KEYS[index]
    active = names[g,x,('Rot+Rot'if s=='Rot+None'else 'Fix+Fix')]
    z = points[active]
    v = inputs(z.m,z.k,ids)
    v['ru_gain'][:] = 0.
    world = Scene(v,z.shape,z.b,z.power,z.rho,(z.bs,z.ris),z.rear)
    return world,z,direct,active


def trial(index,ids=ALL_SEEDS):
    x,z,_,_ = problem(index,ids)
    state,a,_ = optimize(x,BLOCKS)
    (w,t,r),b,_ = refine(x,state,JOINT)
    import numpy as np
    return dict(id=500+index,config=np.asarray(z.vector()+[2],float),
                w=w,phase=t,angle=r,scale_checks=b['scale_checks'],records=record(x.seed,a,b))


def compare(raw,cases):
    from comparison import paired,average
    points,names = layout()
    rows = []
    for j,(group,x,s)in enumerate(KEYS):
        direct = names[group,x,s]
        active = names[group,x,('Rot+Rot'if s=='Rot+None'else 'Fix+Fix')]
        d,a,c = raw[direct],raw[active],cases[j]
        def score(row):
            return row['rate']-points[active].rho*row['nmse']
        rows.append(dict(id=j,axis=group,x=x,baseline=s,absent=direct,full=active,
             mixed_utility=average(score(c)),mixed_rate=average(c['rate']),
             mixed_nmse=average(c['nmse']),stops=int(c['joint_stop'].sum()),
             mixed_minus_absent=paired(score(c)-score(d)),full_minus_mixed=paired(score(a)-score(c))))
    return rows


if __name__=='__main__':
    from experiments import fields
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('index',type=int,choices=range(len(KEYS)))
    p.add_argument('--seeds',type=int,nargs='+')
    args = p.parse_args()
    v = trial(args.index,args.seeds or ALL_SEEDS)
    row = fields(v['records'])
    print(KEYS[args.index],v['config'],row['utility'].mean(),row['joint_stop'].sum())
