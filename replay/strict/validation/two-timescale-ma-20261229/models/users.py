"""Figure 17 compact record checks and independent reconstruction."""
import json
import math
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
if __name__=='__main__':
    sys.path.insert(0,str(HERE.parent))
from estimate import inputs, design_scene, DELTAS
from displacement import check, nominal, MODES
from extract_reference import rates
from physics import channel, mobile, scenario, STOP
from coordinates import audit, objective
from stress import match, LANGUAGES

FIELDS=('sweeps','mean','objective','last_increase','min_increment','min_lower_slack',
        'max_objective_error','sweep_identity_error','max_gap_ratio','max_primal_ratio',
        'sample_error','power_error','leak_error','edge_solver_count','first_certificate',
        'terminal','path_sha256')
BLOCK=4


def compact(n,ordinal,py,mt):
    row=[ordinal]
    for r in (py,mt):
        check(ordinal==r['g']*50+r['level']-1 and r['passed'],'complete order')
        for m in MODES:
            v=r[m]
            check(v['first_stop'] and v['count']==n*v['sweeps'] and
                  v['gap_exceedances']==v['primal_exceedances']==v['saved_certificate_violations']==0,
                  'complete certificates')
            row.append([v[k] for k in FIELDS])
    row.append([mt[m]['cross'] for m in MODES])
    return row


def cases(n):
    return [r for a in range(0,100,BLOCK)
            for r in json.loads((HERE/f'users-{n}-{a:02d}.json').read_bytes())]


def unpack(data,n):
    p=dict(zip(FIELDS,data,strict=True))
    x=np.asarray(p['terminal'])
    check(x.shape==(n,2) and np.isfinite(x).all(),'positions')
    check((abs(x)<=np.array([2,n/2])+1e-6).all(),'region')
    distance=np.linalg.norm(x[:,None]-x,axis=-1)
    check(distance[np.triu_indices(n,1)].min()>=.5-1e-6,'spacing')
    s=p['sweeps']
    check(type(s) is int and 1<=s<=10000 and p['last_increase']<STOP and
          p['mean']>0 and p['objective']>0,'sweep or rate')
    check(len(p['path_sha256'])==64 and set(p['path_sha256'])<=set('0123456789abcdef'),'hash')
    check(0<=p['edge_solver_count']<=n*s,'number of scalar calls')
    c=p['first_certificate']
    check(len(c)==4 and 0<=c[0]<=1 and 0<=c[1]<=1 and min(c[2:])>=-1e-6,'optimizer certificate')
    check(0<=p['max_gap_ratio']<=1 and 0<=p['max_primal_ratio']<=1,'independent certificate')
    check(min(p['min_increment'],p['min_lower_slack'])>=-1e-6,'monotonicity or bound')
    check(0<=p['max_objective_error']<1e-8 and 0<=p['sweep_identity_error']<1e-8,'objective check')
    check(0<=p['sample_error']<1e-8 and 0<=p['power_error']<1e-8 and 0<=p['leak_error']<1e-9,'physics')
    return p


def describe(bank,n,rows,ref):
    check(len(rows)==5000 and n in (4,6),'positive levels')
    y=np.full((100,51,2,2),np.nan)
    results=[[[],[]],[[],[]]]
    coordinate_gap=0.
    sample_gap_bound=0.
    for g in range(100):
        _,y[g,0]=nominal(bank,n,g)
        for k in range(1,51):
            i=g*50+k-1
            row=rows[i]
            check(len(row)==6 and row[0]==i and len(row[5])==2,'cell order')
            for j,m in enumerate(MODES):
                p=[]
                for lane in range(2):
                    u=unpack(row[1+2*lane+j],n)
                    results[lane][j].append(u)
                    y[g,k,lane,j]=u['mean']
                    p.append(np.asarray(u['terminal']))
                coordinate_gap=max(coordinate_gap,float(abs(p[0]-p[1]).max()))
                d=abs(y[g,k,0,j]-y[g,k,1,j])
                check(math.isfinite(row[5][j]) and d<=row[5][j]+1e-10,'paired observations')
                sample_gap_bound=max(sample_gap_bound,row[5][j])
    check(np.isfinite(y).all(),'complete rates')
    curves={}
    for lane,lang in enumerate(LANGUAGES):
        curves[lang]={}
        for j,m in enumerate(MODES):
            values=y[:,:,lane,j]
            changes=values-values[:,0:1]
            source=np.asarray(ref[f'{m}_N{n}'])
            mean=values.mean(axis=0)
            gap=mean-source
            peak=int(abs(gap).argmax())
            entries=results[lane][j]
            checks={k:max(r[k] for r in entries)for k in ('sweeps','max_gap_ratio','max_primal_ratio',
                    'max_objective_error','sweep_identity_error','sample_error','power_error','leak_error')}
            checks.update(total_moves=n*sum(r['sweeps'] for r in entries),
                scalar_calls=sum(r['edge_solver_count']for r in entries),
                smallest_increment=min(r['min_increment']for r in entries),
                smallest_slack=min(r['min_lower_slack']for r in entries))
            curves[lang][m]=dict(mean=mean.tolist(),se=(values.std(axis=0,ddof=1)/10).tolist(),
                 change_from_zero=changes.mean(axis=0).tolist(),paired_se=(changes.std(axis=0,ddof=1)/10).tolist(),
                 reference=source.tolist(),signed=gap.tolist(),peak=peak,largest_difference=float(abs(gap[peak])),
                 checks_over_positive_levels=checks)
    return dict(N=n,M=n-1,coordinates=5100,shared_zero=100,draws_per_language=10200000,curves=curves,
        positive_level_coordinate_gap=coordinate_gap,positive_level_draw_gap_bound=sample_gap_bound,
        paired_mean_gap=float(abs(y[:,:,0]-y[:,:,1]).max()))


def summarize(bank,groups,reference):
    ref=rates(reference,17)
    return dict(figure=17,levels=list(DELTAS),earlier_indices=list(range(0,51,5)),paper_pass=False,
                arrays=[describe(bank,n,groups[n],ref) for n in (4,6)])


def replay(n,g,levels,rows=None,redesign=False):
    """Check all 1,000 samples per input, with optional fresh optimization."""
    if rows is None:
        rows=cases(n)
    if not levels or not all(1<=k<=50 for k in levels):
        raise ValueError('use displacement.nominal for the zero-error design')
    poses=inputs(n,[(g,k)for k in levels])
    true=scenario(n,n-1,g,100.)
    scenes=[design_scene(v)for v in poses]
    maxerror=0.
    maxgap=0.
    for j,m in enumerate(MODES):
        if redesign:
            from block_moves import run_group
            group=run_group(scenes,n,m,vertices=True)
        for i,k in enumerate(levels):
            entry=rows[50*g+k-1]
            obs=[]
            for lane in range(2):
                u=unpack(entry[1+2*lane+j],n)
                x=np.asarray(u['terminal'])
                f=objective(x[None],scenes[i],1.,m)
                check(abs(f[0]-u['objective'])<1e-8,'design objective')
                sample,p,l=mobile(channel(x,true),1.,m)
                check(abs(p-1).max()<1e-8 and (j==0 or l.max()<1e-9),'physical conditions')
                maxerror=max(maxerror,float(abs(sample.mean()-u['mean'])))
                obs.append(sample)
            check(abs(obs[0]-obs[1]).max()<=entry[5][j]+1e-8,'sample difference')
            if redesign:
                trial=group[i]
                x=trial['positions']
                d=audit(x,scenes[i],1.,m)
                check(d['first_stop'] and d['max_gap_ratio']<=1 and d['max_primal_ratio']<=1 and
                      d['min_increment']>=-1e-6 and d['min_lower_slack']>=-1e-6,'fresh coordinates')
                maxgap=max(maxgap,float(abs(x[-1]-np.asarray(unpack(entry[1+j],n)['terminal'])).max()))
    check(maxerror<1e-8,'recomputed rates')
    return maxerror,maxgap


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--all-draws',action='store_true')
    ap.add_argument('--redesign',action='store_true')
    args=ap.parse_args()
    rows={n:cases(n) for n in (4,6)}
    data=summarize(HERE.parent,rows,json.loads((HERE/'vectors.json').read_bytes()))
    match(data,json.loads((HERE/'users.json').read_bytes()))
    print('Rebuilt 204 ordinates in each language')
    if args.redesign:
        sys.path.insert(0,str(HERE.parents[4]/'strict'/'two-timescale-ma'))
    for n in (4,6):
        for g in (range(100) if args.all_draws else (0,)):
            print(n,g,replay(n,g,list(range(1,51)),rows[n],args.redesign))
