"""Weight sweep. The no-reflector baseline has no original marker series."""
from pathlib import Path
import sys
import json
from math import fsum
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'fixed'))
from checks import (np, read, compact, evaluate, need, FIELDS, NAMES, QUANT,
                    SCALE, panel_values)
from same_state import audit,pack
from weight_inputs import WEIGHTS,blocked_indices


def group(g):
    order=[j for j in range(37) if j!=18]
    need(0<=g<9,'group')
    return order[g*4:g*4+4]


def merge(j,packets):
    records=[]
    for l,origin in [('py','vector'),('mt','native')]:
        rows=[]
        for page in packets[l]:
            need(page['slot']==j and page['rho']==WEIGHTS[j] and page['lane']==l and
                 page['begin']==len(rows),'packet order')
            rows+=page['rows']
            need(page['next']==len(rows),'packet end')
        need([r['index'] for r in rows]==list(range(700,800)),'channel order')
        records.append([compact(v,origin) for v in rows])
    return [evaluate(700+i,py,mt,WEIGHTS[j]) for i,(py,mt) in enumerate(zip(*records,strict=True))]


def witness(rows,j,items=None):
    need([q['index'] for q in rows]==list(range(700,800)),'channel indices')
    checks=[]
    for row in rows:
        data,z=audit(row,WEIGHTS[j])
        checks.append(z)
        if items is not None:items.append(dict(data,rho=WEIGHTS[j]))
    a=np.array(checks)
    need(a.shape==(100,2,3) and np.isfinite(a).all(),'directional checks')
    return [dict(max_error=float(v[:,2].max()),above=int((v[:,2]>1.e-6).sum()),worst=int(v[:,2].argmax()),
                 values=v[int(v[:,2].argmax())].tolist())for v in a.transpose(1,0,2)]


def cross(q):
    v=np.array(q)
    need(v.shape==(100,9) and np.isfinite(v).all() and list(v[:,0])==list(range(700,800)),'native checks')
    z=v[:,1:].reshape(100,2,4)
    need(z.min()>=0 and z.max()<1.e-7 and z[:,:,0].max()<1.e-11,'native checks')
    return [dict(zip(('field','values','gradient','projected'),a.tolist(),strict=True)) for a in z.max(axis=0)]


def summarize(root,j,rows,controls,native):
    rho=WEIGHTS[j]
    gate=blocked_indices(root)
    common=read(root/'fixed/summary.json')['settings'][7]
    need(common['x']==30 and common['b']==common['users']==2 and common['power']==1,'power')
    need([r['index']for r in rows]==list(range(700,800)),'complete weight')
    q=dict(weight=rho,index=j,reused=j==18,derivatives=controls,matlab_checks=cross(native))
    for k,l in enumerate(NAMES):
        a=[row[l] for row in rows]
        blocks=[dict(zip(FIELDS,u,strict=True))for x in a for u in x['history']]
        v=dict(full=sum(x['full'] for x in a),outer_passes=sum(x['ao_stop'] for x in a),
               caps=sum(b['code']==0 for b in blocks),inner=sum(b['iterations']for b in blocks),
               blocks=len(blocks),largest_block=max(b['iterations']for b in blocks),
               max_outer=max(x['iterations'] for x in a),peak_power=max(b['peak_power']for b in blocks),
               max_scaled_stationarity=max(b['scaled_stationarity']for b in blocks),
               min_change=min(b['min_change']for b in blocks),
               max_scaled_error=max(max(r['checks'][k]['errors'].values()) for r in rows),
               missing_full=[i for i,x in enumerate(a)if not x['full']])
        need(min(x['nmse']for x in a)>=common['sensing_lower']-1.e-7,'pattern limit')
        for key in QUANT:
            values=np.array([r[key]for r in a])
            v[key]=dict(mean=float(values.mean()),se=float(values.std(ddof=1)/10))
        need(v['rate']['mean']<=common['rate_upper']+1.e-7 and
             abs(v['utility']['mean']-(v['rate']['mean']-rho*v['nmse']['mean']))<1.e-7,'mean utility')
        v['blocked_full']=sum(a[i]['full']for i in gate)
        v['blocked']=len(gate)
        v['minimum_rate']=fsum(a[i]['rate']for i in gate)/100
        v['minimum_nmse']=fsum(a[i]['nmse']for i in gate)/100
        v['maximum_nmse']=v['minimum_nmse']+(100-len(gate))/100
        subset=[i for i in gate if a[i]['full']]
        v['converged_only_minimum_rate']=fsum(a[i]['rate']for i in subset)/100
        v['converged_only_minimum_nmse']=fsum(a[i]['nmse']for i in subset)/100
        v['converged_only_maximum_nmse']=v['converged_only_minimum_nmse']+(100-len(subset))/100
        q[l]=v
    q['comparison']={}
    for key in QUANT:
        d=np.array([r['python'][key]-r['matlab'][key]for r in rows])
        q['comparison'][key]=dict(peak=float(abs(d).max()),channel=int(abs(d).argmax()),
                                    above=int((abs(d)>1.e-6).sum()),mean=float(d.mean()))
    q['comparison']['different_stops']=sum(r['python']['full']!=r['matlab']['full']for r in rows)
    return q


def support(rows,lane):
    # Compare only feasible designs actually returned on this exact channel.
    a=np.array([[[x[lane]['rate'],x[lane]['nmse']]for x in group]for group in rows])
    need(a.shape==(37,100,2),'weight population')
    scores=a[:,:,0][None,:,:]-np.asarray(WEIGHTS)[:,None,None]*a[:,:,1][None,:,:]
    linked=scores[np.arange(37),np.arange(37)]
    loss=scores.max(axis=1)-linked
    means=scores.mean(axis=2)
    delta=means.max(axis=1)-np.diag(means)
    i,j=map(int,np.unravel_index(loss.argmax(),loss.shape))
    return dict(worse=int((loss>1.e-6).sum()),per_weight=[int((x>1.e-6).sum()) for x in loss],
                worst=dict(weight=WEIGHTS[i],channel=j,alternative=WEIGHTS[int(scores[i,:,j].argmax())],
                           gain=float(loss[i,j])),
                worse_mean=int((delta>1.e-6).sum()),maximum_mean_gain=float(delta.max()),
                mean_gains=delta.tolist())


def required(point,panel,lane):
    # Any completion of the remaining channels must have nonnegative
    # rates and minimized normalized error in [0,1]. No point matching
    # or pruning is applied to the paper curves.
    ex=abs(panel['domain'][1]-panel['domain'][0])*SCALE
    ey=panel_values(panel)*SCALE
    out={}
    for label in ('Fix+Rot','Fix+Fix'):
        series=panel['series'][label]
        def match(tag):
            r=point[lane]
            return [i for i,(x,y) in enumerate(zip(series['x'],series['y'],strict=True))
                    if y+ey>=r[tag+'minimum_rate'] and x+ex>=r[tag+'minimum_nmse'] and
                    x-ex<=r[tag+'maximum_nmse']]
        out[label]=dict(compatible=match(''),full_only=match('converged_only_'))
    return out


def aggregate(root,rows,directions,native):
    need(len(rows)==len(directions)==len(native)==37,'weights')
    points=[summarize(root,j,r,d,n)for j,(r,d,n)in enumerate(zip(rows,directions,native,strict=True))]
    p=read(root/'curves/readings.json')['figures']['17']
    totals={}
    for lane in NAMES:
        v=[q[lane]for q in points]
        tests=[required(q,p,lane)for q in points]
        a={k:sum(z[k]for z in v)for k in ('caps','full','outer_passes','inner','blocks','blocked_full')}
        a['slots']=3700+2*56*37
        a['full_slots']=a['full']+2*a['blocked_full']
        a['support']=support(rows,lane)
        a['possible']=tests
        a['unmatched']={}
        for label in ('Fix+Rot','Fix+Fix'):
            a['unmatched'][label]={}
            for m in ('compatible','full_only'):
                union=set().union(*(set(x[label][m]) for x in tests))
                a['unmatched'][label][m]=dict(
                    weight_ids=[i for i,r in enumerate(tests)if not r[label][m]],
                    marker_ids=[j for j in range(len(p['series'][label]['x'])) if j not in union])
        totals[lane]=a
    return dict(weights=WEIGHTS,points=points,total=totals,reused=100,fresh=3600,
                direct_curve_published=False,paper_pass=False)



def saved(j,root=HERE):
    base=root.parent/'fixed'
    if j==18:
        return [row for i in range(700,800,10)for row in read(base/'endpoints'/f'values-{i:04d}.json')]
    return [row for p in sorted((root/'states').glob(f'weight-{j:02d}-*.json'))for row in read(p)]


def rebuild(directory=HERE,check_directions=True):
    prior=directory.parent/'fixed'
    native=[None]*37
    native[18]=read(prior/'witness-1.json')[200:300]
    for g in range(9):
        v=read(directory/f'witness-{g}.json')
        need(len(v)==400,'witness page')
        for k,j in enumerate(group(g)):
            native[j]=v[100*k:100*(k+1)]
    rows=[saved(j,directory) for j in range(37)]
    if check_directions:
        derivatives=[witness(r,j)for j,r in enumerate(rows)]
    else:
        derivatives=[v['derivatives'] for v in read(directory/'summary.json')['points']]
    return aggregate(directory.parent,rows,derivatives,native)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('index',type=int,choices=range(37))
    parser.add_argument('--channel',type=int,choices=range(100),default=0)
    parser.add_argument('--source',type=Path,default=HERE.parents[4]/'strict/rotatable-isac')
    parser.add_argument('--library',type=Path)
    parser.add_argument('--exchange',type=Path,help='prepare a fresh MATLAB solve on the same input')
    parser.add_argument('--controls',type=Path,help='prepare a fresh native check for four weights except index 18')
    args=parser.parse_args()
    if args.controls is not None:
        if args.index==18:parser.error('use the existing fixed comparison for weight 10')
        group_id=next(g for g in range(9)if args.index in group(g))
        records=[]
        for j in group(group_id):witness(saved(j),j,records)
        pack(records,args.controls)
        print('Prepared group',group_id,'with weight indices',group(group_id))
    else:
        from fixed_ao import setup,solve,bisect
        from bisection import compiled
        core=args.source.resolve()
        u=setup(700+args.channel,core)
        if args.exchange:pack([u],args.exchange)
        dual=compiled(args.library) if args.library else bisect
        expected=saved(args.index)[args.channel]['python']
        r=solve([u],dual,WEIGHTS[args.index])[0]
        for v in ('rate','nmse','iterations','full'):
            print(v,r[v],'saved',expected[v])
