"""Compare the user and Rician sweeps with pointwise rate ceilings."""
from pathlib import Path
import argparse
import json
import sys
import math
import statistics

HERE=Path(__file__).resolve().parent
if (HERE.parent/'chapter_summary.py').is_file():
    sys.path.insert(0,str(HERE.parent))
from chapter_summary import FIVE,PER_HU
from instant import need,read
from sources_axis import axis,series,digest,cursors
from bound_summary import delta


def recycled(old,db):
    fixed,adaptive=old['tables'][str(db)]
    need(fixed['sizes'][-1]==adaptive['sizes'][-1]==28000,'reused aperture')
    tab=[[sum(f[0]),sum(f[-1]),a[-1]]for f,a in zip(fixed['limits'],adaptive['limits'],strict=True)]
    return dict(users=6,db=db,count=len(tab),minimum_psd=fixed['minimum_eigenvalue'],
                minimum_power=fixed['minimum_available_power'],means=[fixed['means'][0],fixed['means'][-1],
                    adaptive['means'][-1]],limits=tab,max_correction=[fixed['gaps'][0],fixed['gaps'][-1]])


def validate(points,ml,states,old):
    target={(u,d)for u in range(1,7) for d in series(u)}
    need(set(points)==target-{(6,20),(6,12)},'unique user and satellite pairs')
    tables=dict(points)
    for db in (12,20):
        tables[(6,db)]=recycled(old,db)
    special=set()
    for (u,d),q in tables.items():
        need(len(q['limits'])==q['count']==1000 and q['users']==u and q['db']==d,'point identity')
        need(q['minimum_power']<=100.00001 and q['minimum_psd']>1.e-10,'protected prices')
        if (u,d) in points:
            cost=q['protected']
            need(len(cost)==1000 and all(0<a<b and b-a>1e-8 and (a>100.000011 or b<100) for a,b in cost),'power intervals')
            need(abs(100.00001-max(a for a,b in cost)-q['minimum_power'])<1.e-9,'minimum remaining power')
            bad=[i for i,(a,b)in enumerate(cost)if a>100.000011]
            need(q['infeasible']==bad==[i for i,x in enumerate(q['limits'])if x is None],'infeasible samples')
            need(q['means']==(None if bad else q['subset']),'no imputation')
        else:
            need(q['minimum_power']>0 and all(q['limits']),'reused point')
        active=[x for x in q['limits']if x is not None]
        mu=q.get('subset',q['means'])
        if not active:
            need(mu is None and q['max_correction'] is None,'no feasible channels')
            continue
        need(len(mu)==3 and all(len(y)==3 and min(y)>0 and all(map(math.isfinite,y))for y in active),'rate caps')
        for j,mean in enumerate(mu):
            need(abs(statistics.fmean(x[j]for x in active)-mean)<1.e-9,'sample means')
        need(len(q['max_correction'])==2 and min(q['max_correction'])>=0,'tangent correction')
    need(set(ml)==set(states)==set(range(1,7)),'all user counts')
    for u in range(1,7):
        z=states[u];pos=z['starts']
        need(z['users']==u and len(pos)==1000 and [i for i,s in pos]==list(range(1000)),'cursors')
        need(len({digest(s)for i,s in pos})==1000,'stream uniqueness')
        special.add(digest(pos[0][1]))
        need(pos[0][1]['bit_generator']=='PCG64','stream')
        expected=[d for d in series(u)if (u,d)in points]
        index=0
        for chunk in ml[u]['slices']:
            end=chunk['last']
            need(chunk['users']==u and chunk['first']==index<end<=1000 and chunk['levels']==expected,'MATLAB slice')
            need(chunk['n']==len(expected)*(end-index)and chunk['min_eigenvalue']>1.e-10,'MATLAB count')
            for db,errors,means,watts,excluded in zip(expected,chunk['peak'],chunk['means'],
                                                       chunk['power_error'],chunk['excluded'],strict=True):
                need(len(watts)==2 and 0<=min(watts)<=max(watts)<1.e-8,'native protection interval')
                need(len(errors)==len(means)==3 and 0<=min(errors)<=max(errors)<1.e-8,'native agreement')
                rows=points[u,db]['limits'][index:end]
                need(rows.count(None)==excluded,'native infeasibility count')
                valid=[s for s in rows if s is not None]
                for j,v in enumerate(means):
                    actual=statistics.fmean(s[j]for s in valid)if valid else 0.
                    need(abs(v-actual)<1.e-8,'native mean')
            index=end
        need(index==1000,'native completeness')
    need(len(special)==1 and len({digest(states[u]['starts'][1][1])for u in states})==6,'seed versus second state')
    return tables


def compare(tables,refs):
    out={}
    for label in ('4a','4b','8a','8b'):
        source=refs['readings'][label]
        if label.startswith('4'):
            order=[(u,10 if label=='4a'else 20)for u in source['x']]
        else:
            order=[(6 if label=='8a'else 1,v)for v in source['x']]
        items=[]
        for j,(u,d) in enumerate(order):
            upper=tables[u,d]['means']
            bad=len(tables[u,d].get('infeasible',[]))
            allowance=source['four_pixel_increment']
            values=[delta(upper[min(2,i)],v[j],allowance) if upper is not None else
                    dict(ceiling=None,reading=v[j],allowance=allowance,margin=None,outside=None)
                    for i,v in enumerate(source['values'])]
            items.append(dict(U=u,db=d,infeasible=bad,methods=dict(zip(FIVE,values,strict=True))))
        gaps=[t['margin']for z in items for t in z['methods'].values() if t['margin'] is not None]
        out[label]=dict(points=items,count=len(items)*5,comparable=len(gaps),
                        minimum=min(gaps,default=None),maximum=max(gaps,default=None),above=sum(v>1.e-7 for v in gaps))
    disputed={}
    for label in ('7a','7b'):
        t=refs['readings'][label]
        results={}
        for key in ('file_db','caption_db'):
            db=t[key]
            y=tables[6,db]['means']
            items={k:delta(y[min(j,2)]/6,x,.005)for j,(k,x)in enumerate(zip(PER_HU,t['means'],strict=True))}
            results[key]=dict(db=db,comparison=items,outside=sum(g['outside']for g in items.values()))
        disputed[label]=results
    return dict(order=FIVE,axes=out,legends=disputed,total=sum(v['count']for v in out.values()),
                comparable=sum(v['comparable']for v in out.values()),infeasible=sum(len(q.get('infeasible',[]))for q in tables.values()),
                outside=sum(v['above']for v in out.values()))


def load(root=HERE):
    q=read(root.parent/'bounds.json')
    refs=read(root.parent/'reference.json')
    states={u:read(root/f'cursors-{u}.json')for u in range(1,6)}
    states[6]=dict(users=6,starts=read(root.parent/'pcg64.json'))
    mt={u:read(root/f'control-{u}.json')for u in range(1,7)}
    points={(u,d):read(root/f'limits-{u}-{d}.json')for u in range(1,7)for d in series(u)if (u,d)not in {(6,20),(6,12)}}
    return points,mt,states,q,refs


def recompute():
    points,mt,states,q,refs=load()
    return compare(validate(points,mt,states,q),refs)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--users',type=int,choices=range(1,7),help='also recompute this full set of upper bounds')
    parser.add_argument('--regenerate',action='store_true',help='regenerate all 1,000 generator boundaries for the selected count')
    parser.add_argument('--mat',type=Path,help='new directory for three MATLAB exchange files, requires --users')
    args=parser.parse_args()
    summary=recompute()
    need(json.loads(json.dumps(summary))==read(HERE/'results.json'),'summary')
    print('Reading intervals above the rate bound',summary['outside'],'of',summary['comparable'],'comparable readings;',summary['total'],'total')
    if args.users is None and (args.regenerate or args.mat):
        parser.error('Select a user count')
    if args.users:
        from axis_limits import bound_at
        from axis_exchange import packet
        from scipy.io import savemat
        import numpy as np
        u=args.users
        data,mt,states,q,refs=load()
        selected=states[u]
        cfg=read(HERE.parent/'configuration.json')
        if args.regenerate:
            fresh=cursors(cfg,u)
            need(fresh['starts']==selected['starts'],'all input states')
            if u==6:
                final=read(HERE.parent/'observed-0960.json')[-1]
                need(digest(fresh['last'])==final['rng']['after'],'terminal state')
            else:
                need(fresh['last']==selected['last'],'terminal state')
        tables=validate(data,mt,states,q)
        for d in series(u):
            result,_=bound_at(cfg,selected,u,d)
            original=tables[u,d]
            need(result['infeasible']==original.get('infeasible',[]),'feasibility mask')
            if 'protected'in original:
                need(np.max(abs(np.asarray(result['protected'])-original['protected']))<1.e-8,'power interval')
            keep=lambda q:np.array([v for v in q['limits']if v is not None])
            gap=np.max(abs(keep(result)-keep(original)),initial=0.)
            need(gap<1.e-8,'limits')
            print(u,d,'maximum difference',float(gap))
        if args.mat:
            args.mat.mkdir(exist_ok=False)
            for a,b in [(0,400),(400,800),(800,1000)]:
                bundle=packet(cfg,u,selected,{d:v for (r,d),v in data.items()if u==r},a,b)
                with (args.mat/f'axis-{u}-{a}.mat').open('xb')as fp:
                    savemat(fp,bundle)
