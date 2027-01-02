"""Compare nested search budgets with geometry-only upper bounds.

The second 50-layout bank is a new panel, not part of the original figure.
The earlier eight-policy bank is read only for the final matched comparison.
"""
import argparse
import math
from pathlib import Path
import statistics as st
from comparison import (HERE,MA,np,N,M,POWER,LEVELS,STATIONARY,require,read,
                        load_csv,table,Geometry,region)
from start_search import STARTS,TAGS,BUDGETS,initial,Coherence,Criterion
from orthogonal import min_correlation

# A numerical tie is not counted as a win.
TOL=1.e-6
SETS=('main','additional')


def feasible(geo,x,tag):
    t=np.array(x,dtype=float)
    require(t.shape==(N,2) and np.isfinite(t).all(),tag)
    v=t.ravel()
    margin=float(min(min(geo.slack(v)),min(geo.b-abs(v))))
    require(margin>=-2.e-9,'box and spacing')
    return v,margin


def check_bank(row,geo,starts,u,b):
    funcs=(Coherence(N,u,b,POWER),Criterion('ZF',N,u,b,1000.,POWER))
    result=[]
    for branch,f in zip(TAGS,funcs,strict=True):
        spec=[]
        for (number,t),z in zip(starts,row['initial'],strict=True):
            require(z['index']==number,'Halton order')
            trial=z[branch]
            log=trial['log']
            v,w=feasible(geo,trial['position'],branch)
            v0=t.ravel()
            f0=f(v0)[0]
            score,g=f(v)
            _,r,c=geo.residuals(v,g)
            require(abs(score-log['final'])<1.e-8 and abs(f0-log['initial'])<1.e-8
                    and abs(w-log['margin'])<1.e-12 and abs(max(r,c)-log['worst'])<1.e-6,
                    'surrogate report')
            require(score>=f0-1.e-8 and (log['used'] or np.array_equal(v0,v)),
                    'fallback design')
            spec.append(dict(calls=log['calls'],steps=log['steps'],cap=int(log['limit']),
                             retained=int(log['used']),stationary=int(max(r,c)<=STATIONARY)))
        for budget in BUDGETS:
            out=dict(layout=row['layout'],method=branch,starts=budget)
            out.update({k:sum(z[k]for z in spec[:budget])for k in spec[0]})
            result.append(out)
    return result


def panels(root=MA,folder=HERE):
    bank=read(root/'inputs/geometry.json')
    baseline={(int(r['layout']),int(r['db'])):r for r in load_csv(folder/'paired.csv')}
    require(len(baseline)==550,'main panel')
    geo=Geometry(N,region(N,2.))
    starts=initial(geo)
    windows=read(folder/'reference-window.json')+read(folder/'reference-other.json')
    require(len(windows)==100,'reference banks')
    candidates=[];budget=[];matched=[]
    for ix,ref in enumerate(windows):
        row=read(folder/'multi'/f'start-{ix:02d}.json')
        require(ref['layout']==row['layout']==ix,'layout')
        u,b=np.array(bank['folded'][ix][:M]),np.array(bank['gain'][ix][:M])
        corr=min_correlation(N,u,region(N,2.),.5)
        require(max(abs(corr-np.asarray(ref['correlation'])).ravel())<1.e-12,'window geometry')
        budget.extend(check_bank(row,geo,starts,u,b))
        for db,h,v in zip(LEVELS,ref['values'],row['levels'],strict=True):
            require(db==h['db']==v['db'] and 0<=max(h['independent'],h['degree_change'])<1.e-7,
                    'quadrature reference')
            sums={name:sum(h[name]) for name in ('simple','orthogonal','box','spaced')}
            for key in sums:
                require(len(h[key])==M and min(h[key])>=0.,'mean-rate ceiling')
            for key,sub in zip(('simple','orthogonal','box'),('orthogonal','box','spaced')):
                require(min(np.asarray(h[key])-h[sub])>=-1.e-7,'nested bounds')
            level=dict(panel=SETS[ix//50],layout=ix,db=db,**sums)
            both=[]
            for tag in TAGS:
                z=v[tag]
                scores=np.asarray(z['scores'],dtype=float)
                win=int(np.argmax(scores))
                require(scores.shape==(STARTS,) and np.all(np.isfinite(scores)) and min(scores)>0.
                        and win==z['best'],'matched physical rank')
                _,margin=feasible(geo,z['position'],tag)
                a=z['log']
                require(abs(margin-z['margin'])<1.e-12 and abs(z['change'])<1.e-7 and
                        z['rate']>=scores[win]-TOL and a['final']>=-1.e-9 and
                        z['rate']<=sums['spaced']+1.e-7 and z['residual']>=0.,
                        'rate and constraint check')
                level.update({tag+str(k):max(scores[:k])for k in BUDGETS})
                level[tag]=z['rate']
                level[tag+'_index']=win
                level[tag+'_passes']=int(z['residual']<=STATIONARY)
                level[tag+'_calls']=a['calls']
                level[tag+'_cap']=int(a['limit'])
                level[tag+'_residual']=z['residual']
                both.append(scores)
            choice=max(TAGS,key=lambda t:level[t])
            require(v['chosen']==choice,'maximum after refinement')
            level['chosen']=choice
            level['rate']=level[choice]
            level['residual']=v[choice]['residual']
            level['passed']=level[choice+'_passes']
            for k in BUDGETS:
                level['pair'+str(k)]=max(max(y[:k])for y in both)
            level['gain4']=level['pair4']-level['pair1']
            level['gain16']=level['pair16']-level['pair1']
            level['gain32']=level['pair32']-level['pair1']
            level['refine']=level['rate']-level['pair32']
            level['total']=level['rate']-level['pair1']
            level['advantage']=level['strong']-level['weak']
            level['gap']=sums['spaced']-level['rate']
            level['relative_pct']=100.*level['gap']/sums['spaced']
            level['spacing']=sums['box']-sums['spaced']
            level['geometry']=sums['orthogonal']-sums['spaced']
            level['passes1pct']=int(level['relative_pct']<=1.)
            candidates.append(level)
            if ix>=50:
                continue
            saved=baseline[ix,db]
            alt={name:float(saved[name])for name in ('original','portfolio','common','warm')}
            require(abs(level['weak1']-alt['common'])<=5.e-6 and
                    abs(level['simple']-float(saved['upper']))<1.e-8,
                    'same anchor and simple bound')
            require(alt['portfolio']<=sums['spaced']+1.e-7,'held designs below reference')
            update=level['rate']-alt['portfolio']
            matched.append(dict(layout=ix,db=db,**alt,rate=level['rate'],
                              vs_original=level['rate']-alt['original'],
                              vs_warm=level['rate']-alt['warm'],vs_eight=update,
                              add_to_eight=max(update,0.),gap_combined=level['gap']+min(0.,update)))
    return candidates,budget,matched

def validate_native(folder=HERE):
    covered=[]
    peak=np.zeros(7)
    for p in sorted((folder/'native').glob('multistart-*.json')):
        a,b=map(int,p.stem.split('-')[1:])
        z=read(p)
        n=b-a
        require(n>0 and (z['layouts'],z['cases'],z['retained'],z['screened'])==
            (n,11*n,22*n,704*n),'native counts')
        errors=np.asarray(z['errors'],float)
        require(errors.shape==(7,)and min(errors)>=0 and
                max(errors[:6])<1.e-7 and errors[6]<5.e-6,'native precision')
        peak=np.maximum(peak,errors)
        covered.extend(range(a,b))
    require(covered==list(range(100)),'native coverage')
    return peak


def stats(a,keys,detail):
    q={'layouts':len(a)}
    require(len(a)==50,'panel size')
    for k in keys:
        vals=[float(r[k]) for r in a]
        require(all(map(math.isfinite,vals)),'finite result')
        q[k]=st.mean(vals)
        if k in detail:
            q[k+'_se']=st.stdev(vals)/math.sqrt(len(a))
            q[k+'_median']=st.median(vals)
            q[k+'_wins']=sum(v>TOL for v in vals)
            q[k+'_losses']=sum(v< -TOL for v in vals)
    return q


def aggregate(candidates,budget,matched):
    summary=[];work=[];compare=[]
    for panel in SETS:
        part=[z for z in candidates if z['panel']==panel]
        for db in LEVELS:
            pair=[z for z in part if z['db']==db]
            detail='gain4 gain16 gain32 refine total advantage gap'.split()
            keys=[k for k in pair[0]if k not in ('panel','layout','db','chosen')
                    and not k.endswith(('_index','_passes','_residual','_calls','_cap'))
                    and k not in ('residual','passed','passes1pct')]
            row=stats(pair,keys,detail)
            for k in ('weak_passes','strong_passes','passed','passes1pct','weak_calls','strong_calls',
                      'weak_cap','strong_cap'):
                row[k]=sum(v[k]for v in pair)
            row['max_residual']=max(v['residual']for v in pair)
            row['weak_chosen']=sum(v['chosen']=='weak'for v in pair)
            row['max_gap']=max(v['gap']for v in pair)
            row['max_pct']=max(v['relative_pct']for v in pair)
            summary.append(dict(panel=panel,db=db,**row))
        for tag in TAGS:
            for n in BUDGETS:
                group=[z for z in budget if SETS[z['layout']//50]==panel and
                       z['method']==tag and z['starts']==n]
                require(len(group)==50,'both initial banks')
                data={k:sum(v[k] for v in group)for k in ('calls','steps','cap','retained','stationary')}
                work.append(dict(panel=panel,method=tag,starts=n,layouts=50,searches=n*50,**data))
    for db in LEVELS:
        pair=[z for z in matched if z['db']==db]
        keys=[k for k in pair[0]if k not in ('layout','db')]
        detail='vs_original vs_warm vs_eight add_to_eight gap_combined'.split()
        compare.append(dict(db=db,**stats(pair,keys,detail)))
    return summary,work,compare


def products(root=MA,folder=HERE):
    # Published results include the independent MATLAB recalculation.
    validate_native(folder)
    return tables(root,folder)


def tables(root,folder):
    # Fresh Python runs do not inherit MATLAB receipts from the archive.
    data,cost,overlap=panels(root,folder)
    total,work,compare=aggregate(data,cost,overlap)
    result={name+'.csv':table(rows)for name,rows in (
        ('multistart',total),('comparison-eight',compare),('matched-eight',overlap),('effort',work))}
    for panel in SETS:
        result['search-'+panel+'.csv']=table([z for z in data if z['panel']==panel])
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    opt=parser.parse_args()
    for name,text in products().items():
        if opt.output:
            opt.output.mkdir(parents=True,exist_ok=True)
            with (opt.output/name).open('x',encoding='utf8',newline='')as f:f.write(text)
        else:
            require(text==(HERE/name).read_text(encoding='utf8'),name)
    print('Checked 100 geometries, 6,400 first stages, 70,400 physical scores, 2,200 final positions.')

