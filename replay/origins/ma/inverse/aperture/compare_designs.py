"""Paired layout comparison and checks for the full 100 by 11 aperture study."""
import argparse
import json
import math
import statistics as st
from pathlib import Path
from coordinate import (MA,HERE,EXTRA,N,M,D,DIST,LEVELS,POWER,Region,
                        np,require,value,sum_rate,RESCORE)
from comparison import load_csv,table,read,STATIONARY

PANELS=('main','additional')
EPS=1.e-6


def check_one(ap,gains,x,old,eight,layout,deep):
    db=x['db']
    k=10.**(db/10.)
    beta=gains*POWER/((1.+k)*M)
    initial=x['initial']
    v=x['bound']
    picked=initial['selected']
    require(len(picked)==len(set(picked))==N and 0<=min(picked)<=max(picked)<len(ap.aperture),
            'six elements')
    array=ap.aperture[picked]
    refined=np.asarray(x['position'],float)
    require(refined.shape==array.shape and max(np.abs(refined).ravel())<=3.+1.e-8,'positions')
    for t in [array,refined]:
        h=t[:,None,:]-t[None,:,:]
        sep=np.sqrt((h*h).sum(axis=2)+np.eye(N))
        require(np.min(sep)>=DIST-1.e-8 and np.all(np.max(abs(t),axis=0)<=[3.+1.e-8,2.+1.e-8]),
                'rectangle and separation')
    raw=value(ap.responses,picked,k,beta,D)
    require(abs(raw-initial['history'][-1])<1.e-8 and x['raw']<=raw+1.e-8,'proxy score')
    require(initial['inverses']==len(initial['history'])==N*(1+initial['cycles'])
            and initial['candidates']<=len(ap.aperture)*initial['inverses'] and
            min(np.diff(initial['history'][N-1:]))>-1.e-8,'exchange trace')
    log=x['log']
    require(x['margin']>=-2.e-9 and x['residual']>=0. and abs(x['difference'])<1.e-7 and
            x['rate']>=x['raw']-1.e-7 and abs(float(old['spaced'])-v['previous'])<1.e-7,
            'physical optimization and common baseline')
    if deep:
        # Higher quadrature orders for both bounds and both scores.
        # Keep the comparison coefficients and physical controls fixed.
        from orthogonal import windows
        control=windows(N,ap.u,gains,np.array([3.,2.]),DIST,k,POWER,order=128)['spaced']
        hi=ap.certify(k*N,beta,control,np.array(v['center']),np.asarray(v['coefficients']),0,160)
        require(abs(hi['upper']-v['upper'])<1.e-8,'integration order')
        for label,t in [('raw',array),('rate',refined)]:
            fine=sum_rate(t,ap.u,gains,k,POWER,order=RESCORE+16)
            require(abs(fine-x[label])<1.e-7,'endpoint score')
    many=float(old['rate'])
    one=float(old['pair1'])
    previous=v['previous']
    bound=v['upper']
    both=max(x['rate'],many)
    best=both if eight is None else max(both,float(eight['portfolio']))
    require(bound>=best-1.e-7 and bound<=previous and
            previous>0. and 0<=v['subset']<32,'upper versus achieved')
    return dict(panel=old['panel'],layout=layout,db=db,raw=x['raw'],single=x['rate'],
        pair1=one,multi=many,best_two=both,known=best,previous=previous,upper=bound,
        raw_vs_one=x['raw']-one,single_vs_one=x['rate']-one,
        single_vs_many=x['rate']-many,refine=x['rate']-x['raw'],optional=both-many,
        tightening=previous-bound,previous_gap=previous-best,unresolved=bound-best,
        old_pct=100.*(previous-best)/previous,new_pct=100.*(bound-best)/bound,
        old_one=int(100.*(previous-best)<=previous),new_one=int(100.*(bound-best)<=bound),
        proxy=raw,active=v['subset'],interpolation=v['interval'],linear=v['envelope'],
        design_gap=v['discrete_gap'],order_change=v['quad_check'],stable=int(initial['stable']),
        moves=initial['moves'],inverses=initial['inverses'],candidates=initial['candidates'],
        stationarity=int(x['residual']<=STATIONARY),residual=x['residual'],margin=x['margin'],
        calls=log['calls'],steps=log['steps'],budget=int(log['limit']))


def collect(folder=HERE,deep=False):
    bank=read(MA/'inputs/geometry.json')
    old={(int(z['layout']),int(z['db'])):z for panel in PANELS
         for z in load_csv(HERE.parent/f'search-{panel}.csv')}
    earlier={(int(z['layout']),int(z['db'])):z for z in load_csv(HERE.parent/'paired.csv')}
    require(len(old)==1100 and len(earlier)==550 and EXTRA==0,'reference sets')
    for i in range(100):
        data=read(folder/f'states/layout-{i:02d}.json')
        require(data['layout']==i and data['extra']==0 and [z['db']for z in data['levels']]==list(LEVELS),
                'fixed panel')
        u=np.array(bank['folded'][i][:M])
        b=np.array(bank['gain'][i][:M])
        ap=Region(u)
        for x in data['levels']:
            tag=(i,x['db'])
            require((tag in earlier)==(i<50)and old[tag]['panel']==PANELS[i//50],'matched layout')
            yield check_one(ap,b,x,old[tag],earlier.get(tag),i,deep)


def averages(rows):
    results=[]
    for panel in PANELS:
        for db in LEVELS:
            part=[s for s in rows if s['db']==db and s['panel']==panel]
            require(len(part)==50,'exactly 50 per panel')
            data=dict(panel=panel,db=db,layouts=len(part))
            for name in ('raw single pair1 multi best_two known previous upper '
                         'raw_vs_one single_vs_one single_vs_many refine optional tightening '
                         'previous_gap unresolved old_pct new_pct').split():
                v=[r[name]for r in part]
                data[name]=st.mean(v)
                data[name+'_se']=st.stdev(v)/math.sqrt(len(v))
                data[name+'_median']=st.median(v)
            for name in ('old_one new_one stable moves inverses candidates stationarity '
                         'calls steps budget').split():
                data[name]=sum(s[name]for s in part)
            data.update(wins=sum(r['single_vs_many']>EPS for r in part),
                        losses=sum(r['single_vs_many']< -EPS for r in part),
                        tighter=sum(r['tightening']>EPS for r in part),
                        largest=max(r['new_pct']for r in part),
                        worst=max(part,key=lambda r:r['new_pct'])['layout'])
            results.append(data)
    return results


def products(folder=HERE,deep=False):
    rows=list(collect(folder,deep))
    average=averages(rows)
    result={k:sum(r[k]for r in average)for k in
            'layouts old_one new_one stable moves inverses candidates stationarity calls steps budget wins losses tighter'.split()}
    result.update(max_order=max(r['order_change']for r in rows),
                  smallest_margin=min(r['margin']for r in rows),
                  largest_residual=max(r['residual']for r in rows),
                  minimum_gap=min(r['unresolved']for r in rows),
                  max_prior_pct=max(r['old_pct']for r in rows),
                  max_pct=max(r['new_pct']for r in rows),
                  known_better=sum(r['known']>r['best_two']+EPS for r in rows),
                  max_tightening=max(r['tightening']for r in rows))
    return {'original.csv':table(rows[:550]),'additional.csv':table(rows[550:]),
            'means.csv':table(average),'assessment.json':json.dumps(result,allow_nan=False,indent=2)+'\n'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--deep',action='store_true')
    parser.add_argument('--new',type=Path)
    flags=parser.parse_args()
    for name,data in products(flags.new or HERE,flags.deep).items():
        if flags.new:
            with (flags.new/name).open('xb')as f:f.write(data.encode('utf8'))
        else:require((HERE/name).read_text('utf8')==data,'comparison '+name)
    print('Checked 1100 paired configurations and two measured positions per setting.')

