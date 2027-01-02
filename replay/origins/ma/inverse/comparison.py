"""Aggregate the deterministic placement and sampling comparisons."""
import csv
import io
import math
import json
import statistics as st
from pathlib import Path
from experiment import (MA,HERE,N,M,POWER,TAGS,LEVELS,require,np,baseline,
                        setting,Geometry,region,lattice,load_bank,bounds)
from sweep import SEARCH

CHANGE=1.e-7
STATIONARY=1.e-4
METHODS=('fixed','original','repeat','inverse','rate','common','lattice','warm')


def read(p):
    return json.loads(p.read_bytes())


def load_csv(p):
    return list(csv.DictReader(p.read_text(encoding='utf8').splitlines()))


def table(rows):
    stream=io.StringIO()
    out=csv.DictWriter(stream,list(rows[0]),lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
    return stream.getvalue()


def flat(root=MA,folder=HERE,recheck=False):
    ctrl={(r['key'],int(r['layout'])):r for r in load_csv(root/'controls/per-layout.csv')}
    chart={int(float(r['x'])):float(r['value'])for r in load_csv(root/'curves/fig07.csv')
           if r['curve']=='MA-ZF' and int(r['panel'])==N}
    geo=Geometry(N,region(N,2.))
    fw=[read(folder/'frame'/f'layout-{i:02d}.json')for i in range(50)]
    bank=load_bank(root)
    output=[];audit=[]
    for j,db in enumerate(LEVELS):
        group=read(folder/'results'/f'level-{j:02d}.json')
        key=setting(db)
        source,k=baseline(db,root)
        aligned=read(root/'robust/results'/(key+'.json'))
        require(len(group)==50 and aligned['count']==1000 and aligned['key']==key,'exact layout set')
        for i,row in enumerate(group):
            old=ctrl[key,i]
            rec=aligned['rows'][i]
            ac=fw[i]
            require((row['key'],row['layout'],row['order'],row['db'],row['kappa'])==
                    (key,i,SEARCH,db,k) and rec['id']==ac['layout']==i,'matched layout')
            require(len(ac['records'])==len(LEVELS) and ac['records'][j]['db']==db,'second start')
            item=ac['records'][j]
            u,b=np.array(bank['folded'][i][:M]),np.array(bank['gain'][i][:M])
            designs=dict(row['designs'])
            for tag in ('common','lattice','warm'):
                designs[tag]=dict(item[tag])
            designs['common'].update(position=ac['common'],log=ac['log'])
            require(tuple(designs)==METHODS,'expected alternatives')
            for tag,z in designs.items():
                t=np.asarray(z['position'])
                require(t.shape==(N,2) and np.isfinite(t).all(),'position')
                margin=min(geo.slack(t.ravel()).min(),min(geo.b-abs(t.ravel())))
                require(margin>=-2.e-9 and abs(margin-z['margin'])<1.e-12,'physical constraints')
                if tag=='fixed':require(np.array_equal(t,lattice(N,.5)),'fixed reference')
                if tag=='original':require(np.array_equal(t,source[i]),'original mobile start')
                if tag in TAGS:
                    require(max(z['L0']-z['L1'],z['L1']-z['mean_bound'],z['mean_bound']-z['rate'],
                                z['rate']-z['upper'])<=1.e-7,'mathematical order')
                    if i==0 or recheck:
                        q=bounds(t,u,b,k)
                        require(max(abs(v-z[w]) for v,w in zip(q,('L0','L1','mean_bound','upper')))<1.e-7,
                                'three ZF bounds')
                log=z['log']
                if log:
                    require(log['final']>=log['initial']-1.e-9 and log['calls']>0 and
                            log['steps']<=320,'retained feasible starting value')
                require(abs(z['order_change'])<5.e-6 and abs(z['check_change'])<1.e-7,
                        'independent accuracy tests')
                audit.append(dict(db=db,layout=i,method=tag,
                   calls=log.get('calls',0),steps=log.get('steps',0),
                   kept=int(log.get('used',False)),exit=log.get('status',''),
                   budget=int(log.get('limit',False)),solver_pass=int(log.get('stationarity',False)),
                   rate_residual=z['physical_residual'],rate_pass=int(z['physical_residual']<=STATIONARY),
                   margin=z['margin'],search_minus_finite=z['order_change'],check_minus_finite=z['check_change'],
                   gradient_change=z['gradient_change']))
            f=designs['fixed'];o=designs['original']
            require(max(abs(f['legacy']-float(old['fixed_equal'])),abs(o['legacy']-float(old['mobile_equal'])))<1.e-7,
                    'archived equal-stream rates')
            scores={tag:z['rate']for tag,z in designs.items()}
            require(scores['rate']>=scores['original']-1.e-6 and scores['warm']>=scores['common']-1.e-6 and
                    scores['lattice']>=scores['fixed']-1.e-6,'paired optimization')
            candidates=('original','rate','lattice','warm','common','inverse','repeat','fixed')
            winner=max(candidates,key=lambda s:scores[s])
            exact=o['rate']-f['rate']
            output.append(dict(key=key,db=db,layout=i,**scores,
                L0=o['L0'],L1=o['L1'],Lstar=o['mean_bound'],upper=o['upper'],
                delta01=o['L1']-o['L0'],delta1star=o['mean_bound']-o['L1'],jensen=o['rate']-o['mean_bound'],
                placement=exact,short=o['legacy']-f['legacy'],aligned=rec['means'][6]-rec['means'][2],
                physical=o['mc']-f['mc'],mc=o['mc'],mc_se=o['mc_se'],legacy=o['legacy'],
                se_raw=f['paired_se'],se_rotated=rec['sd'][2]/math.sqrt(aligned['count']),
                e_raw=o['mc']-f['mc']-exact,e_rotated=rec['means'][6]-rec['means'][2]-exact,
                e_short=o['legacy']-f['legacy']-exact,
                delta_repeat=scores['repeat']-o['rate'],delta_inverse=scores['inverse']-o['rate'],
                delta_rate=scores['rate']-o['rate'],delta_warm=scores['warm']-scores['lattice'],
                delta_common=scores['common']-f['rate'],warm_end=scores['warm']-scores['common'],
                delta_frame=scores['common']-scores['lattice'],delta_cold=scores['lattice']-o['rate'],
                delta_seeded=scores['warm']-o['rate'],
                label=winner,portfolio=scores[winner],gain=scores[winner]-o['rate'],
                extra=scores[winner]-scores['rate']))
        require(abs(chart[db]-st.mean(z['legacy']for z in output[-50:]))<1.e-7,'main chart anchor')
    return output,audit


def aggregate(output,audit):
    lines=[];budget=[]
    for db in LEVELS:
        data=[v for v in output if v['db']==db]
        require(len(data)==50,'50 paired layouts')
        row=dict(db=db,layouts=50)
        for k in data[0]:
            if k in ('db','key','layout','label') or k.startswith('se_'):continue
            samples=[v[k]for v in data]
            row[k]=st.mean(samples)
            row[k+'_se_layout']=st.stdev(samples)/math.sqrt(50.)
            if k.startswith('delta_')or k in ('gain','extra','placement','warm_end'):
                row[k+'_wins']=sum(y>CHANGE for y in samples)
                row[k+'_losses']=sum(y< -CHANGE for y in samples)
        row['mc_conditional_se']=math.sqrt(sum(z['mc_se']**2 for z in data))/len(data)
        for tag in ('raw','rotated'):
            delta=row['e_'+tag]
            sigma=math.sqrt(sum(z['se_'+tag]**2 for z in data))/len(data)
            require(sigma>0 and math.isfinite(delta/sigma),'sampling variability')
            row[tag+'_conditional_se']=sigma
            row[tag+'_standardized_error']=delta/sigma
        row['mc_minus_expected']=row['mc']-row['original']
        row['historical_minus_expected']=row['legacy']-row['original']
        lines.append(row)
        for tag in METHODS:
            group=[r for r in audit if r['db']==db and r['method']==tag]
            require(len(group)==50,'all methods included')
            v=dict(db=db,method=tag,layouts=len(group))
            for k in ('calls','steps','kept','budget','solver_pass','rate_pass'):
                v[k]=sum(r[k]for r in group)
            v['min_margin']=min(r['margin']for r in group)
            for k in ('rate_residual','search_minus_finite','check_minus_finite','gradient_change'):
                v['max_'+k]=max(abs(r[k])for r in group)
            v['selected']=sum(z['label']==tag for z in data)
            budget.append(v)
    require(sum(b['selected']for b in budget)==len(output),'one choice per layout')
    return lines,budget


def products(root=MA,folder=HERE,recheck=False):
    rows,audit=flat(root,folder,recheck)
    lines,budget=aggregate(rows,audit)
    return {n+'.csv':table(z)for n,z in [('paired',rows),('summary',lines),('budget',budget)]}


if __name__=='__main__':
    for name,text in products().items():
        require((HERE/name).read_text('utf8')==text,name)
    print('Verified 550 paired layouts and 4400 equal-stream rates.')
