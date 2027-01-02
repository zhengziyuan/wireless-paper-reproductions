"""Audit each complete joint run and compare its finite set of candidate beams.

A run is identified by (physical setting, draw). For each target, the
candidate pool contains all eligible *final* beam states on that draw,
beginning with the local one. Ties prefer the local design. A change of
power is applied to the actual signal and interference powers.
"""
import csv
import io
import json
from pathlib import Path
from collections import Counter
from rolling import (ROOT,np,layout,need,MEASURES,check_geometry,FIELDS,
                     OPTIONS,example)
from checkpoint import POLISH
from rescan import (ordering,choose,REPLACED,sources,load_signals,
                    read_grid,BASE,estimate,paired,csv_data,gain)
from transfer_audit import read_trials,same,compare,METRICS

RESID=('w_residual','phase_residual','rotation_residual')
INTEGERS=('id','origin','steps','trials','shrinks','held','cauchy','mask_changes','seed','along','binding')


def reference():
    """Rebuild the incumbent table from the physical papers' earlier runs."""
    prior,_,_=choose(read_trials(POLISH),load_signals(POLISH),read_grid(BASE)[1])
    return prior


def load(record,i,cap,ref,witness=True):
    z=record['report']
    need(z['id']==i and z['count']==100,'one hundred draws per setting')
    f=csv.DictReader(io.StringIO(record['csv']))
    need(tuple(f.fieldnames)==FIELDS,'columns')
    rows=list(f)
    reason=np.array([row['reason']for row in rows])
    need(len(rows)==100 and set(reason)<=set(OPTIONS),'statuses')
    data={k:np.array([float(row[k])for row in rows])for k in FIELDS if k!='reason'}
    for name in INTEGERS:
        a=data[name]
        need(np.all(a==a.astype(int))and np.all(a>=0.),'integer '+name)
        data[name]=a.astype(int)
    need(np.isfinite(np.stack(list(data.values()))).all(),'finite')
    need((data['seed']==np.arange(1,101)).all() and (data['id']==i).all(),'index')
    need(np.array_equal(ref['source'],data['origin']),'source')
    need(np.all(data['steps']<=cap)and (data['steps'][reason=='budget']==cap).all(),
         'accepted steps')
    same(ref['utility'],data['start_utility'],2.e-7)
    check_geometry(data)
    t=layout()[0][i]
    same(data['utility'],data['rate']-t.rho*data['nmse'])
    diff=data['utility']-data['start_utility']
    need(diff.min()>=-2.e-9,'monotone physical acceptance')
    norm=np.maximum.reduce([data[h]for h in RESID])
    need((norm>=0.).all() and (data['start_gradient']>=0.).all(),'nonnegative residuals')
    need(np.array_equal(norm<=1.e-5,reason=='residual'),'physical terminal residuals')
    expected=dict(initial=int((data['start_gradient']<=1.e-2).sum()),
          after=int((norm<=1.e-2).sum()),tighter=int((norm<=1.e-5).sum()),
          steps=int(data['steps'].sum()),more=int((diff>1.e-7).sum()),
          gain=float(diff.mean()),maximum=float(diff.max()),
          budget=int((reason=='budget').sum()),stalled=int((reason=='no_progress').sum()),
          newton=int((data['steps']-data['cauchy']).sum()))
    for key,value in expected.items():same(z[key],value,2.e-8)
    if witness:
        item=record['example']
        need(item['id']==i and item['seed']==1,'witness label')
        a,b=example(item,0)
        for key in METRICS:same(a[key][0],ref[key][0],2.e-7)
        for key in MEASURES:same(b[key][0],data[key][0],2.e-7)
    need(np.min(data['horizon'])>=0. and (data['along']<=data['steps']).all(),
         'near-horizon diagnostics')
    branch_norm=np.maximum.reduce([data['horizon'],data['slack'],data['w_residual'],data['phase_residual']])
    data.update(reason=reason,residual=norm,branch_norm=branch_norm)
    signal=np.array(record['powers'],float)
    if t.shape==(2,2) and t.k==2:
        need(signal.shape==(100,5)and np.isfinite(signal).all()and
             np.min(signal[:,1:])>=0.,'two-user link powers')
    else:
        need(signal.size==0,'unexpected powers')
    return data,signal


def bank(folder=ROOT,part=range(390),witness=True):
    runs={}
    ps={}
    previous=reference()
    budget=json.loads((folder/'protocol.json').read_bytes())['steps']
    for i in part:
        record=json.loads((folder/'results'/f'run-{i:03d}.json').read_bytes())
        entry,stored=load(record,i,budget,previous[i],witness)
        runs[i]=entry
        if stored.size:ps[i]=stored
    return runs,ps,previous


def pool(runs,powers):
    """Every winner is a terminal beam, all source labels index this bank."""
    direct={i:{k:x[k]for k in METRICS}for i,x in runs.items()}
    local={i:dict(z,source=np.full(100,i+REPLACED,dtype=int))for i,z in direct.items()}
    trials={i:dict(seed=v['seed'],**{'after_'+k:v[k] for k in ('rate','nmse','overlap')})
            for i,v in runs.items()}
    best,tests,rejected=choose(trials,powers,local)
    for i,z in best.items():
        z['source']-=REPLACED
        need(min(z['source'])>=0 and max(z['source'])<390,'source range')
        need((z['utility']>=direct[i]['utility']-1.e-9).all(),'local candidate')
    return direct,best,tests,rejected


def diagnostics(data):
    def column(h):
        return np.concatenate([v[h]for v in data.values()])
    def summarize(r):
        return dict(loose=int((r<=.01).sum()),target=int((r<=1.e-5).sum()),
           median=float(np.median(r)),p95=float(np.percentile(r,95)),worst=float(r.max()))
    counts={k:int(column(k).sum())for k in ('steps','trials','shrinks','mask_changes','held','cauchy')}
    counts.update(dict(along=int(column('along').sum()),binding=int((column('binding')>0).sum()),
         weak=int((column('overlap')<1.e-10).sum()),upper_nmse=int((column('nmse')>.99999).sum()),
         uses=int((column('held')>0).sum()),
         changed=int((column('mask_changes')>0).sum()),
         grazing=int((column('minimum_cosine')<=1.e-7).sum()),
         minimum_cosine=float(column('minimum_cosine').min())))
    return dict(n=len(column('seed')),termination=dict(Counter(column('reason').tolist())),
                before=summarize(column('start_gradient')),after=summarize(column('residual')),
                blocks={k:summarize(column(k))for k in RESID},counts=counts,
                branch=summarize(column('branch_norm')))


def native(folder,runs):
    files=sorted((folder/'native').glob('cases-*.json'))
    observed={}
    peak=np.zeros(len(MEASURES)-1)
    versions=set()
    for f in files:
        data=json.loads(f.read_bytes())
        keys=tuple(data['keys'])
        versions.add(data['release'])
        need(keys==MEASURES[1:],'native columns')
        cases=data['cases']
        if isinstance(cases,dict):cases=[cases]
        need(len(cases)==data['checked'] and 100*len(cases)==data['count'],'MATLAB count')
        err=[]
        for item in cases:
            i=item['id']-5000
            need(i in runs and i not in observed and item['n']==100,'native index')
            observed[i]=item
            y=runs[i]
            same(item['means'],np.array([y[k].mean()for k in keys[:3]]),1.e-8)
            a=np.asarray(item['err'])
            need((a>=0.).all()and max(a[:8])<1.e-8 and max(a[8:])<1.e-6,'native tolerance')
            err.append(a)
        local=np.max(err,axis=0)
        same(local,data['peak'],1.e-12)
        peak=np.maximum(peak,local)
    need(set(observed)==set(runs),'complete physical reconstruction')
    return dict(maxima=dict(zip(MEASURES[1:],peak.tolist(),strict=True)),checked=100*len(runs),
                matlab=sorted(versions))


def physical_examples(folder,best,*,sample=None):
    """Provide MATLAB with reference records for 390 × 3 physical designs."""
    from rolling import decode,core_metrics
    points=layout()[0]
    if sample is None:
        sample=[]
        for i in range(390):
            f=folder/'results'/f'run-{i:03d}.json'
            sample.append(json.loads(f.read_bytes())['example'])
    need(len(sample)==390,'complete witness inputs')
    out=[]
    for i,p in enumerate(points[:390]):
        x=p.active([1])
        j=int(best[i]['source'][0])
        s=points[j]
        need(p.contains(s),'compatible example')
        for label,source,key in [(0,i,'previous'),(1,i,'solution'),(2,j,'solution')]:
            w,t,a=decode(sample[source][key],p.m)
            if label==2:w=w*np.sqrt(p.power/s.power)
            y=core_metrics(x.seed,x.diagnostics(w[None],t[None],a[None]))
            check_geometry(y)
            if label==2:
                for k in METRICS:same(y[k][0],best[i][k][0],1.e-7)
            out.append(dict(id=i,stage=label,source=source,
                    **{k:float(y[k][0])for k in MEASURES}))
    return csv_data(out)


def summarize(folder=ROOT,witness=True,with_native=True,*,evidence=None):
    if evidence is None:
        runs,signals,previous=bank(folder,witness=witness)
        sample=None
    else:
        need(not with_native,'new runs require their own native verification')
        runs,signals,previous,sample=evidence
        need(not witness or sample is not None,'missing fresh examples')
    direct,best,tests,rejected=pool(runs,signals)
    points,names=layout()
    settings=[]
    for i,row in best.items():
        current=points[i]
        ids=list(row['source'])
        d=runs[i]
        z=dict(id=i,rho=current.rho,other=int(sum(j!=i for j in ids)),
            scaled=int(sum(current.dbm!=points[j].dbm for j in ids)),
            changed_weight=int(sum(current.rho!=points[j].rho for j in ids)),
            rate_count=len(ids),start_loose=int((d['start_gradient']<=1.e-2).sum()),
            loose=int((d['residual']<=1.e-2).sum()),steps=int(d['steps'].sum()),
            evaluations=int(d['trials'].sum()),**{u:int((d['reason']==u).sum())for u in OPTIONS})
        for key in METRICS:
            for label,states in [('previous_',previous),('local_',direct),('',best)]:
                z[label+key],z[label+key+'_se']=estimate(states[i][key])
            for label,upper,lower in [('local_',direct,previous),('selection_',best,direct),
                                      ('combined_',best,previous)]:
                diff=upper[i][key]-lower[i][key]
                v=paired(diff)
                if key=='utility':need(diff.min()>=-5.e-7,'previous and direct comparisons')
                for k,value in zip(('gain','gain_se','up','down'),v,strict=True):
                    z[label+key+'_'+k]=value
        settings.append(z)
    order={k:ordering(data)for k,data in [('previous',previous),('local',direct),('chosen',best)]}
    for tag in ('previous','chosen'):
        need(not any(item['failed']for item in order[tag].values()),'nested finite sets')
    diagnostics_by_group={}
    for label,select in [('all',lambda p:True),('zero',lambda p:p.b==0),
              ('continuous',lambda p:p.b!=0),('rho10',lambda p:p.rho==10)]:
        part={i:d for i,d in runs.items()if select(points[i])}
        r=diagnostics(part)
        for kind,upper,lower in [('coupled',direct,previous),('pool',best,direct),
                                  ('total',best,previous)]:
            r[kind]=gain(np.concatenate([upper[i]['utility']-lower[i]['utility']for i in part]))
        diagnostics_by_group[label]=r
    report=dict(orders=order,statistics=diagnostics_by_group,
                tests=tests,overlap_rejections=rejected,
                changes={k:int(sum(z[k] for z in settings))for k in ('other','scaled','changed_weight')})
    if with_native:report['native']=native(folder,runs)
    return {'audit.json':report,'settings.csv':csv_data(settings),'selection.csv':sources(best),
            'witnesses.csv':physical_examples(folder,best,sample=sample)if witness else ''}


def verify(folder=ROOT):
    files=summarize(folder)
    compare(files['audit.json'],json.loads((folder/'audit.json').read_bytes()))
    need(files['selection.csv']==(folder/'selection.csv').read_text(encoding='utf8'),'draw choices')
    for name in ('settings.csv','witnesses.csv'):
        compare_table(folder/name,files[name])


def compare_table(path,s):
    rows=csv.DictReader(io.StringIO(s))
    with path.open(encoding='utf8')as g:
        for a,b in zip(rows,csv.DictReader(g),strict=True):
            need(set(a)==set(b),'settings fields')
            for k in a:same(float(a[k]),float(b[k]),2.e-7)


if __name__=='__main__':
    verify()
    print('Verified per-channel joint optimization, candidate selection and 390 witnesses.')



