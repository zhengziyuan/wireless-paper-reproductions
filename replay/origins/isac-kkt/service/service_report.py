"""Check the discrete two-direction service constraint on every saved draw."""
import csv
import io
import json
import numpy as np
from constrained import (ID,LABELS,HERE,layout,need,decode,physical,Model,CHECK,TOL,
                         verify_derivatives)
from drawing import Chart,INK,SLATE,LIGHT,TEAL,BLUE,PURPLE,nice

def audit(seed,record,reference):
    need(record['seed']==seed,'channel')
    points=layout()[0]
    ref=decode(record['reference'],4)
    x=points[46].active([seed])
    base=physical(x,ref)
    need(abs(base[0]-float(reference['rate']))<1.e-7 and
         abs(base[1]+float(reference['nmse']))<1.e-7 and
         abs(sum(base[2:])-float(reference['overlap']))<1.e-7,
         'same fixed solution used to set the thresholds')
    need(np.max(abs(base-record['baseline']))<1.e-7,'reference metrics')
    result=[]
    for k,title,d in zip(ID,LABELS,record['data'],strict=True):
        need(d['id']==k and d['chosen'] in (-1,0,1),'mode')
        x=points[k].active([seed])
        mode=Model(x,ref,base)
        state=decode(d['solution'],4)
        v=physical(x,state)
        need(np.max(abs(v-d['metrics']))<1.e-7,'reported metrics')
        change=(v[1:]-base[1:])/mode.level
        need(np.min(change)>=-TOL-1.e-9 and sum(v[2:])>1.e-14,'sensing thresholds')
        q=mode.encode(*state)
        err=mode.conditions(q)
        need(np.max(abs(v-mode.values))<1.e-7 and
             abs(err-d['kkt'])<2.e-5*max(1.,err),'projected residual')
        scores=[r['rate'] if r['feasible']else -np.inf for r in d['runs']]+[base[0]]
        need(len(scores)==3 and abs(v[0]-scores[d['chosen']])<1.e-7 and
             v[0]>=max(scores)-1.e-7,'selected rate')
        row=dict(seed=seed,setting=k,mode=title,reference_rate=base[0],
                 nmse_ceiling=-base[1],first_floor=base[2],second_floor=base[3],rate=v[0],
                 nmse=-v[1],first=v[2],second=v[3],slack=min(change),chosen=d['chosen'],
                 residual=d['kkt'],grazing=mode.grazing,converged=int(d['kkt']<=CHECK))
        for j,r in enumerate(d['runs']):
            for field in ('status','iterations','evaluations','feasible','rate','residual'):
                row[f'start{j}_{field}']=r.get(field,'')
        row['gain']=v[0]-(result[0]['rate']if result else v[0])
        result.append(row)
    return result


def brief(data,title):
    take=[r for r in data if r['mode']==title]
    def vector(k):
        return np.array([r[k]for r in take])
    calls=[r[f'start{i}_status']for r in take for i in (0,1)]
    gap=vector('gain')
    return dict(mode=title,rate=float(vector('rate').mean()),nmse=float(vector('nmse').mean()),
            paired=float(gap.mean()),se=float(gap.std(ddof=1)/10.),
            higher=int(sum(gap>1.e-6)),lower=int(sum(gap< -1.e-6)),
            stopped=int(vector('converged').sum()),worst_slack=float(min(vector('slack'))),
            grazing=int(sum(vector('grazing')<=2.e-6)),
            fixed_returns=int(sum(vector('chosen')<0)),second=int(sum(vector('chosen')==1)),
            limits=int(sum(k==9 for k in calls)),ordinary=int(sum(k==0 for k in calls)),
            visible_both=int(np.sum((vector('first')>1.e-10)&(vector('second')>1.e-10))))


def scatter(data,summary,*,improved=False):
    title=('ISAC    /    Joint rotation at fixed sensing quality' if improved else
           'ISAC    /    Keeping both sensing directions while optimizing rate')
    c=Chart(1250,678,title,
            '30 dBm   ·   b = 2   ·   100 paired channels   ·   Both axes show sum rate in bit/s/Hz   ·   Above the diagonal favors rotation')
    limit=nice([0.,max(v['rate']for v in data)],5)
    high=limit[-1]
    headings=['Only the BS rotates','Only the RIS rotates','Both rotate']
    for i,(s,h,col)in enumerate(zip(summary[1:],headings,[BLUE,PURPLE,TEAL],strict=True)):
        x=67+404*i;y=160;d=312
        c.label(x,y-35,h,19,col,bold=True)
        def X(z):return x+d*z/high
        def Y(z):return y+d*(1-z/high)
        for a in limit:
            c.path([(x,Y(a)),(x+d,Y(a))])
            c.path([(X(a),y),(X(a),y+d)])
            c.label(x-14,Y(a)+5,f'{a:g}',13,SLATE,'end')
            c.label(X(a),y+d+23,f'{a:g}',13,SLATE,'middle')
        c.path([(x,y+d),(x+d,y)],SLATE,1.4,'5 5')
        fixed=[r for r in data if r['mode']=='fixed']
        tested=[r for r in data if r['mode']==s['mode']]
        for a,b in zip(fixed,tested,strict=True):
            need(a['seed']==b['seed'],'same observation')
            c.data.append(f'<circle cx="{X(a["rate"]):.2f}" cy="{Y(b["rate"]):.2f}" '
                          f'r="3.4" stroke="{col}" stroke-width="1.7" fill="white"/>')
        c.label(x+d/2,y+d+51,'Both orientations fixed',14,INK,'middle',True)
        c.label(x,y+d+86,f"Paired gain   {s['paired']:+.3f}  ±  {s['se']:.3f} SE",16,col,bold=True)
        c.label(x,y+d+113,f"{s['higher']} higher  /  {s['lower']} lower  /  {100-s['higher']-s['lower']} tied",14)
    c.path([(32,608),(1218,608)])
    c.label(32,636,'For each channel, all four designs must match or improve two power levels and the normalized pattern error of one fixed reference.',14)
    footer=('Nested starts, then selective continuation. All modes optimize beams and phases. Ties use a 0.000001 rate threshold. Points can coincide.'
            if improved else 'Same two-start search per mode. Locked orientations still allow phase updates. Ties use a 0.000001 rate threshold. Points can coincide.')
    c.label(32,660,footer,14,SLATE)
    return c.end()


def products(folder=HERE):
    data=[]
    points=json.loads((folder.parent/'results/run-046.json').read_bytes())
    for i,v in enumerate(csv.DictReader(io.StringIO(points['csv'])),1):
        r=json.loads((folder/'results'/f'seed-{i:03d}.json').read_bytes())
        need(i==int(v['seed']),'reference index')
        data.extend(audit(i,r,v))
        if i<=3:verify_derivatives(i,decode(r['reference'],4))
    need(len(data)==400,'complete')
    summary=[brief(data,k)for k in LABELS]
    s=io.StringIO()
    w=csv.DictWriter(s,fieldnames=list(data[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(data)
    return dict(csv=s.getvalue(),summary=summary,svg=scatter(data,summary))


if __name__=='__main__':
    result=products()
    need(result['svg']==(HERE/'service.svg').read_text('utf8'),'paired plot')
    for x,y in zip(result['summary'],json.loads((HERE/'service.json').read_bytes()),strict=True):
        for k,v in x.items():
            if v!=y[k]:need(abs(v-y[k])<1.e-7,'summary')
    a=csv.reader(io.StringIO(result['csv']))
    b=csv.reader(io.StringIO((HERE/'service.csv').read_text('utf8')))
    for r,t in zip(a,b,strict=True):
        for x,y in zip(r,t,strict=True):
            if x!=y:need(abs(float(x)-float(y))<1.e-7,'paired rows')
    print('Compared 400 service-preserving designs with 100 physical references.')
