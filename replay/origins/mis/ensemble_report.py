"""Aggregate fixed-budget histories without dropping difficult starts."""
from pathlib import Path
import numpy as np
from aperture import HERE,need,read,SENSE,pack
from ensemble import LAWS,Echo,seed_batch,observations,derivative,DB
from chartformat import Canvas,ticks,axis,INK,GREEN,GOLD,ORANGE,BLUE,MUTED,GREY,legend,line,key,chartfile
from comm_report import table

VARIABLES=['minimum','epigraph','violation','best','penalty','multiplier_change','gradient','slack']
FINAL=['trial','initial','final','best','hit_step','steps','evaluations','line_failures','inner_misses',
       'penalty','multiplier_change','gradient','slack','violation']


def inspect(model,r):
    i=r['first'];j=r['stop'];x=np.asarray(r['raw'])
    need(r['outer']==30 and r['inner']==8 and i<j<=min(i+32,6000),'group dimensions')
    need(np.all(np.isfinite(x))and x.shape==(j-i,len(FINAL))and
        np.array_equal(x[:,0],np.arange(i,j)),'row coverage')
    phase=seed_batch(model,i,j)
    initial=observations(model,phase)[0].min(axis=1)
    need(max(abs(x[:,1]-initial))<1.e-7,'matches initial phase')
    need(np.min(x[:,3]-np.maximum(x[:,1],x[:,2]))>-1.e-8,'best observed')
    y=np.asarray(r['average'])
    need(y.shape==(30,len(VARIABLES)) and min(np.diff(y[:,3]))>=-1.e-8,'running maximum')
    need(min(y[:,2])>=0. and min(y[:,2]+y[:,0]-y[:,1])>=-1.e-8,'fairness violation')
    w=x[:,[2,13,3,9,10,11,12]].mean(axis=0)
    need(np.max(abs(y[-1,[0,2,3,4,5,6,7]]-w))<1.e-8,'history alignment')
    valid=(x[:,13]<=1.e-6)&(x[:,10]<=1.e-6)&(x[:,11]<=1.e-5)
    passed=(x[:,11]<=1.e-5)&(x[:,12]<=1.e-6)
    need(valid.sum()==r['outer_stop'] and passed.sum()==r['final_stationary'],'stopping diagnostics')
    need(min(x[:,4:].ravel())>=-1.e-9 and max(x[:,4])<=240 and max(x[:,8])<=30,'counts')
    win=int(np.argmax(x[:,3]))
    need(i+win==r['winner']and abs(r['peak']-x[win,3])<1.e-9,'block winner')
    peak=0.
    for col,field in [(3,'phases'),(2,'last')]:
        a=np.array(r[field])
        z=r['best_certificate'if col==3 else 'end_certificate']
        ids=np.array(z['scheduled'if col==2 else 'schedule'])
        weights=np.asarray(z['weights'if col==2 else 'multipliers'])
        f,m=model.choose(a)
        val,G=model.gradient(a,ids)
        need(min(weights)>=0. and abs(sum(weights)-1)<1.e-7 and
             max(abs(f-val))<1.e-7,'selected offsets and multipliers')
        peak=max(peak,abs(np.linalg.norm(weights@G)-z['gradient']),abs(weights@(val-min(val))-z['slack']),
                 abs(min(val)-x[win,col]))
    need(peak<1.e-7 and r['check']<1.e-7,'selected derivative')
    return x,y*(j-i),peak


def group_summary(scene,law,rows):
    model=Echo(scene,LAWS[law])
    start=0
    paths=np.zeros((30,8));arrays=[];peak=0.
    for t in rows:
        need((t['law'],t['first'])==(law,start),'complete set')
        start=t['stop']
        x,series,err=inspect(model,t)
        paths+=series
        arrays.append(x)
        peak=max(peak,err)
    need(start==6000,'all starts')
    paths/=start
    X=np.vstack(arrays)
    top=max(rows,key=lambda r:r['peak'])
    phase=np.array(top['phases'])
    evaluation=model.metrics(phase)
    need(abs(evaluation['worst']-top['peak']*DB)<1.e-7,'best design')
    m=X[:,2]*DB
    z=dict(starts=start,groups=len(rows),inner=8,outer=30,
        sweeps=int(X[:,5].sum()),calls=int(X[:,6].sum()),inner_misses=int(X[:,8].sum()),
        failed_searches=int(X[:,7].sum()),outer_pass=sum(r['outer_stop']for r in rows),
        final_pass=sum(r['final_stationary']for r in rows),
        initial_mean=float(np.mean(X[:,1])*DB),final_mean=float(m.mean()),
        final_SE=float(m.std(ddof=1)/np.sqrt(start)),median=float(np.median(m)),
        winner=top['winner'],peak=evaluation['worst'],best_target=evaluation['per_target'],
        worst_qp=max(q['qp_gap']for q in rows),best_stop=top['best_certificate']['passed'],
        monotone_loss=int(sum(X[:,3]-X[:,2]>1.e-7)),
        nested=[dict(n=t,highest=float(X[:t,3].max()*DB),median=float(np.median(X[:t,3])*DB))
                  for t in [200,300,1200,2400,4800,6000]])
    return z,paths,X,peak


def overlay(paths,raw):
    c=Canvas(1188,971,'3  /  5  /  6     |     What changes across 6,000 paired starts?',
        'Three by three targets. Each design gets 30 outer iterations and at most eight proximal steps per iteration. Each panel uses all starts.')
    key(c,82,115,'Single-PRI scale',GREEN,dot=False)
    key(c,336,115,'Recovered scale',ORANGE,dot=False)
    key(c,636,115,'Current return',INK,dot=False)
    key(c,884,115,'Best so far',INK,'7 5',dot=False)
    labels=['Mean minimum SINR (dB)','Mean fairness violation, log10',
            'Final minimum SINR by percentile (dB)','Mean stationarity residual, log10']
    z=list(range(1,31));t=[1,5,10,15,20,25,30]
    order=np.arange(101)
    for i,title in enumerate(labels):
        lines=[]
        for color,name in zip([GREEN,ORANGE],LAWS,strict=True):
            a,b=paths[name],raw[name]
            if i==0:
                lines+=[(z,a[:,0]*DB,color,True),(z,a[:,3]*DB,color,False)]
            elif i==1:
                lines.append((z,np.log10(np.maximum(1.e-12,a[:,2])),color,True))
            elif i==2:
                for j in (2,3):
                    lines.append((order,np.percentile(b[:,j],order)*DB,color,j==2))
            else:
                lines.append((z,np.log10(np.maximum(1.e-12,a[:,6])),color,True))
        r=np.concatenate([col[1]for col in lines])
        xt,axis_name=([0,20,40,60,80,100],'Percentile of returns')if i==2 else(t,'Outer iteration')
        xy=axis(c,85+585*(i%2),199+359*(i//2),443,211,title,xt,ticks(r,start=min(r)),axis_name)
        for x,y,color,solid in lines:line(c,xy,x,y,color,2.3,solid)
    c.label(36,892,'SINR is averaged in dB. The right column plots log10 after averaging nonnegative residuals, with a floor at 10⁻¹².',14,MUTED)
    c.label(36,925,'Fairness uses the current log-SINR epigraph. The gradient uses the updated weights on each active placement.',14,MUTED)
    return c.finish()


def numbers(folder=HERE/'ensemble',root=SENSE):
    scene=read(root/'settings.json')['points'][0]
    take=[r for f in sorted(folder.glob('batch-*.json')) for r in read(f)]
    need(len(take)==376 and all(t['law']==list(LAWS)[j%2]for j,t in enumerate(take)),'order')
    summary={};paths={};raw={};history=[];worst=0.
    for name in LAWS:
        rows=[r for r in take if r['law']==name]
        z,y,x,gap=group_summary(scene,name,rows)
        summary[name]=z;paths[name]=y;raw[name]=x
        worst=max(worst,gap)
        history.extend(dict(law=name,outer=j+1,**dict(zip(VARIABLES,t)))for j,t in enumerate(y))
    left,right=raw.values()
    need(np.array_equal(left[:,0],right[:,0]),'identical trial indices')
    summary['fields']=FINAL
    summary['max_error']=worst
    paired={}
    for i in (1,2,3):
        change=(right[:,i]-left[:,i])*DB
        paired[FINAL[i]]=dict(mean=float(change.mean()),SE=float(change.std(ddof=1)/np.sqrt(len(change))),
            percentiles=np.percentile(change,[0,5,50,95,100]).tolist(),negative=int(sum(change<0.)))
    summary['paired_archive_minus_single']=paired
    return summary,table(history),overlay(paths,raw)


if __name__=='__main__':
    from compare import same,tabular
    report,csv,svg=numbers()
    same(report,read(HERE/'ensemble-statistics.json'),'ensemble')
    tabular(csv,HERE/'ensemble-history.csv')
    need(svg==(HERE/'ensemble.svg').read_text(encoding='utf8'),'graph')
    print('12,000 numerical histories verified. Largest selected-state discrepancy',report['max_error'])
