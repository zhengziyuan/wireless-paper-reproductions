"""Measure full-physics changes and computational effort beyond cycle 100."""
from follow import *
from plots import Canvas,axis,curve,MUTED,BLUE,ORANGE,GREEN,PURPLE,INK

KEYS=('follow','switch')
BUDGETS=(200,400,600)
EPS=1.e-7


def upper(j):
    with (TOP/'ceilings'/f'draws-{j:02d}.csv').open(encoding='utf8')as f:
        rows=list(csv.DictReader(f))
    need([int(r['draw'])for r in rows]==list(range(COUNT)),'ceiling alignment')
    return np.array([float(v['any_upper'])for v in rows])


def values(j):
    q,ids=source(j)
    base=np.asarray(q['raw']['Alternating'])
    top=upper(j)
    series={'AO20':np.asarray(q['raw']['AO20']),'AO100':base,
            'Joint':np.asarray(q['raw']['Joint'])}
    stat={}
    peak=0.
    if len(ids):
        raw={k:[f.read_text(encoding='utf8')for f in sorted(HERE.glob(f'case-{j:02d}-{k}-*.csv'))]
             for k in KEYS}
        checks,extra=validate(j,raw)
        peak=max(checks.values())
    for k in KEYS:
        calls=steps=blocked=0
        failed=[]
        if len(ids):
            a=extra[k]
            failed=ids[a[:,5]==0.]
            calls=int(sum(a[:,2]-a[:,3]))
            steps=int(sum(a[:,1]-100))
            blocked=int(sum(a[:,4]))
        stat[k]=dict(extra_steps=steps,extra_calls=calls,passed=COUNT-len(failed),blocked=blocked,
                     capped=len(failed)-blocked)
        for i,b in enumerate(BUDGETS):
            y=base.copy()
            if len(ids):y[ids]=a[:,9+i]
            need(min(y-base)>-EPS and min(top-y)>-EPS,'attainability interval')
            series[f'{k}{b}']=y
    d=q['description']
    info=dict(case=j,panel=q['panel'],index=q['index'],users=d['users'],
              factor_dB=round(10.*np.log10(d['ratio'])),elements=round(100000.*d['amplitude']),
              active=len(ids))
    return info,series,stat,peak


def paired(x,y):
    r=x-y
    return dict(mean=r.mean(),se=r.std(ddof=1)/np.sqrt(len(x)),
          positive=int(sum(r>EPS)),equal=int(sum(abs(r)<=EPS)),negative=int(sum(r<-EPS)))


def writer(rows):
    f=io.StringIO()
    t=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
    t.writeheader()
    for row in rows:
        t.writerow({k:format(y,'.11g')if isinstance(y,(float,np.floating))else y for k,y in row.items()})
    return f.getvalue()


def report():
    results=[];deltas=[];totals=[]
    with limits(P,TARGET):
        for j in range(35):
            info,a,stats,check=values(j)
            totals.append(check)
            results.append(dict(**info,**{n:r.mean()for n,r in a.items()},
                     **{n+'_'+k:v for n,d in stats.items()for k,v in d.items()}))
            for x,y in [('follow600','AO100'),('switch600','AO100'),('Joint','AO100'),
                        ('Joint','follow600'),('Joint','switch600'),('switch600','follow600')]:
                deltas.append(dict(**info,left=x,right=y,**paired(a[x],a[y])))
    need(sum(q['active']for q in results)==6833 and len(deltas)==210,'paired coverage')
    return dict(means=writer(results),differences=writer(deltas),cold=max(totals))


def chart(text):
    rows=list(csv.DictReader(io.StringIO(text)))
    c=Canvas(1130,580,'Does a joint update help after 100 alternating cycles?',
      '100 W     /     20 dB satellite factor     /     1,000 paired trials per user count     /     Unfinished trajectories retained')
    for x,k,col in [(68,'Continue alternating',BLUE),(374,'Switch to joint steps at 100',GREEN),
                    (748,'Joint from initialization (600)',ORANGE)]:
        c.dot(x,109,col,4.)
        c.label(x+15,114,k,14,col,bold=True)
    p=rows[11]
    need(int(p['users'])==6 and int(p['factor_dB'])==20,'six-user panel')
    budgets=[100,*BUDGETS]
    y=[float(p[k])for k in ('AO100','Joint','follow600','switch600')]
    a=.05*np.floor((min(y)-.01)/.05)
    b=.05*np.ceil((max(y)+.01)/.05)
    tick=.1 if b-a>.36 else .05
    axis1=axis(c,95,193,418,252,'Six users   /   Mean sum rate (bit/s/Hz)',budgets,
          np.arange(a,b+tick*.99,tick).round(3),'Total outer steps allowed')
    for i,k in enumerate(KEYS):
        curve(c,axis1,[(100,float(p['AO100']))]+[(v,float(p[k+str(v)]))for v in BUDGETS],[BLUE,GREEN][i])
    X,Y=axis1
    c.dot(X(600),Y(float(p['Joint'])),ORANGE,5.8,True)
    panel=rows[6:12]
    need([int(r['users'])for r in panel]==list(range(1,7)),'user counts')
    fields=['follow600','switch600','Joint']
    delta=[[(int(r['users']),float(r[k])-float(r['AO100']))for r in panel]for k in fields]
    y=[v for items in delta for _,v in items]
    low=.05*min(0,np.floor((min(y)-.001)/.05))
    high=.05*np.ceil((max(y)+.001)/.05)
    axis2=axis(c,658,193,403,252,'Change from AO100   (bit/s/Hz)',range(1,7),
              np.arange(low,high+.02,.05).round(3),'Hotspot users')
    for items,col in zip(delta,[BLUE,GREEN,ORANGE],strict=True):curve(c,axis2,items,col)
    c.label(43,535,'Only trials missing the cycle 100 stopping test continue. Both branches inherit identical phases and powers at the fork.',14,INK)
    c.label(43,558,'One alternating cycle can use more objective evaluations than a joint step. The source table counts calls to the physical model.',13,MUTED)
    return c.finish()


if __name__=='__main__':
    q=report()
    for k in ('means','differences'):
        need((HERE/(k+'.csv')).read_text(encoding='utf8')==q[k],k)
    need((HERE/'budget.svg').read_text(encoding='utf8')==chart(q['means']),'vector graph')
    print('All 6833 unfinished states, 13666 continuations. Physical return error',q['cold'])
