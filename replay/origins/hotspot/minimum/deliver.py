"""Produce and verify constrained solutions on the 100 W, six-stream panel."""
import argparse
import json
import time
from reserve import *
from instant_solver import downlink


def filename(index,part):
    return f'floor-{index}-{part}.json'


def solve(index,n=1000):
    floor=FLOORS[index]
    with limits(100.,10.**.3):
        data=prepare(n)
        tick=time.perf_counter()
        z=optimize(data,floor)
        elapsed=time.perf_counter()-tick
    rows=[]
    for i in range(0,n,500):
        sl=slice(i,min(i+500,n))
        out=dict(index=index,floor=floor,first=i,stop=sl.stop)
        for k in ('theta','prices','weights','rates','power','margin','angle','gap','evaluations',
                  'steps','restarts','blocked','stopped','minimum_before','minimum_after','restore_calls','restore_steps'):
            out[k]=z[k][sl].tolist()
        out['initial']=z['path'][sl,0].tolist()
        rows.append(out)
    return dict(seconds=elapsed,parts=rows)


def load(index):
    chunks=[]
    for part in range(2):
        row=json.loads((HERE/filename(index,part)).read_text(encoding='utf8'))
        need((row['index'],row['floor'],row['first'],row['stop'])==
              (index,FLOORS[index],500*part,500*(part+1)),'range and target')
        chunks.append(row)
    return {k:np.concatenate([r[k]for r in chunks])for k,x in chunks[0].items()
            if isinstance(x,list)}


def audit(index,z,inputs):
    H,G,B,t,base=inputs
    n=len(H);k=10
    floor=FLOORS[index]
    w=z['weights'];p=z['prices']
    a=z['theta']
    need(w.shape==(n,6) and p.shape==(n,16) and a.shape==(n,25),'physical dimensions')
    need(w.min()>=0. and np.max(abs(w.sum(axis=1)-1.))<1.e-12 and
         p.min()>0. and np.max(abs(p.sum(axis=1)-100.))<1.e-8,'simplex and budget')
    # Recreate the dual solution from protected-only prices.
    fn=evaluator(floor)
    t0,init=ready(inputs,floor)
    for name,v in init.items():need(np.max(abs(v-z[name]))<1.e-7,'starting repair')
    seed=fn(H,G,B,t0,np.full((n,6),1./6),base)
    need(np.max(abs(seed['rate']-z['initial']))<1.e-7,'starting score')
    y=fn(H,G,B,a,w,base)
    F=combine(H,G,B,a)
    W,rs,m,pw=downlink(F,y,k)
    gap,angle=residuals(y,w,True)
    err=dict(price=np.max(abs(y['p']-p)),rate=np.max(abs(rs-z['rates'])),
             gap=np.max(abs(gap-z['gap'])),angle=np.max(abs(angle-z['angle'])),
             margin=np.max(abs(m-z['margin'])),power=np.max(abs(pw-z['power'])))
    need(max(err.values())<5.e-8,'cold reconstruction')
    need(rs.min()>=floor-1.e-8 and m.min()>=-1.e-8 and
         np.max(abs(pw-100.))<1.e-8,'all links meet their target')
    need(np.min(rs.sum(axis=1)-z['initial'])>=-1.e-8,'nondecreasing objective')
    need(np.array_equal(z['stopped'],(~z['blocked'])&(z['angle']<=1.e-5)&
                        (z['gap']<=1.e-5)),'stopping decision')
    # A positive surplus share should correspond to positive SINR slack.
    d=y['R'].diagonal(axis1=-2,axis2=-1).real
    surplus=p-goals(6,floor)*(1./d-p)
    err['surplus']=np.max(abs(surplus-surplus.sum(axis=1)[:,None]*np.pad(w,((0,0),(10,0)))))
    need(err['surplus']<1.e-7 and surplus.sum(axis=1).min()>0.,'surplus redistribution')
    return {k:float(v)for k,v in err.items()}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--target',type=float,choices=FLOORS,default=.5)
    parser.add_argument('--draws',type=int,choices=range(2,1001),metavar='N',default=32)
    parser.add_argument('--output',type=Path,help='new directory for full-precision output')
    args=parser.parse_args()
    j=FLOORS.index(args.target)
    result=solve(j,args.draws)
    if args.output:
        args.output.mkdir(parents=True,exist_ok=False)
        for i,t in enumerate(result['parts']):
            (args.output/filename(j,i)).write_text(json.dumps(t,allow_nan=False)+'\n',encoding='utf8')
    R=np.vstack([r['rates']for r in result['parts']])
    print('Floor',args.target,'minimum',R.min(),'mean sum',R.sum(axis=1).mean())
    print('Reached tolerance',sum(sum(c['stopped'])for c in result['parts']),'of',len(R))
