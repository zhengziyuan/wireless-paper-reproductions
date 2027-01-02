"""Reprice shared RIS commands and refine their physical max-min value.

Every candidate is priced anew in the finite-distance model. Only command
angles transfer. Several budgets can refer to precisely the same channel.
The separate PA baselines always use the AP command at their own budget.
"""
from pathlib import Path
from collections import Counter
import argparse
import json
import time
import sys
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path[:0]=[str(ROOT),str(ROOT.parent/'polish')]
from dense_links import channels,need,np,FullProblem,phase_block,CO
from solve_exact import pack,Prices,METHODS,ARCH
sys.path.insert(0,str(CO/'elevated'))
from price_balance import balanced as single_price
from verify_exact import codes
from search import Point,direction,maximum,correct,certify,solve,MEMORY,BACKTRACKS
from power import TOL

AP='AP-AO'
STAT='MR-S-TS'
FAST='MR-TTS-TS'
COHERENT=(AP,STAT,FAST)
STEPS=150


def groups(cfg):
    return (AP,FAST) if cfg.single else COHERENT


def bank():
    result={}
    for _,i,cfg in codes():
        key=('S'if cfg.single else 'M')+format(i,'03d')
        result[key]=cfg
    need(len(result)==216,'settings')
    return result


def same(cfg):
    return tuple(sorted((k,v)for k,v in cfg.fields().items()if k not in ('power','limit')))


def load(path):
    data={}
    for group in ('multi','single'):
        for p in sorted((path/'states').glob(group+'-*.json')):
            for d in json.loads(p.read_bytes()):
                key=('M'if group=='multi'else 'S')+format(d['id'],'03d')
                need(key not in data and d.get('key',key)==key,'unique tag')
                data[key]=d
    cfgs=bank()
    need(data.keys()==cfgs.keys()and all(q['settings']==cfgs[k].fields()for k,q in data.items()),
         'full grid')
    return data


class DensePoint(Point):
    def block_norm(self):
        if not self.ap:return None
        return float(max(np.linalg.norm(phase_block(self.x.ch,self.sol['v'],i)(v)[1])
                         for i,v in enumerate(self.x.phase)))

    def snapshot(self):
        return dict(value=self.g,upper=self.sol['upper'],gradient=maximum(self.grad),
                    block=self.block_norm(),balanced=bool(self.balanced()))

    def final(self):
        need(self.sol['certified'],'fixed phase')
        return pack(self.method,self.sol,self.x.phase,self.snapshot())


def recover(p,q):
    """Reset dual prices after a failed certificate. Never weaken TOL."""
    import power
    n=p.c.u
    count=p.c.j+1
    if p.mr is not None:
        # The directions are fixed. Re-center the power LP at the feasible
        # endpoint instead of the initial upper value. Recover both prices.
        b=p.fixed
        x,t,r,_=power.allocation(b,q['value']/(1.+q['value']))
        v=x.reshape(p.c.j,n)/p.mr.power
        signal,den,watts,gt=p.mr.metrics(v)
        u=max(b.fractions(t,r)[0])
        need(0.<u<1.,'bounded MR price')
        lower=float(min(signal/den))
        upper=float(u/(1.-u))
        gap=(upper-lower)/max(upper,1.)
        need(max(watts)<=p.c.cfg.power+1.e-7 and gt<=p.c.cfg.limit+1.e-8,'reset power')
        alt=dict(q,v=v,t=t,rho=r,value=lower,upper=upper,sinr=signal/den,
                 power=watts,gt=float(gt),gap=gap,certified=bool(-1.e-9<=gap<=TOL))
        yield correct(p,certify(p,alt))
    else:
        # Reuse each price vector only as a starting point, then re-evaluate
        # the dual bound over all beam directions and measure the primal.
        for t,r in [(q['t'],q['rho']),(.5*(q['t']+1./n),.5*(q['rho']+1./count)),
                    (np.ones(n)/n,np.ones(count)/count)]:
            trial=solve(p,start=dict(t=t,rho=r))
            yield correct(p,certify(p,trial))


def reprice(ch,name,phase,last=None):
    state=ch.moments(phase)
    mr=None if name==AP else state.mr(name==FAST)
    p=FullProblem(state,mr)
    q=correct(p,certify(p,solve(p,start=last)))
    fired=int('price_correction'in q or 'face'in q)
    if not q['certified']and last is not None:
        reset=correct(p,certify(p,solve(p)))
        need(reset['value']<=q['upper']+1.e-6 and q['value']<=reset['upper']+1.e-6,
             'cold and warm intervals')
        if reset['certified']or reset['gap']<q['gap']:q=reset
    if not q['certified']and ch.j==1 and name==AP:
        alt,_=single_price(p)
        need(alt['value']>=q['value']-1.e-8 and alt['value']<=q['upper']+1.e-6,
             'one-satellite prices')
        q=alt
        fired=1
    if not q['certified']:
        for alt in recover(p,q):
            need(alt['value']<=q['upper']+1.e-6 and q['value']<=alt['upper']+1.e-6,
                 'reset intervals')
            if (alt['certified']or alt['gap']<q['gap'])and alt['value']>=q['value']-1.e-8:
                q=alt
                fired=2
            if q['certified']:break
    return DensePoint(state,name,q),fired


def beyond(p,start):
    """Do not use success flags for the outer phase problem."""
    if not p.sol['certified']:return False
    if start is None:return True
    return p.g>start.g


def proposals(cfgs,key,archives):
    """Collect compatible frequency, layout, aperture and channel controls."""
    cfg=cfgs[key]
    for label,data in archives.items():
        for tag,other in cfgs.items():
            if same(cfg)!=same(other):continue
            for method in groups(other):
                if label=='first'and method==AP:continue
                command=data[tag]['methods'][method]['angles']
                yield (label,tag,method),np.exp(1j*np.asarray(command))


def screen(ch,name,choices):
    pick=None
    origin=None
    points=[]
    for label,phase in choices:
        p,repaired=reprice(ch,name,phase)
        need(p.sol['certified'],('screen',ch.cfg.fields(),name,label,p.g,p.sol['gap'],p.sol['rho'],p.sol.get('face')))
        if beyond(p,pick):
            pick=p
            origin=label
        points.append([*label,p.g,p.sol['upper'],repaired])
    need(pick is not None,'selection')
    return pick,origin,points


def boundary(g,p,h,step):
    return float(max(1.e-4*(.5**h)*(g@step),2.e-14*max(1.,p.g)))


def local(start,cap=STEPS):
    """Angle ascent using the power-price differential and a feasible line search."""
    p=start
    status='steps'
    memory=[];exceptions=[];path=[]
    counts=Counter()
    near=0.;tried=0;repairs=0;changed=0
    for j in range(cap):
        if p.balanced():
            status='gradient'
            break
        g=p.grad.ravel()
        d=direction(g,memory)
        if d@g<=0.:
            status='direction'
            break
        for h in range(BACKTRACKS):
            if tried>=2*cap:
                status='proposals'
                break
            step=d*(.5**h)
            trial=p.x.phase*np.exp(1j*step.reshape(p.x.phase.shape))
            tried+=1
            try:
                q,repair=reprice(p.x.ch,p.method,trial,p.sol)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as err:
                if isinstance(err,ValueError)and not str(err).startswith(
                    ('power LP status','finite prices','bracket','direct endpoint replay')):raise
                counts['failed']+=1
                exceptions.append([j,h,type(err).__name__])
                continue
            repairs+=int(bool(repair))
            if not q.sol['certified']:
                counts['gap']+=1
                exceptions.append([j,h,'gap',q.g,q.sol['upper']])
                continue
            near=max(near,q.sol['gap'])
            if q.g-p.g<boundary(g,p,h,d):
                counts['reject']+=1
                continue
            y=g-q.grad.ravel()
            sy=float(step@y)
            if sy>1.e-10*np.linalg.norm(step)*np.linalg.norm(y):
                memory.append((step,y,sy))
                memory=memory[-MEMORY:]
            counts['accept']+=1
            changed+=int(q.mask!=p.mask)
            p=q
            path.append([h,p.g,maximum(p.grad)])
            break
        else:
            status='backtrack'
            break
        if status=='proposals':break
    if p.balanced():status='gradient'
    need(sum(counts.values())==tried and p.g>=start.g and p.sol['certified'],'monotone search')
    log=dict(start=start.snapshot(),end=p.snapshot(),exit=status,counts=dict(counts),tried=tried,
             worst_closed=near,repairs=repairs,exceptions=exceptions,changed=changed,path=path)
    return p,log


def log_record(point,source,record):
    return dict(pick=list(source),best=point.snapshot(),max_upper=max(z[4]for z in record),
                worst_gap=max((e-v)/max(1.,e)for _,_,_,v,e,_ in record),screen=record)


def priced(key,cfgs,channels_in,stage,cap=STEPS):
    cfg=cfgs[key]
    ch,direct,_,_=channels(cfg)
    choices=list(proposals(cfgs,key,channels_in))
    methods={};rows={};journal={}
    prices=Prices()
    prices.case=key
    with prices.installed():
        for name in groups(cfg):
            p,origin,rec=screen(ch,name,choices)
            rows[name]=log_record(p,origin,rec)
            if stage=='joint':
                p,report=local(p,cap)
                journal[name]=report
            else:
                need(stage=='pool','stage')
            methods[name]=p.final()
        if stage=='pool'and not cfg.single:
            for i,method in enumerate(COHERENT):
                cold,_=reprice(direct,method,direct.default)
                need(cold.sol['certified'],'direct')
                methods[METHODS[i]]=pack(METHODS[i],cold.sol,None,None)
                if i:
                    angle=np.exp(1j*np.asarray(methods[AP]['angles']))
                    pa,_=reprice(ch,method,angle)
                    need(pa.sol['certified'],'selected AP phases')
                    methods[METHODS[i+3]]=pack(METHODS[i+3],pa.sol,None,None)
    need(set(methods)==set(groups(cfg) if stage=='joint'else (ARCH if cfg.single else METHODS)),
         'strategy keys')
    return dict(id=int(key[1:]),key=key,settings=cfg.fields(),profile='exact',stage=stage,
                methods=methods,offers=rows,search=journal,prices=prices.stats())


def input_rows(stage,folder=HERE):
    sources={'finite':load(ROOT),'main':load(CO/'propagation/sphere')}
    if stage!='pilot':sources['first']=load(folder/'first')
    if stage=='pool':sources['joint']=load(folder/'joint')
    return sources


def run(stage,ids,folder=HERE,seconds=None,cap=STEPS):
    cfgs=bank()
    inputs=input_rows(stage,folder)
    if stage=='pilot':stage='joint'
    start=time.monotonic()
    for i in ids:
        yield priced(list(cfgs)[i],cfgs,inputs,stage,cap)
        if seconds is not None and time.monotonic()-start>=seconds:break


def save(rows,folder):
    need(bool(rows),'nonempty')
    group='multi'if rows[0]['key'][0]=='M'else 'single'
    need(all(r['key'][0]==rows[0]['key'][0]for r in rows),'group')
    folder.mkdir(exist_ok=True,parents=True)
    name=f"{group}-{rows[0]['id']:03d}-{rows[-1]['id']:03d}.json"
    with (folder/name).open('x',encoding='utf8')as f:
        json.dump(rows,f,allow_nan=False,separators=(',',':'))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['joint','pool'])
    parser.add_argument('folder',type=Path)
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--stop',type=int,default=216)
    args=parser.parse_args()
    need(0<=args.first<args.stop<=216,'grid bounds')
    base=args.folder/'joint'if args.stage=='joint'else args.folder
    for row in run(args.stage,range(args.first,args.stop),args.folder):
        save([row],base/'states')
        print(row['key'],row['prices'])

