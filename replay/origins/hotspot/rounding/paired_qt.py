"""Paired physical 4b control with two selectors for the same lifted QT step.

The loop always completes 100 cycles. Each branch evolves with its own
beam, surface and dual warm start from the first different choice onward.
"""
import argparse
import json
from pathlib import Path
import sys
from time import perf_counter
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from channel import need,TOTAL
from transfer import parameters,describe,generate,limits,operating_point
from qt_recovered import solvers,stats,initial,check,sample,pack,STRICT,DRAWS,STEPS

POWER=100.
THRESHOLD=10.**.3
NOISE=1.
K=10
U=6
POINTS=(20,100)
SHOW=(0,17,499,999)
NAMES=('legacy','domain')
TREND=('active','rate','alternative','different','rejected','stayed','dropped','surrogate_loss')


def inputs():
    cfg=parameters('4b',U)
    meta=describe(cfg)
    need(meta['users']==U and meta['cells']==25 and meta['source_layout']==11
         and meta['ratio']==100. and meta['watts']==POWER and meta['threshold']==THRESHOLD
         and abs(meta['amplitude']-.28)<1.e-14 and meta['gain']==1.e5 and meta['bandwidth']==2.e8,
         'physical 4b')
    ring=np.asarray(cfg['locations']['pos_user'])[-U:]-np.array([8000.,0.,-5.])
    need(np.max(abs(np.linalg.norm(ring,axis=1)-10.))<1.e-10,'10 m hotspot ring')
    arrays,ids,admission=generate(cfg,TOTAL)
    need(np.array_equal(ids,np.arange(TOTAL)) and TOTAL==1000,'complete paired sample')
    return arrays,meta,admission


def physical(h,protected,w):
    return check(h,protected,w,power=POWER,gamma=THRESHOLD)


def tangent(lifted,c,B,X):
    """Recheck a near-boundary SDP using a residual and Cholesky slack test.

    The default padded bound can exceed the requested tolerance even when
    the proposal is stationary. Keep both the original primal checks and
    the full-space dual test. Only the numerical padding of the latter
    changes if its original value was too large.
    """
    V,proof,direction=lifted.certificate(c,B,X)
    if proof['gap']<=1.e-7:
        return V,proof,direction
    f,D=lifted.value(c,B,V)
    y=np.diag(D@V).real
    S=np.diag(y)-D
    n=len(y)
    shift=max(0.,-float(np.linalg.eigvalsh(S)[0]))
    shift+=32*n*np.finfo(float).eps*(1.+np.linalg.norm(S,'fro'))
    L=np.linalg.cholesky(S+shift*np.eye(n))
    residual=float(np.linalg.norm(S+shift*np.eye(n)-L@L.conj().T,'fro'))
    # Adding the observed residual once more dominates its spectral norm.
    dual=y+shift+residual
    slack=np.diag(dual)-D
    low=float(np.linalg.eigvalsh(slack)[0])
    gap=float(dual.sum()-np.trace(D@V).real)
    need(np.isfinite(gap) and gap>=0. and low>=0.,'shifted SDP dual')
    proof.update(dual=dual.tolist(),dual_min=low,gap=gap,upper=f+gap)
    return V,proof,direction


def secondary(lifted,sdp_factor,c,B,phase):
    """Use the same tangent derivatives with feasible line searches.

    Unrestricted root-finding probes can leave the logarithm's domain.
    Newton and rank-extension trials both require feasible objectives.
    """
    X=np.r_[phase.conj(),1.+0j][:,None]
    for width in range(1,len(X)+1):
        for iteration in range(81):
            V,proof,direction=tangent(lifted,c,B,X)
            if proof['gap']<=1.e-7:
                return V,proof
            g,H,Q,S=sdp_factor.curvature(c,B,X)
            size=np.linalg.norm(g)
            if size<1.e-11 or iteration==80:
                break
            e,R=np.linalg.eigh(H)
            damping=max(0.,-e[0])+max(1.e-14*max(e[-1],1.),min(1.e-3,.01*size))
            v=R@((R.T@g)/np.maximum(e+damping,1.e-16))
            slope=float(g@v)
            need(np.isfinite(slope) and slope>0.,'passive ascent')
            step=sdp_factor.step_matrix(Q,v)
            X=sdp_factor.update(c,B,X,proof['objective'],step,slope)
        need(width<len(X) and np.vdot(direction,S@direction).real<0.,'missing ascent column')
        start=np.column_stack([X,np.zeros(len(X))])
        trial=np.zeros_like(start)
        trial[:,-1]=.3*direction
        X=sdp_factor.update(c,B,start,proof['objective'],trial,0.)
    raise ArithmeticError('no certified passive proposal')


def step(library,d,C,protected,point,draw,i,timing):
    active,lifted,sdp_factor=library
    phase,w,warm,level=point
    hu=d+phase@C
    a0=stats(hu,hu@w)[0]
    clock=perf_counter()
    w,warm,ar=active.solve(hu,protected,w,a0,np.full(K,THRESHOLD),warm,power=POWER)
    a,now,margin,watts=physical(hu,protected,w)
    need(abs(ar['before']-level)<1.e-7 and now>=level-1.e-6,'active consistency')
    tick=perf_counter()
    c,B=lifted.affine(d,C,w,a,NOISE)
    backup=False
    try:
        V,qr=sdp_factor.factor(c,B,phase)
    except (ArithmeticError,ValueError,np.linalg.LinAlgError):
        backup=True
        V,qr=secondary(lifted,sdp_factor,c,B,phase)
    need(max(qr['gap'],ar['gap'])<=1.e-7,'transmit or full-cone bound')
    tock=perf_counter()
    # No generator depends on the selector or the history of other steps.
    rng=np.random.default_rng([316799,draw,i])
    old,free,rc=sample(V,c,B,phase,qr['upper'],rng)
    end=perf_counter()
    timing+=np.array([tick-clock,tock-tick,end-tock])
    pair=[]
    users=[]
    for trial in (old,free):
        h=d+trial@C
        _,score,_,_=physical(h,protected,w)
        need(np.max(abs(abs(trial)-1))<1.e-11,'unit modulus')
        users.append(stats(h,h@w)[1].tolist())
        pair.append((trial,w,warm,score))
    legacy=pair[0][-1]
    fixed=pair[1][-1]
    need(max(abs(rc['incumbent']-now),abs(ar['rate']-now),rc['root_error'])<1.e-7 and
         legacy>=rc['surrogate']-1.e-7 and fixed>=rc['surrogate']+rc['loose']-1.e-7 and
         rc['surrogate']+rc['loose']>=now-1.e-7 and fixed>=now-1.e-7 and
         rc['loose']>=-1.e-8 and rc['valid']+rc['outside']<=DRAWS,'paired bound')
    return dict(pair=pair,users=users,rc=rc,ar=ar,qr=qr,V=V,a0=a0,phase=phase,
                backup=backup,level=level,active=now,watts=watts,margin=margin)


def details(z,i):
    # Store enough to reconstruct the old and new phase choices on this beam,
    # their original QT objective and the two primal/dual subproblem tests.
    old,free=z['pair']
    phase,w,_,_=old
    ar=z['ar']
    qr=z['qr']
    rc=z['rc']
    eig,v=np.linalg.eigh(z['V'])
    r=qr['rank_columns']
    L=v[:,-r:]*np.sqrt(np.maximum(0.,eig[-r:]))
    need(np.max(abs(L@L.conj().T-z['V']))<1.e-10,'factor re-encoding')
    return dict(step=i,beam=pack(w),prior=np.angle(z['phase']).tolist(),
          legacy=np.angle(phase).tolist(),domain=np.angle(free[0]).tolist(),
          before=z['level'],active=z['active'],rates=[old[-1],free[-1]],users=z['users'],
          auxiliary=pack(z['a0']),multipliers=ar['dual'],shift=ar['power_shift'],
          active_minorant=ar['objective'],active_gap=ar['gap'],factor=pack(L),
          diagonal=qr['dual'],passive_minorant=qr['objective'],passive_gap=qr['gap'],
          rounding=rc)


def record():
    return dict(rejected=0,empty=0,valid=0,outside=0,different=0,stayed=0,dropped=0,
                fallback=0,retry=0,rank_above_one=0,max_rank=0,
                worst_drop=0.,largest_loss=0.,min_margin=1.e10,power_error=0.,
                active_gap=0.,passive_gap=0.,root_error=0.,points=[])


def update(m,z,index,i,total):
    rc=z['rc']
    a=z['active']
    rate=z['pair'][index][-1]
    other=z['pair'][1-index][-1]
    chosen=(rc['chosen'],rc['log_only'])[index]
    split=rc['chosen']!=rc['log_only']
    stuck=chosen==0
    down=rate<a-1.e-7
    rank=z['qr']['rank_columns']
    m['rejected']+=int(rc['rejected_first'])
    m['empty']+=int(rc['valid']==0)
    m['valid']+=rc['valid']
    m['outside']+=rc['outside']
    m['different']+=int(split)
    m['stayed']+=int(stuck)
    m['dropped']+=int(down)
    m['fallback']+=int(z['backup'])
    m['retry']+=len(z['ar']['failed_trials'])
    m['rank_above_one']+=int(rank>1)
    m['max_rank']=max(m['max_rank'],rank)
    m['worst_drop']=max(m['worst_drop'],a-rate)
    m['largest_loss']=max(m['largest_loss'],rc['loose'])
    m['min_margin']=min(m['min_margin'],z['margin'])
    m['power_error']=max(m['power_error'],abs(z['watts']-POWER))
    m['active_gap']=max(m['active_gap'],z['ar']['gap'])
    m['passive_gap']=max(m['passive_gap'],z['qr']['gap'])
    m['root_error']=max(m['root_error'],rc['root_error'])
    total[index,i-1]=[a,rate,other,split,rc['rejected_first'],stuck,down,rc['loose']]
    if i in POINTS:
        m['points'].append(dict(active=a,rate=rate,alternative=other,chosen=chosen,
             valid=rc['valid'],outside=rc['outside'],users=z['users'][index]))


def single(library,arrays,draw,timing):
    need(operating_point()==(POWER,THRESHOLD) and DRAWS==2000 and STEPS==100,'budget')
    h,g,r,t=(a[draw]for a in arrays[:4])
    protected=h[:K]
    d=h[K:];C=r[:,:,None]*g[None]
    phase=np.exp(1j*t)
    w,minimum=initial(h,g,r,t)
    _,level,_,_=physical(d+phase@C,protected,w)
    point=[(phase,w,None,level)]*2
    split=0
    history=np.zeros((2,STEPS,len(TREND)))
    records=[record(),record()]
    witness=dict(draw=draw,initial=pack(w),phase=t.tolist(),minimum=minimum,level=level,
                 steps={name:[]for name in NAMES})
    for i in range(1,STEPS+1):
        shared=not split
        first=step(library,d,C,protected,point[0],draw,i,timing)
        second=first if shared else step(library,d,C,protected,point[1],draw,i,timing)
        if shared and first['rc']['chosen']!=first['rc']['log_only']:
            split=i
        for j,z in enumerate((first,second)):
            update(records[j],z,j,i,history)
            if i in (1,*POINTS,split):
                witness['steps'][NAMES[j]].append(details(z,i))
            point[j]=z['pair'][j]
    row=dict(draw=draw,minimum=minimum,initial=level,split=split,
             legacy=records[0],domain=records[1])
    need(records[1]['dropped']==0 and (split or records[0]==records[1]),'paired paths')
    return row,witness,history

def batch(first,last,root=STRICT,seconds=None):
    need(0<=first<last<=TOTAL,'draw range')
    library=solvers(root)
    clock=perf_counter()
    entries=[]
    selected={}
    trend=np.zeros((2,STEPS,len(TREND)))
    elapsed=[]
    timing=np.zeros(3)
    extremes={}
    with limits(POWER,THRESHOLD):
        arrays,meta,admission=inputs()
        for draw in range(first,last):
            start=perf_counter()
            try:
                row,example,history=single(library,arrays,draw,timing)
            except (ValueError,ArithmeticError,np.linalg.LinAlgError)as exc:
                raise ArithmeticError(f'draw {draw} failed after {len(entries)} completed designs: {exc}')from exc
            delta=row['domain']['points'][-1]['rate']-row['legacy']['points'][-1]['rate']
            scores=(delta,-delta,row['legacy']['worst_drop'],row['legacy']['largest_loss'])
            for j,score in enumerate(scores):
                if score>0 and (j not in extremes or extremes[j][0]<score):
                    extremes[j]=(score,example)
            if draw in SHOW:
                selected[draw]=example
            entries.append(row)
            trend+=history
            elapsed.append(perf_counter()-start)
            if seconds is not None and perf_counter()-clock>=seconds:
                break
    for _,example in extremes.values():
        selected[example['draw']]=example
    return dict(first=first,stop=draw+1,requested=last,entries=entries,
                meta=meta,admission=admission,history=trend.tolist(),
                witnesses=[selected[j]for j in sorted(selected)],
                cost=timing.tolist(),seconds=elapsed)


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--first',type=int,default=0)
    args.add_argument('--last',type=int,default=1)
    args.add_argument('--output',type=Path)
    options=args.parse_args()
    result=batch(options.first,options.last)
    for entry in result['entries']:
        print(entry['draw'],entry['split'],*(p['rate']for k in NAMES for p in entry[k]['points']))
    if options.output:
        with options.output.open('x',encoding='utf8')as stream:
            json.dump(result,stream,allow_nan=False)
