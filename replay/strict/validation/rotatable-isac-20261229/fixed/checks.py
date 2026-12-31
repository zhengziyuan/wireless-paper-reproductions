"""Verify independently constructed fields, signed stopping tests and source axes."""
from pathlib import Path
from math import prod
import json
import sys
import numpy as np
from fixed_ao import adj,norm,HERE
from fixed_sensing import array
from banks import raw,direct,free_space
from relationships import panel_values,SCALE,TRIPLES
from paper_axes import need


NAMES=['python','matlab']
QUANT=['utility','rate','nmse']
FIELDS=['amplitude','start','end','iterations','code','relative_objective','relative_step',
        'bisections','min_change','peak_power','max_stationarity','complementarity',
        'scaled_stationarity','peak_dual','updated']
EXITS=('maximum_iterations_without_criterion_stop','relative_objective_tolerance','relative_step_tolerance')


def read(file):
    return json.loads(Path(file).read_bytes())


def wire(q):
    return np.array(q['w_re'])+1j*np.array(q['w_im'])


def compact(t,origin):
    w=wire(t)
    z=dict(source=origin,rate=t['rate'],nmse=t['nmse'],iota=t['iota'],sinr=t['sinr'],
           w=np.stack([w.real,w.imag],axis=-1).tolist(),ao_stop=t['ao_stop'],full=t['full'],
           iterations=t['iterations'])
    if origin=='earlier':
        z['utility']=t['utility']
        return z
    if origin=='native':
        suite=np.array(t['history']).reshape(-1,17)
        need(len(suite)==t['iterations'] and abs(suite[-1,15]-t['rate'])<1e-8 and
             abs(suite[-1,16]-t['nmse'])<1e-8,'native objective')
        events=suite[:,:15].tolist()
        z.update(field_error=t['field_error'],initial_error=t['init_error'])
    else:
        events=[]
        for b,u in zip(t['blocks'],t['objective'][1:],strict=True):
            need(b['converged']==(b['termination']!=EXITS[0]),'exit flag')
            data=dict(b,updated=u,code=EXITS.index(b['termination']))
            events.append([data.get(k) for k in FIELDS])
    need(len(events)==t['iterations']==len(t['objective'])-1,'outer count')
    for i,event in enumerate(events):
        need(event[1]==t['objective'][i] and event[-1]==t['objective'][i+1],'utility trace')
    z.update(history=events,utility=t['objective'][-1])
    return z


def historical(base):
    old={}
    for p in sorted((base/'earlier').glob('prefix-*.json')):
        for t in read(p):
            i=t['index']+500
            q=t['schemes'][5]
            need(q['returned'] and q['scheme']=='Fix-BS & No-RIS','prior slot')
            r=q['runtime']
            old['python',i]=compact(dict(q['state'],iterations=r['outer'],ao_stop=r['ao_stop'],full=r['full_stop']),'earlier')
    for t in read(base/'endpoints.json')['slots']:
        if t['ordinal']!=6:continue
        i=int(t['case'])+500
        key=t['lane'],i
        if key in old:continue
        r=t['stored_controls']
        old[key]=compact(dict(t['state'],iterations=None,ao_stop=r['converged'],full=r['full_converged']),'earlier')
    need(set(old)=={('python',i)for i in [*range(500,560),645,659]}|{('matlab',514)},'reuse scope')
    return old


def decode(z):
    a=np.asarray(z['w'])
    need(a.ndim==3 and a.shape[2]==2 and np.isfinite(a).all(),'terminal shape')
    return a[:,:,0]+1j*a[:,:,1]


def scenario(j):
    need(0<=j<20,'setting')
    if j<10:
        return (2,2),2,2*(j//5),10.**((2*(j%5)-4)/10)
    if j<15:return (1,j-6),3,0,1.
    return (2,4),j-13,2,1.


def inputs(i):
    j,g=divmod(i,100)
    dims,k,b,p=scenario(j)
    path=raw(k,dims,g)
    h=direct(path,*dims,b)
    s,t=array(*dims,b)
    return h,s,t,p


def check_history(r,p):
    if r['source']=='earlier':
        need(r['full']and r['ao_stop']and 'history'not in r,'old controls')
        return
    if r['source']=='native':
        need(0<=r['field_error']<1e-11 and 0<=r['initial_error']<1.e-7,'native inputs')
    n=r['iterations']
    need(len(r['history'])==n and 1<=n<=500,'iterations')
    allok=True;prev=None
    for j,t in enumerate(r['history']):
        d=dict(zip(FIELDS,t,strict=True))
        need(all(x is None or np.isfinite(x)for x in t),'finite history')
        u,v=d['start'],d['end']
        if j:need(u==prev,'adjacent steps')
        prev=d['updated']
        need(v>=u-1.e-7 and prev>=v-1.e-7 and d['min_change']>=-1.e-7,'monotonicity')
        need(1<=d['iterations']<=10000 and int(d['iterations'])==d['iterations'],'inner count')
        need(0<d['peak_power']<=p+1.e-7 and d['amplitude']>0,'power and amplitude')
        need(d['max_stationarity']>=0 and d['bisections']>=0 and d['relative_step']>=0,'diagnostic')
        for name in ('complementarity','scaled_stationarity','peak_dual'):
            if r['source']=='original':need(d[name] is None,'absent scalar entry')
            else:need(d[name]>=0,'QCQP checks')
        why=1 if d['relative_objective']<1.e-6 else 2 if d['relative_step']<1.e-6 else 0
        need(why==d['code'] and (why or d['iterations']==10000),'inner exit')
        allok=allok and bool(why)
        hit=(prev-u)/max(abs(u),np.finfo(float).tiny)<1.e-5
        if j+1<n:need(not hit,'past first outer stop')
    need(prev==r['utility'] and (n==500 or hit) and r['ao_stop']==hit and r['full']==(hit and allok),'final exit')


def physical(data,record,rho=10.):
    h,s,t,limit=data
    m,k=h.shape
    w=decode(record)
    need(w.shape==(m,m+k),'stream count')
    p=float(np.vdot(w,w).real)
    need(p<=limit+1.e-7,'power')
    # Form the off-diagonal interference directly even for very strong signals.
    y=adj(h)@w
    q=abs(y)**2
    sig=np.diag(q).copy()
    np.fill_diagonal(q,0.)
    j=q.sum(axis=1)+.001
    sinr=sig/j
    rate=float(np.log1p(sinr).sum()/np.log(2.))
    z=w@adj(w)
    f=np.einsum('ij,ij->j',s.conj(),z@s).real
    ov=t@f
    need(ov>1.e-14 and np.min(f)>-1.e-10,'pattern overlap')
    amp=float(f@f/ov)
    nmse=float(1.-ov/(amp*(t@t)))
    util=rate-rho*nmse
    physical=dict(rate=rate,iota=amp,nmse=nmse,utility=util,sinr=sinr)
    errors={k:float(np.max(abs(np.subtract(record[k],v))/np.maximum(1.,abs(v))))for k,v in physical.items()}
    need(max(errors.values())<=1.e-7,'field residual')
    need(rate<=free_space(h,limit+1.e-7)+1.e-7,'rate ceiling')
    check_history(record,limit)
    # A terminal first-order diagnostic is separate from the signed stopping rules.
    a=(j+sig)[:,None]
    yoff=y.copy();np.fill_diagonal(yoff,0.)
    grad=2*h@(y/a-yoff/j[:,None])/np.log(2.)
    grad-=4*rho/(amp**2*(t@t))*s@((f-amp*t)[:,None]*(adj(s)@w))
    g=float(np.vdot(w,grad).real)
    multiplier=max(0.,g/(2*p))
    tangent=float(np.linalg.norm(grad-2*multiplier*w))
    return dict(power=p,errors=errors,tangent=tangent,complementarity=float(multiplier*abs(limit-p)))


def evaluate(i,py,mt,rho=10.):
    a=inputs(i)
    u=physical(a,py,rho)
    v=physical(a,mt,rho)
    return dict(index=i,python=py,matlab=mt,checks=[u,v])


def summarize(j,rows,limits,reference):
    need([r['index']for r in rows]==list(range(100*j,100*j+100)),'complete point')
    shape,k,b,p=scenario(j)
    figs=TRIPLES[j//5]
    chart=limits['fixed'][j]
    need(chart['index']==j%5 and chart['first']==figs[0] and chart['tag']=='Fix+None','panel mapping')
    out=dict(slot=j,panels=list(figs),x=chart['x'],shape=list(shape),users=k,b=b,power=p,
             sensing_lower=chart['bridge_off_min'],rate_upper=chart['rate_upper'])
    for l,lane in enumerate(NAMES):
        cases=[r[lane]for r in rows]
        t=[r['checks'][l]for r in rows]
        blocks=[dict(zip(FIELDS,u,strict=True))for r in cases for u in r.get('history',())]
        known=[r for r in cases if r['source']!='earlier']
        need(len(blocks)==sum(r['iterations']for r in known),'block count')
        full=[r['full']for r in cases]
        note=dict(reused=100-len(known),full=sum(full),outer_passes=sum(r['ao_stop']for r in cases),
           missing_full=[i for i,r in enumerate(cases) if not r['full']],
           new_blocks=len(blocks),new_inner=sum(t['iterations']for t in blocks),
           cap_exits=sum(t['code']==0 for t in blocks),
           longest=max(t['iterations']for t in blocks),largest_ao=max(r['iterations']for r in known),
           max_scaled_field_error=max(max(q['errors'].values())for q in t),
           min_increment=min(t['min_change']for t in blocks),
           power_excess=max(0.,max(t['peak_power']for t in blocks)-p),
           largest_residual=max(t['max_stationarity']for t in blocks),
           largest_scaled=max(t['scaled_stationarity']for t in blocks if t['scaled_stationarity']is not None),
           largest_complementarity=max(t['complementarity']for t in blocks if t['complementarity']is not None),
           max_terminal_tangent=max(q['tangent']for q in t),
           max_terminal_complementarity=max(q['complementarity']for q in t))
        need(min(v['nmse']for v in cases)>=chart['bridge_off_min']-1e-7,'sensing bound')
        for fig,key in zip(figs,QUANT):
            values=np.array([r[key]for r in cases])
            ref=reference['figures'][str(fig)]
            reading=ref['series']['Fix+None']['y'][j%5]
            need(chart[key]==reading and ref['domain'][j%5]==chart['x'],'ordinate order')
            mean=float(values.mean())
            note[key]=dict(mean=mean,se=float(values.std(ddof=1)/10),reading=reading,
                         difference=mean-reading,allowance=SCALE*panel_values(ref))
        need(note['rate']['mean']<=chart['rate_upper']+1.e-7,'averaged rate bound')
        out[lane]=note
    out['comparison']={}
    for key in QUANT:
        a=np.array([r['python'][key]-r['matlab'][key]for r in rows])
        out['comparison'][key]=dict(peak=float(abs(a).max()),index=int(abs(a).argmax()),
                                    above=int((abs(a)>1.e-6).sum()),mean=float(a.mean()))
    out['comparison']['different_stops']=sum(q['python']['full']!=q['matlab']['full']for q in rows)
    return out
