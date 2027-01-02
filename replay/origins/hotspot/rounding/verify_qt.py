"""Check per-draw scores, physical beams and subproblem witnesses offline."""
import argparse
import csv
import io
import json
from pathlib import Path
import numpy as np
from paired_qt import (NAMES,POINTS,SHOW,DRAWS,STEPS,POWER,THRESHOLD,NOISE,TOTAL,
     HERE,STRICT,U,K,inputs,initial,limits,solvers,need,stats,tangent)
from channel import combine
from instant_solver import evaluate,downlink
from rounding_tables import (COUNT,BOUNDS,NUMBERS,EPS,REFERENCE,TREND,read,
     aligned,summarize,paired_rows,example_ids)


def compare(a,b,tol=1.e-8):
    if isinstance(a,dict):
        need(set(a)==set(b),'summary keys')
        for k,v in a.items():
            compare(v,b[k],tol)
    elif isinstance(a,list):
        need(len(a)==len(b),'row length')
        for i,v in enumerate(a):
            compare(v,b[i],tol)
    elif isinstance(a,(int,float)):
        need(abs(float(a)-float(b))<=tol,'numeric agreement')
    else:
        need(a==b,'text or null field')


def table(path):
    rows=list(csv.DictReader(path.read_text(encoding='utf8').splitlines()))
    for row in rows:
        for key,x in row.items():
            if key!='method':
                v=float(x)
                need(np.isfinite(v),'finite CSV')
                row[key]=int(v)if v.is_integer()else v
    return rows


def users(row,i):
    return np.array([row[f'u{j}_{i}']for j in range(1,U+1)])


def audit_rows(tables,trace):
    need(len(trace)==2*STEPS,'mean path')
    for b,name in enumerate(NAMES):
        rows=tables[name]
        need([r['draw']for r in rows]==list(range(TOTAL)),'draw identities')
        for j,r in enumerate(rows):
            need(0<=r['split']<=STEPS and r['split']==int(r['split'])
                 and r['minimum']>=.001-1.e-9 and r['initial']>0.,'initial')
            need(all(int(r[k])==r[k] and r[k]>=0 for k in COUNT) and
                 r['valid']+r['outside']<=DRAWS*STEPS and
                 max(r[k]for k in COUNT if k not in ('valid','outside'))<=STEPS,
                 'counter ranges')
            need(1<=r['max_rank']<=26 and r['min_margin']>=-1.e-8 and
                 all(0<=r[k]<=1.e-7 for k in
                     ('power_error','active_gap','passive_gap','root_error')),'certificates')
            if name=='domain':
                need(r['dropped']==0 and r['worst_drop']<=EPS,'retained incumbent')
            else:
                need(r['empty']<=r['stayed'],'zero-score ties keep incumbent')
            previous=r['initial']
            for i in POINTS:
                x=r[f'rate{i}'];pre=r[f'active{i}'];alt=r[f'alternative{i}']
                rate=users(r,i)
                need(rate.min()>=0 and abs(rate.sum()-x)<1.e-8,'sum rate')
                need(min(x,pre,alt)>=0. and r[f'valid{i}']+r[f'outside{i}']<=DRAWS
                     and 0<=r[f'chosen{i}']<=DRAWS,'checkpoint')
                if name=='domain':
                    need(x>=pre-EPS and pre>=previous-1.e-6*i,'nondecreasing domain path')
                else:
                    need(alt>=pre-EPS,'domain counterfactual')
                previous=x
            if name=='domain':
                old=tables['legacy'][j]
                for k in ('draw','split','minimum','initial'):
                    need(old[k]==r[k],'paired starting point')
                if not r['split']:
                    need(old==r,'shared complete path')
                for i in POINTS:
                    if not r['split'] or r['split']>=i:
                        need(old[f'active{i}']==r[f'active{i}'] and
                             old[f'rate{i}']==r[f'alternative{i}'] and
                             r[f'rate{i}']==old[f'alternative{i}'],'common input')
                    if not r['split'] or r['split']>i:
                        need(old[f'chosen{i}']==r[f'chosen{i}'],'common phase index')
        part=trace[b*STEPS:(b+1)*STEPS]
        for i,y in enumerate(part,1):
            need(y['method']==name and y['step']==i,'cycle IDs')
            need(all(0<=y[k]<=TOTAL for k in NUMBERS) and y['surrogate_loss']>=-EPS,'cycle statistics')
            need(y['active']>=0 and (y['rate']if name=='domain'else y['alternative'])>=y['active']-EPS,
                 'mean physical check')
            if i in POINTS:
                for k in ('rate','active','alternative'):
                    compare(y[k],np.mean([r[k+str(i)]for r in rows]))
        for k in NUMBERS:
            need(sum(y[k]for y in part)==sum(r[k]for r in rows),'total events')


def unpack(x):
    A=np.asarray(x)
    need(A.shape[-1]==2 and np.isfinite(A).all(),'real and imaginary pair')
    return A[...,0]+1j*A[...,1]


def receive(d,g,r,phase,w,protected):
    # Construct each equivalent user row explicitly in hotspot-first order.
    hu=d.copy()
    for j,rr in enumerate(r):
        hu[j]+=(rr*phase)@g
    y=np.vstack([hu,protected])@w
    s=y.diagonal().copy()
    np.fill_diagonal(y,0.)
    inter=NOISE+(abs(y)**2).sum(axis=1)
    sinr=abs(s)**2/inter
    need(abs(np.vdot(w,w).real-POWER)<=1.e-7 and sinr[U:].min()>=THRESHOLD-1.e-8,
         'witness power and protection')
    return hu,s[:U],inter[:U],np.log2(1.+sinr[:U])


def verify_witness(witness,tables,arrays,library):
    active,lifted,_=library
    j=witness['draw']
    h,g,r,t=(v[j]for v in arrays[:4])
    d=h[K:];protected=h[:K]
    C=r[:,:,None]*g[None]
    w0=unpack(witness['initial'])
    init,minimum=initial(h,g,r,t)
    need(np.max(abs(init-w0))<1.e-7 and abs(minimum-witness['minimum'])<EPS
         and np.max(abs(t-witness['phase']))<EPS,'known initial state')
    level=receive(d,g,r,np.exp(1j*t),w0,protected)[-1].sum()
    compare(float(level),witness['level'])
    worst=np.zeros(5)
    for index,name in enumerate(NAMES):
        row=tables[name][j]
        compare(float(level),row['initial'])
        compare(minimum,row['minimum'])
        steps=sorted({1,*POINTS,row['split']}-{0})
        need([z['step']for z in witness['steps'][name]]==steps,'stored steps')
        for z in witness['steps'][name]:
            i=z['step']
            rc=z['rounding']
            prior=np.exp(1j*np.array(z['prior']))
            w=unpack(z['beam'])
            hu,s,den,rate=receive(d,g,r,prior,w,protected)
            aux=s/den
            need(abs(rate.sum()-z['active'])<EPS and abs(rate.sum()-rc['incumbent'])<EPS,'prior rates')
            need(0<=rc['chosen']<=DRAWS and 0<=rc['log_only']<=DRAWS and
                 0<=rc['valid']<=DRAWS-rc['outside'] and
                 rc['surrogate']+rc['loose']>=rc['incumbent']-EPS,'projection fields')
            if rc['rejected_first']:
                need(rate.min()<EPS and (rc['chosen']>0)==(rc['valid']>0),
                     'rejection at a weak stream and first-index tie')
            if rc['valid']==0:
                need(rc['chosen']==0,'empty strict challenger set')
            if i==1:
                need(np.max(abs(prior-np.exp(1j*t)))<1.e-10,'initial phase')
                aux0=stats(hu,hu@w0)[0]
                need(np.max(abs(aux0-unpack(z['auxiliary'])))<1.e-8,'initial auxiliary')
            ar=active.certificate(hu,protected,w,unpack(z['auxiliary']),
                                  np.full(K,THRESHOLD),np.array(z['multipliers']),power=POWER)
            need(abs(ar['objective']-z['active_minorant'])<EPS and
                 z['active_minorant']>=z['before']-1.e-6 and z['active_gap']<=EPS,
                 'active minorant and gap')
            c,B=lifted.affine(d,C,w,aux,NOISE)
            V,qr,_=tangent(lifted,c,B,unpack(z['factor']))
            need(qr['gap']<=EPS+1.e-9 and z['passive_gap']<=EPS and
                 abs(qr['objective']-z['passive_minorant'])<EPS,'full-cone bound')
            _,grad=lifted.value(c,B,V)
            slack=np.diag(z['diagonal'])-grad
            need(np.linalg.eigvalsh(slack)[0]>=-EPS and
                 abs(np.trace(slack@V).real-z['passive_gap'])<EPS,'dual slack')
            for order,key in enumerate(NAMES):
                phase=np.exp(1j*np.array(z[key]))
                _,s1,d1,r1=receive(d,g,r,phase,w,protected)
                terms=1.+2*(aux.conj()*s1).real-abs(aux)**2*d1
                need(terms.min()>0,'selected log domain')
                chosen=(rc['chosen'],rc['log_only'])[order]
                if chosen==0:
                    need(np.max(abs(phase-prior))<EPS,'incumbent phase')
                elif order==0:
                    # Rebuilding phases can move a numerical tie at exactly one.
                    need(terms.min()>=1.-EPS,'strict gate with rounding tolerance')
                minor=float(np.log2(terms).sum())
                error=[abs(r1.sum()-z['rates'][order]),np.max(abs(r1-z['users'][order])),
                       abs(minor-rc['surrogate']-order*rc['loose']),ar['gap'],qr['gap']]
                worst=np.maximum(worst,error)
                need(minor<=r1.sum()+EPS and minor<=qr['upper']+EPS,'selected minorant')
            if i in POINTS:
                for col,v in [('active',z['active']),('rate',z['rates'][index]),
                              ('alternative',z['rates'][1-index]),('valid',rc['valid']),
                              ('outside',rc['outside']),('chosen',(rc['chosen'],rc['log_only'])[index])]:
                    compare(row[col+str(i)],v)
                compare(users(row,i).tolist(),z['users'][index])
    need(worst.max()<=EPS+1.e-9,'state errors')
    return 2*len(steps),worst

def selector_test():
    """A scalar affine test with an exact log boundary and an invalid arc."""
    from qt_recovered import sample
    # x = 1 - Re(phi), 0 <= x <= 2. Terms are 1 - .75 x and 2 + 3 x.
    # Their product peaks at 2.25, x=1/3. The first never exceeds 1.
    V=np.eye(2,dtype=complex)
    old=np.ones(1,complex)
    c=np.array([.25,5.])
    B=np.array([[[0.,.375],[.375,0.]],[[0.,-1.5],[-1.5,0.]]])
    a,b,report=sample(V,c,B,old,np.log2(2.25),np.random.default_rng(17471))
    need(a[0]==old[0] and report['rejected_first'] and report['valid']==0
         and 0<report['outside']<DRAWS and report['chosen']==0 and report['log_only']>0
         and abs(report['surrogate']-1.)<1.e-10 and report['loose']>.16
         and abs(b[0].real-2./3.)<.02,'domain and incumbent regression')
    return report['loose']


def all_initial(arrays,rows):
    """Cross-check draw order with the batched physical AO initialization."""
    h,g,r,t,price=arrays
    point=evaluate(h,g,r,t,np.full((TOTAL,U),1./U),price)
    _,rates,margin,power=downlink(combine(h,g,r,t),point,K)
    sinr=np.expm1(rates.min(axis=1)*np.log(2.))
    errors=[np.max(abs(rates.sum(axis=1)-[v['initial']for v in rows])),
            np.max(abs(sinr-[v['minimum']for v in rows])),
            np.max(abs(power-POWER)),np.max(abs(margin))]
    need(max(errors)<1.e-7,'all paired initial rates, SINRs and operating conditions')
    return [float(v)for v in errors]


def review(folder=HERE,root=STRICT):
    delta=selector_test()
    ref=aligned(REFERENCE)
    tables={k:table(folder/(k+'.csv'))for k in NAMES}
    audit_rows(tables,table(folder/'trajectory.csv'))
    compare(paired_rows(tables,ref),table(folder/'paired.csv'))
    z=read(folder/'statistics.json')
    compare(summarize(tables,ref),z)
    need(set(z['witness_ids'])==set(SHOW)|set(example_ids(tables,ref).values()),
         'witness selection')
    files=sorted(folder.glob('witness-*.json'))
    need([p.name for p in files]==[f'witness-{j:04d}.json'for j in z['witness_ids']],
         'witness files')
    count=0;worst=np.zeros(5)
    library=solvers(root)
    with limits(POWER,THRESHOLD):
        arrays,info,admit=inputs()
        compare(info,z['description'])
        compare(admit,z['admission'])
        starts=all_initial(arrays,tables['legacy'])
        for j,path in zip(z['witness_ids'],files,strict=True):
            witness=read(path)
            need(witness['draw']==j,'witness id')
            n,err=verify_witness(witness,tables,arrays,library)
            worst=np.maximum(worst,err)
            count+=n
    return dict(draws=TOTAL,witnesses=len(files),states=count,
                worst=worst.tolist(),initial_error=starts,scalar_selector_gain=delta)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,default=HERE)
    print(review(parser.parse_args().folder))
