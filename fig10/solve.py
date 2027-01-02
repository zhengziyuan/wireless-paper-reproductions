"""Table I LoS experiment. Only physical inputs are read. No plot or old rate is needed."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import argparse, json, sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
REPLAY=Path(os.environ.get('RELEASE_STAGE', ROOT.parent/'replay'))
HOT=REPLAY/'origins/hotspot'
sys.path[:0]=[str(HOT),str(REPLAY/'strict/validation/hotspot-fig10-grid-20261229')]
from shared_model import fields,protect,projector,need
from shared_study import one,METHODS,pack,score_sample
from protected_frontier import bracket,audit
from fig10_independent import declared_moments,direct_power,metrics,complex_state
from channel import wave,scatter
from transfer import coords

P=100.
TAU=10.**(-3/10)
GROUND=10.**(20/10)
DRAWS=1000

def channel_law(model,u,db,ring=False):
    need(not ring or (model=='B' and u==6),'six-user array control only')
    need(model in ('A','B') and 1<=u<=6 and db in (0,10,20),'case')
    k=16-u
    if model=='A':
        # Same beam centres and propagation as the separate-footprint control.
        z=declared_moments(u,db)
        # Original helper splits ground power equally between mean and scatter.
        z['ground_mean']*=np.sqrt(2*GROUND/(1+GROUND))
        z['ground_variance']*=2/(1+GROUND)
    else:
        # Keep the actual statistical-script coordinates, including HU positions.
        # Do not use fixed user-indexed gains from the archive.
        s=json.loads((HOT/'scenes.json').read_bytes())[u-1]
        need(s['U']==u,'layout')
        loc={name:s[name] for name in ('pos_array','pos_user','pos_RIS')}
        if ring:
            a=2*np.pi*np.arange(6)/6.
            pos=np.asarray(loc['pos_user']).copy()
            pos[-6:]=np.c_[8000+10*np.cos(a),10*np.sin(a),np.full(6,-5.)]
            d=np.linalg.norm(pos[-6:,None,:]-pos[None,-6:,:],axis=2)[np.triu_indices(6,1)]
            need(min(d)>=10.-1.e-9 and max(d)<=20.+1.e-9,'pair spacing')
            loc['pos_user']=pos
        loc.update(bore_sight=[0.,0.,-1.],
                   pos_unit=np.asarray(loc['pos_RIS']).reshape(3)+coords(5,5,200,140))
        cfg=dict(user=u,locations=loc,params=dict(lambda_c=.025,D=.5,G_R=1e5,k_b=1.380649e-23,
                                                T_cs=235.3,B_u=2.e8))
        h,r,g=wave(cfg)
        beta=10.**(db/10)
        mu=h*g*np.sqrt(beta/(1+beta))
        v=g**2/(1+beta)
        gain=2.8/(.025*400)
        z=dict(nhu_mean=mu[:k],direct_mean=mu[k:16],matrix_mean=mu[16:],
               nhu_variance=v[:k],direct_variance=v[k:16],matrix_variance=v[16:],
               ground_mean=r*gain*np.sqrt(GROUND/(1+GROUND)),
               ground_variance=np.full(r.shape,gain**2/(1+GROUND)))
    for tag,ratio in [('nhu',10**(db/10)),('direct',10**(db/10)),
                      ('matrix',10**(db/10)),('ground',GROUND)]:
        need(np.allclose(abs(z[tag+'_mean'])**2/z[tag+'_variance'],ratio,rtol=2.e-12,atol=0),
             'Rician power ratio '+tag)
    return z

def draws(z,u):
    d=scatter(16,16,0,DRAWS,1)
    def link(name,e):
        return z[name+'_mean']+np.sqrt(z[name+'_variance'])*e
    H=np.concatenate((link('nhu',d[:,:16-u]),link('direct',d[:,16-u:])),axis=1)
    G=link('matrix',scatter(25,16,0,DRAWS,2))
    r=link('ground',scatter(6,25,0,DRAWS,3)[:,:u])
    return H,G,r,None

def verify_solution(z,u,key,b):
    p,w=complex_state(b['phase']),complex_state(b['W'])
    need(w.shape==(16,16) and p.shape==(25,) and abs(np.vdot(w,w).real-P)<1.e-7 and
         max(abs(abs(p)-1.))<1.e-9,'power or phase')
    k=16-u
    x=direct_power(z,p,np.roll(w,-k,axis=1),key=='NoRIS')
    ratios,rate=metrics(x,u)
    gap=max(abs(rate-b['score']),max(abs(np.roll(ratios,k)-b['sinr'])))
    need(min(ratios[u:])>=TAU-1.e-8 and gap<1.e-7,'independent power check')
    return float(gap)

def solve(model,case,starts=50,ring=False):
    u=(case-1)%6+1
    db=((case-1)//6)*10
    k=16-u
    z=channel_law(model,u,db,ring)
    C=fields(z,np.ones(25))[:k]
    bound=bracket(C,P,tight=True)
    audit(C,bound)
    gate=dict(target=TAU,**protect(C,TAU,P))
    need(gate['feasible']==bool(bound['lower']>TAU) and
         not bound['lower']<=TAU<=bound['upper'],'undecided admission')
    q=dict(model=model,case=case,U=u,db=db,ground_db=20,watts=P,bound=bound,gate=gate,designs={})
    if ring:q['geometry']='regular_hexagon'
    if not gate['feasible']:return q
    if model=='B':
        T=projector(z)
        need(np.max(abs(T-projector(z,160)))<1.e-9,'quadrature')
    else:
        # Peaked footprints need a long integration tail at low satellite K.
        from fig10_independent import quadrature,square
        projections=[]
        for mu,v in zip(z['nhu_mean'],z['nhu_variance'],strict=True):
            a,_=quadrature(mu.conj(),v,20)
            b,tail=quadrature(mu.conj(),v,40)
            need(tail<2.e-15 and abs(np.trace(b)-1)<1.e-11 and
                 np.max(abs(a-b))<2.e-12 and np.linalg.eigvalsh(b)[0]>=-5.e-12,'projector')
            projections.append(b)
        T=square(projections)
    q.update(starts=starts,draws=DRAWS)
    for key in METHODS:
        y=z if key!='NoRIS' else dict(z,ground_mean=np.zeros_like(z['ground_mean']),
                                         ground_variance=np.zeros_like(z['ground_variance']))
        t=[];best=None
        for i in range(starts):
            row,p,w,s=one(y,T,gate,key,i)
            t.append(row)
            if best is None or row['score']>best['score']:
                best=dict(index=i,score=row['score'],phase=pack(p),W=pack(w),sinr=s.tolist())
        best['trials']=t
        best['power_check']=verify_solution(z,u,key,best)
        q['designs'][key]=best
    # Draw only after all choices are frozen. Same scattering matrices across methods.
    sample=draws(z,u)
    for key,b in q['designs'].items():
        b['mc']=score_sample(sample,key,complex_state(b['phase']),complex_state(b['W']),k,TAU)
    return q

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('model',choices=['A','B'])
    ap.add_argument('cases',type=int,choices=range(1,19),nargs='+')
    ap.add_argument('--starts',type=int,default=50)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--ring',action='store_true',help='Use a regular hexagon for the B six-user control.')
    a=ap.parse_args()
    need(1<=a.starts<=50,'starts')
    a.out.mkdir(exist_ok=True,parents=True)
    for i in a.cases:
        q=solve(a.model,i,a.starts,a.ring)
        with (a.out/f'{a.model}{i:02}.json').open('x',encoding='utf8') as f:
            json.dump(q,f,allow_nan=False,separators=(',',':'))
        print(a.model,i,q['gate']['feasible'],[round(b['mc']['mean'],5) for b in q['designs'].values()])
