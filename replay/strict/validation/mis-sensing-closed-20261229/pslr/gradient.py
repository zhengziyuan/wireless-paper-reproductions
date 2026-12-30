"""Independent reconstruction of the full-grid augmented derivative."""
import numpy as np
from sidelobes import Lattice,state,direction,measures,need,MUS,SEED

def check_one(settings,point,i,L):
    from run import PortableRandom,initialize,make_model
    from engine import inner
    model=make_model(point,settings,pslr=True)
    need(model.U==25 and model.K==3609 and model.N==256 and model.M==400,'field dimensions')
    need(all(np.array_equal(u,v)for u,v in zip(model.config['pslr_opponents'],L.masks,strict=True)),'mask')
    start=PortableRandom(SEED)
    for k in range(i+1):z=initialize(model,settings,start)
    other,key=state(i)
    need(start.state==key and all(np.array_equal(z[k],other[k])for k in z),'portable initialization')
    G,peak,grad=L.metrics(z,True)
    test=measures(z,G,peak)
    v=direction(z)
    d=dict(phi=1j*z['phi']*v['p'],theta=1j*z['theta']*v['t'],eta=v['eta'],X=v['X'])
    need(np.max(abs(d['X'].sum(axis=1)))<1.e-12,'row tangent')
    # Select a step that keeps the simplex path interior.
    step=min(3.e-6,.25*float(z['X'].min())/np.max(abs(d['X'])))
    def shift(s):
        return dict(phi=z['phi']*np.exp(1j*s*v['p']),theta=z['theta']*np.exp(1j*s*v['t']),
                    X=z['X']+s*v['X'],eta=np.array(s*v['eta']))
    high=shift(step);low=shift(-step)
    numerical=(L.metrics(high)[0]-L.metrics(low)[0])/(2*step)
    need(min(high['X'].min(),low['X'].min())>0,'interior probe')
    rows=[]
    for j,mu in enumerate(MUS):
        model.config['pslr_mu']=mu
        dmetric=np.max(abs(numerical[j]-grad[j]))
        vals=[]
        for level in (0.,1.):
            lam=level*np.ones(9)
            value,g,info=model.augmented(z,lam,1.,'pslr')
            q=-(z['X']*G[j]).sum(axis=1)
            chi=np.maximum(0.,lam+q)
            qdot=d['eta']-(z['X']*grad[j]+d['X']*G[j]).sum(1)
            ref=-d['eta']+float(chi@qdot)
            obs=sum(inner(g[k],d[k])for k in d)
            rel=abs(obs-ref)/max(1.,abs(ref))
            err=float(np.max(abs(info['gamma']-G[j])))
            objective=abs(value-.5*(chi@chi))/max(1.,abs(value))
            need(max(rel,err,objective)<1.e-8,'original full objective')
            vals.append([float(value),float(ref),float(obs),float(rel),err,float(objective)])
        rows.append([mu,float(dmetric),*vals])
    need(np.max(abs(grad-numerical))<1.e-4,'directional check')
    return dict(index=i,key=key,step=float(step),measures=test.tolist(),rows=rows)



if __name__=='__main__':
    import sys,json
    from pathlib import Path
    src=Path(__file__).resolve().parents[5]/'strict'/'mis-sensing'
    sys.path.insert(0,str(src))
    cfg=json.loads((src/'settings_corrected.json').read_bytes())
    pt=json.loads((src/'figures.json').read_bytes())[2]['points'][0]
    L=Lattice()
    for i in (0,1,850,3071,5999):
        r=check_one(cfg,pt,i,L)
        print(i,max(v[1] for v in r['rows']))

