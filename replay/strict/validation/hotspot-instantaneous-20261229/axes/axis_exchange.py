"""Share independent normal variates across Rician factors at the same user count."""
import numpy as np
from sources_axis import series,axis,need
from rebuild import scene,norm


def variates(state,u):
    rng=np.random.default_rng()
    rng.bit_generator.state=state
    def complex_normal(*shape):
        return (rng.standard_normal(shape)+1j*rng.standard_normal(shape))/np.sqrt(2)
    d=complex_normal(u,16)
    g=complex_normal(16-u,16)
    l=complex_normal(25,16)
    r=np.stack([complex_normal(25)for _ in range(u)])
    x=np.exp(2j*np.pi*rng.uniform(size=25))
    return d,g,l,r,x


def packet(cfg,u,states,limits,start,end):
    need(0<=start<end<=1000 and end-start<=450,'slice')
    starts=states['starts'][start:end]
    a=[variates(state,u)for i,state in starts]
    d,g,l,r,x=[np.stack(z)for z in zip(*a,strict=True)]
    labels=[db for db in series(u)if db in limits]
    need(len(labels)==len(limits)>0,'levels')
    t=dict(users=u,start=start,stop=end,zd=d,zg=g,zl=l,zr=r,phi=x,db=labels)
    for j,db in enumerate(labels):
        settings=axis(cfg,u,db)
        f,_=scene(settings,starts[0][1])
        m=f['mean_inputs']
        fields={}
        for tag,key,z in [('d','direct',d),('g','nhu',g),('l','matrix',l),('r','ground',r)]:
            t[tag+'m'+str(j)]=mu=m[key+'_mean']
            t[tag+'s'+str(j)]=sigma=np.sqrt(m[key+'_variance'])
            fields[tag]=mu+sigma*z
        for h,(i,state)in enumerate(starts):
            need(i==h+start,'index')
            a,_=scene(settings,state)
            need(norm(a['direct']-fields['d'][h])<1e-13,'direct')
            need(norm(a['nhu']-fields['g'][h])<1e-13,'protected')
            need(norm(a['phi0']-x[h])<1e-13,'phase')
            need(norm(a['cascade']-fields['r'][h,:,:,None]*fields['l'][h])<1e-13,'cascade')
        b=limits[db]
        t['watts'+str(j)]=np.array(b['protected'][start:end])
        t['valid'+str(j)]=np.array([z is not None for z in b['limits'][start:end]],np.uint8)
        t['bounds'+str(j)]=np.array([z if z is not None else [np.nan]*3 for z in b['limits'][start:end]])
    return t
