"""Audit the common normals, view variation across each panel and ground clearance."""
import argparse
import json
from pathlib import Path

from pointing import HERE,np,unit,layout,offsets,need,directions,robust,SITES
from geometry import EARTH,Setup
from clean_model import Wide


def minimum(start,end):
    d=end-start
    t=np.clip(-np.sum(start*d,axis=-1)/np.sum(d*d,axis=-1),0.,1.)
    return float(np.min(np.linalg.norm(start+t[...,None]*d,axis=-1)))


def details():
    configs=[Setup(signed=True)]
    for lat in (1.25,2.5):
        configs.extend([Setup(single=lat,signed=True),Wide(single=lat,signed=True)])
    layouts=[layout(z,'sphere')for z in configs]
    g=layouts[0]
    tx=np.vstack([(v.leo[:,None,:]+v.tx).reshape(-1,3)for v in layouts])
    sources=np.vstack((g.geo,SITES))
    samples=[]
    for i,p in enumerate(g.ris):
        u,S,n,w,gain,bound=directions(g,i)
        geo=unit(g.geo-p)
        row=dict(user=i+1,normal=n.tolist(),dual=w.tolist(),upper=bound,
                 optimal=gain.tolist(),original=(S@u).tolist(),tilt_deg=float(np.rad2deg(np.arccos(n@u))),
                 geo_original=float(geo@u),geo_tilted=float((geo@n)*(n@u)))
        for tag,axis in [('front',u),('tilted',n)]:
            loc=p+offsets(axis,[0,0,1],(5,5),1.)
            dst=g.user[i]
            all_tx=np.vstack((tx,g.geo))
            low=min(minimum(g.gt,tx),minimum(dst,all_tx),minimum(loc,dst),
                    minimum(loc[:,None,:],all_tx[None,:,:]))
            center=np.array([(axis@unit(a-p))*(axis@u) for a in sources])
            shifted=np.array([[(axis@unit(a-r))*(axis@unit(dst-r))for a in sources]for r in loc])
            need(min(center)>0. and shifted.min()>0.,'every subpanel sees the front lobe')
            row[tag]=dict(clearance_m=max(0.,EARTH-low),
                          largest_power_factor_shift=float(abs(shifted-center).max()),
                          largest_relative_shift=float(abs(shifted/center-1.).max()))
        samples.append(row)
    return samples


def tests():
    u=np.array([0.,0.,1.])
    for m in (1,2,3,7):
        c=.6
        theta=2*np.pi*np.arange(m)/m
        S=np.column_stack((.8*np.cos(theta),.8*np.sin(theta),np.full(m,c)))
        n,w,gain,bound=robust(u,np.vstack((S,S[0])))
        expected=(1.+c)*.5 if m==1 else c
        need(abs(expected-bound)<1.e-12,'single, repeated and circular directions')
    rng=np.random.default_rng(7051)
    gap=0.
    for count in range(1,9):
        for _ in range(8):
            V=rng.normal(size=(count,3))
            V[:,2]=abs(V[:,2])+.01
            S=V/np.linalg.norm(V,axis=1)[:,None]
            n,w,gain,bound=robust(u,S)
            trial=rng.normal(size=(4096,3))
            trial/=np.linalg.norm(trial,axis=1)[:,None]
            actual=np.maximum(0.,trial@u)*np.maximum(0.,(trial@S.T).min(axis=1))
            need(actual.max()<=bound+1.e-12,'random feasible axis below dual value')
            gap=max(gap,abs(bound-float(min(gain))))
    return gap


def verify(path=HERE/'geometry.json'):
    old=json.loads(path.read_bytes())
    for a,b in zip(details(),old,strict=True):
        for k,v in a.items():
            if isinstance(v,dict):
                need(all(abs(z-b[k][s])<1.e-7 for s,z in v.items()),'subpanel offsets')
            else:
                need(np.allclose(v,b[k],atol=1.e-9,rtol=0.),'common orientation')
    return tests()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    if args.output:
        with args.output.open('x',encoding='utf8') as f:
            json.dump(details(),f,separators=(',',':'),allow_nan=False)
        print(verify(args.output))
    else:
        print(verify())
