"""Fixed-design sensitivity of the sensing metric to angular sampling.

These evaluations introduce a separate solid-angle objective. No design is
trained or selected on the extra grid. We reuse the first channel explicitly
released for each nominal-power directional setting and two weight extremes.
"""
from pathlib import Path
from functools import lru_cache
import math
import json
import numpy as np
from scipy.special import roots_legendre

from channels import need,aim,unit,rectangular,rotation,WAVE
from plan import layout

HERE=Path(__file__).resolve().parent
TWO_PI=2*math.pi
SPOTS=((18,36,18,36),(126,144,0,18))
POINTS=(42,43,44,45,46,47,174,384)
ORDERS=((1536,384,96,48),(2048,512,144,72))


def angular_field(number,record):
    """Collapse the fixed reflector and beamformer into two aperture weights."""
    p=layout()[0][number]
    need(p.b==2 and record['config']==p.vector()and record['record'][0]==1,'directional sample')
    x=p.active([1])
    raw=np.array(record['beam'])
    w=(raw[0]+1j*raw[1]).reshape(p.m,p.m+p.k)
    t=np.array(record['phase'])
    phase=t[0]+1j*t[1]
    angles=np.array(record['angle']).reshape(1,6)
    cache=x.channels(angles)
    q=x.metrics(w[None],x.field(cache,phase[None]))
    apertures=[]
    def append(shape,pose,offset,weights):
        R=rotation(pose)[0]
        coords=rectangular(*shape)@R.T+np.asarray(offset)
        apertures.append((R[:,2],(-TWO_PI/WAVE)*coords.T,weights))
    append(p.shape,angles[:,:3],[0,0,0],w)
    if x.enabled:
        base=phase.conj()[:,None]*(cache[1][0].conj().T@w)
        append((6,6),angles[:,3:],[10.,0,0],base)

    def field(u):
        acc=0.
        for normal,pos,weight in apertures:
            phase=u@pos
            received=(np.cos(phase)+1j*np.sin(phase))@weight
            acc=acc+np.maximum(0.,u@normal)[:,None]*received
        return 6.*np.sum(abs(acc)**2,1)

    check=np.max(abs(q['pattern'][0]-field(aim()[0]))/np.maximum(1.,q['pattern'][0]))
    need(check<1.e-9,'virtual aperture')
    return field,float(q['nmse'][0]),float(check)


@lru_cache(maxsize=None)
def gauss(n,left,right):
    u,w=roots_legendre(n)
    return .5*(u*(right-left)+right+left),.5*w*(right-left)


def integrate(field,x,wx,t,wt,square):
    """Weights are uniform in azimuth and sin(elevation), not in elevation."""
    total=0.
    stride=max(1,16000//len(x))
    for first in range(0,len(t),stride):
        z=t[first:first+stride]
        a,b=np.meshgrid(x,z)
        c=np.sqrt(np.maximum(0.,1.-b*b))
        q=np.column_stack(((np.cos(a)*c).ravel(),(np.sin(a)*c).ravel(),b.ravel()))
        y=field(q).reshape(len(z),len(x))
        if square:
            y=y*y
        total+=wt[first:first+stride]@(y@wx)
    return float(total)


def mismatch(field,orders):
    naz,nel,naz2,nel2=orders
    bound=math.sqrt(.5)
    # Full periodic azimuth. Do not double-count either end direction.
    az=-math.pi+(np.arange(naz)+.5)*TWO_PI/naz
    wt=np.full(naz,TWO_PI/naz)
    b=integrate(field,az,wt,*gauss(nel,-bound,bound),True)
    a=0.
    support=0.
    for x0,x1,y0,y1 in SPOTS:
        left,right=np.radians([x0,x1])
        lo,hi=np.sin(np.radians([y0,y1]))
        a+=integrate(field,*gauss(naz2,left,right),*gauss(nel2,lo,hi),False)
        support+=(right-left)*(hi-lo)
    inv=a/b
    value=1.-a*inv/support
    need(0.<=value<1. and inv>0. and support>0.,'solid-angle integrals')
    return dict(nmse=value,inv=inv,pattern_squared=b,overlap=a,target_area=support)


def examples():
    wanted=set(POINTS)
    for j in (0,120,360):
        for row in json.loads((HERE/'samples'/f'cases-{j:03d}.json').read_bytes()):
            if row['id']in wanted:
                wanted.remove(row['id'])
                yield row['id'],row
    need(not wanted,'diagnostic examples')


def study():
    rows=[]
    for i,rec in examples():
        signal,grid,error=angular_field(i,rec)
        a,b=(mismatch(signal,q) for q in ORDERS)
        rows.append(dict(id=i,grid=grid,first=a,second=b,change=b['nmse']-grid,
                     grid_check=error,order_shift=b['nmse']-a['nmse']))
    return dict(seed=1,orders=ORDERS,rectangles=SPOTS,rows=rows)


def verify():
    v=json.loads((HERE/'angular_grid.json').read_bytes())
    rows={a['id']:a for a in v['rows']}
    need(sorted(rows)==list(POINTS),'angle checks')
    for i,rec in examples():
        _,grid,error=angular_field(i,rec)
        z=rows[i]
        need(abs(z['grid']-grid)<1.e-9 and error<1.e-9,'native grid')
        for a in (z['first'],z['second']):
            y=1.-a['overlap']**2/(a['target_area']*a['pattern_squared'])
            need(abs(y-a['nmse'])<1.e-10,'solid-angle arithmetic')
        need(abs(z['second']['nmse']-grid-z['change'])<1.e-9,'angle change')
    return max(abs(z['order_shift'])for z in rows.values())


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--full',action='store_true',help='recalculate both quadratures')
    args=p.parse_args()
    if args.full:
        print(json.dumps(study(),allow_nan=False,indent=2))
    else:
        print('Largest saved change between quadrature orders',verify())
