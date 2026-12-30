"""Exact two-user envelope for unit-modulus phases and every legal shift pair.

No random starts, figure ordinates or reference phases enter this calculation.
See README.md for the reduction to disjoint paths and one angular variable.
"""
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from beams import response, positions, require, read, RHO, patterns


def components(count,x,y):
    """Edges join placements of each mobile element in the two schedule slots."""
    if np.array_equal(x,y):
        return [[i]for i in range(count)]
    after=dict(zip(x,y))
    pred=set(y)
    paths=[]
    for j in range(count):
        if j in pred:
            continue
        chain=[j]
        while chain[-1] in after:
            chain.append(after[chain[-1]])
        paths.append(chain)
    require(sum(map(len,paths))==count,'translation forest')
    return paths


def wrap(t):
    return (t+np.pi)%(2*np.pi)-np.pi


def envelope(length,delta):
    # Every term changes phase by (t-t0)/2 within an interval. Breakpoints
    # occur when delta_j + length_j*t is an odd multiple of pi.
    n=length.sum()
    edges=np.repeat(np.arange(len(length)),length)
    ordinal=np.arange(n)-np.repeat(np.cumsum(length)-length,length)
    turns=((np.pi-delta[edges]+2*np.pi*ordinal)/length[edges])%(2*np.pi)
    left=np.sort(turns)
    right=np.r_[left[1:],left[0]+2*np.pi]
    mid=(left+right)*.5
    angle=wrap(delta+mid[:,None]*length)/(2*length)
    z=(length*np.exp(1j*angle)).sum(axis=1)
    t=np.clip(mid-2*np.angle(z),left,right)
    val=np.real(z*np.exp(.5j*(t-mid)))
    j=int(np.argmax(val))
    y=float(t[j])
    residual=wrap(delta+y*length)/length
    require(abs(float(val[j])-float(length@np.cos(.5*residual)))<1e-9,'envelope maximum')
    return float(val[j]),y,residual


def complex_pairs(z):
    return np.column_stack([z.real,z.imag]).tolist()


def realize(x,y,a,paths,delta,angle,r):
    lookup={m:j for j,m in enumerate(x)}
    theta=np.ones(len(x),complex)
    phi=np.ones(len(delta),complex)
    for chain,beta in zip(paths,r):
        previous=1.+0j
        for j,m in enumerate(chain):
            phi[m]=np.exp(-.5j*beta)*np.conj(a[0,m])
            f=np.exp(1j*(beta-angle-delta[m]))
            if j+1<len(chain):
                k=lookup[m]
                require(y[k]==chain[j+1],'edge identity')
                theta[k]=previous/f
                previous=theta[k]
            else:
                require(abs(previous-f)<1e-9,'component product')
    phi[x]/=theta
    return complex_pairs(phi),complex_pairs(theta)


def optimum(first,second,angles=(-60,60)):
    a=response(first,angles)
    delta=np.angle(a[1]*np.conj(a[0]))
    pos=positions(first,second)
    scores=np.zeros((len(pos),len(pos)))
    peak=-1
    for i,x in enumerate(pos):
        for j,y in enumerate(pos):
            paths=components(len(delta),x,y)
            length=np.array([len(s)for s in paths])
            dif=np.array([sum(delta[m]for m in s)for s in paths])
            value,t,r=envelope(length,dif)
            scores[i,j]=value
            if value>peak:
                phi,theta=realize(x,y,a,paths,delta,t,r)
                state=dict(ms1=list(first),ms2=list(second),phi=phi,theta=theta)
                peak=value
                choices=[i,j]
                best=state
    gain=RHO*scores**2
    v=patterns(best,angles)
    chosen=v[[0,1],choices]
    expected=RHO*peak**2
    require(max(abs(chosen-expected))<1e-9,'feasible upper bound')
    require(abs(float(v.max(axis=1).min())-expected)<1e-9,'best schedule')
    return dict(angles=list(angles),state=best,choices=choices,peak=expected,
                chosen=chosen.tolist(),offsets=len(pos),snr=gain.tolist())


def settings():
    for row in (False,True):
        for width in (36,16,4):
            yield ([64,1],[width,1])if row else ([1,64],[1,width])
    for side in (6,4,2):
        yield [8,8],[side,side]


def all_pairs():
    return [optimum(a,b)for a,b in settings()]


def validate(results,matlab):
    require(len(results)==len(matlab)==9,'settings count')
    errors=[]
    for q,m,(a,b) in zip(results,matlab,settings()):
        s=q['state']
        require((a,b)==(s['ms1'],s['ms2'])and q['angles']==[-60,60],'axes')
        n=len(positions(a,b))
        require(q['offsets']==n and np.shape(q['snr'])==(n,n),'schedule pairs')
        table=np.array(q['snr'])
        peak=float(table.max())
        require(np.all(table>0) and peak<=40.96+1e-9,'physical range')
        v=patterns(s,[-60,60])
        u=v[[0,1],q['choices']]
        require(np.shape(m['powers'])==v.shape and np.shape(m['table'])==table.shape,'native sizes')
        errors.append(dict(pairs=n*n,powers=v.size,peak=peak,
             bound_difference=float(np.max(abs(table-m['table']))),
             achievable=float(max(abs(u-peak))),chosen=float(max(abs(u-q['chosen']))),
             terminal=float(abs(q['peak']-peak)),pattern_difference=float(np.max(abs(v-m['powers'])))))
        require(max(list(errors[-1].values())[3:])<1e-9,'bound or construction mismatch')
    return errors


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild',action='store_true',help='repeat the full finite search')
    opt=parser.parse_args()
    q=read(HERE/'two.json')
    native=read(HERE/'two-native.json')
    print(validate(q,native))
    if opt.rebuild:
        for a,b in zip(all_pairs(),q,strict=True):
            # Several placements can tie. Test the full value table rather
            # than relying on identical roundoff in the maximizer indices.
            require(np.max(abs(np.subtract(a['snr'],b['snr'])))<1.e-9,'ordered pairs')
            require(abs(a['peak']-b['peak'])<1.e-9,'attained power')
        print('Rebuilt every ordered placement pair')

