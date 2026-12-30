"""A separate channel-wise bound for the 1,000 native Twister inputs."""
from pathlib import Path
import sys,math,statistics
import numpy as np

HERE=Path(__file__).resolve().parent
OLD=HERE.parent
CHAPTER=OLD.parent/'hotspot-instantaneous-20261229'
if CHAPTER.is_dir():
    sys.path[:0]=list(map(str,[OLD,CHAPTER]))
from ceiling import protect,fixed
from phase_ceiling import upper
from instant import need,GRID,SCHEMES,read
from rebuild import decode


def certify(records):
    channels=[]
    for r in records:
        need(r['count']==4000 and len(r['shared'])==64,'channel anchor')
        channels.append(tuple(decode(r[k]) for k in ('direct','nhu','raw','phi0')))
    D,G,A,X=(np.stack(z)for z in zip(*channels,strict=True))
    n=len(records)
    need(D.shape==(n,6,16) and G.shape==(n,10,16) and A.shape==(n,6,25,16) and X.shape==(n,25),'dimensions')
    need(np.max(abs(abs(X)-1))<1.e-10,'phases')
    S,b,floor,price=protect(G)
    L=np.linalg.cholesky(S)
    Z=np.linalg.inv(L.conj().transpose(0,2,1))
    residual=float(np.max(abs(Z.conj().transpose(0,2,1)@S@Z-np.eye(16))))
    need(residual<1.e-10,'normalization')
    values=[fixed(D,S,b)[0].sum(axis=1)]
    B=np.einsum('numk,nm->nuk',A,X)
    for count in GRID:
        ratio=count/28000
        locked=fixed(D+ratio*B,S,b)[0].sum(axis=1)
        movable=upper(np.concatenate((D[:,:,None,:],ratio*A),axis=2),Z,b)[0]
        values.extend([locked,movable])
    v=np.stack(values,axis=1)
    need(v.shape==(n,15) and np.isfinite(v).all() and v.min()>0,'bounds')
    return dict(floor=floor,residual=residual,rows=[[q['index'],q['shared'],*a.tolist()] for q,a in zip(records,v,strict=True)])


def summary(pages,report,get_rates):
    cells=[]
    for page in pages:
        need(page['floor']>1.e-10 and page['residual']<1.e-10,'dual checks')
        cells+=page['rows']
    need([r[0]for r in cells]==list(range(1000)) and len({r[1]for r in cells})==1000,'ordered native channels')
    limits=[r[2:] for r in cells]
    need(all(len(v)==15 and min(v)>0 and all(map(math.isfinite,v)) for v in limits),'bounds')
    audit=[];misses=0
    for j,n in enumerate(GRID):
        labels=[2+2*j,2+2*j,0,1+2*j,2+2*j,2+2*j]
        rates=get_rates(n)
        need(len(rates)==1000,'rate population')
        schemes={}
        for k,key in enumerate(SCHEMES):
            lim=[v[labels[k]]for v in limits]
            ys=[r[k]for r in rates]
            delta=min(a-b for a,b in zip(lim,ys,strict=True))
            top=statistics.fmean(lim)
            curve=report['mt']['series'][j]['curves'][key]
            need(delta>=-1.e-8 and abs(statistics.fmean(ys)-curve['mean'])<1.e-10,'terminal proof')
            z=dict(ceiling=top,minimum_slack=delta)
            if 'reading'in curve:
                gap=curve['reading']-curve['allowance']-top
                z.update(beyond=gap>0,signed_excess=gap)
                misses+=gap>0
            schemes[key]=z
        audit.append(dict(elements=n,methods=schemes))
    return dict(samples=len(cells),outside=misses,panels=audit,
                smallest_eigenvalue=min(t['floor']for t in pages),normalization=max(t['residual']for t in pages))


def from_native_packet(sample):
    """Pass a decoded standalone MATLAB 4,000-element packet."""
    page=certify([sample])
    index=sample['index']
    saved=read(HERE/f'limits-{index//100*100:04d}.json')['rows'][index%100]
    need(saved[:2]==page['rows'][0][:2],'exact native channel digest')
    return float(np.max(abs(np.subtract(saved[2:],page['rows'][0][2:]))))


def replay():
    from results import load_bank,expand,values,match
    def rates(n):
        return [values(expand(x,'mt'))for x in load_bank('mt',n)]
    q=summary([read(HERE/f'limits-{i:04d}.json')for i in range(0,1000,100)],
              read(HERE/'summary.json'),rates)
    match(q,read(HERE/'native-ceilings.json'))
    return q


if __name__=='__main__':
    q=replay()
    print(q['outside'],'of 35 readings above native ceilings')
