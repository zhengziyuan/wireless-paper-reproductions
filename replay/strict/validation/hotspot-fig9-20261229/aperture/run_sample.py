"""Single missing-region PCG64 draw from a full checkout. No file writes."""
from pathlib import Path
import argparse
import sys
import json
HERE=Path(__file__).resolve().parent
H9=HERE.parent
H20=H9.parent/'hotspot-instantaneous-20261229'
sys.path[:0]=[str(HERE),str(H20),str(H9)]
from results import need,read,GRID,values,expand,start,SCHEMES


def replay(n,i,original=None):
    need(n in GRID[1:] and 0<=i<1000,'choose an aperture above 4000 and an index from 0 to 999')
    if original is None:original=H9.parents[3]/'strict'/'hotspot-satcom'
    fallback=H9.parents[1]/'hotspot-satcom'
    sys.path[3:3]=[str(fallback),str(original)]
    from aperture import direct_record,sample,state_digest
    from quality import audit_python
    cfg=read(H9/'setup.json')
    cfg['reported']['subsurface_element_count']=n
    states=read(H20/'pcg64.json')
    old=read(H9/f'data-4000-{i//40*40:04d}.json')[i%40]
    other=read(H9/f'baselines-{i}.json') if old['status']=='failed' else None
    direct=direct_record(i,old,other)
    after=(read(H20/'observed-0960.json')[-1]['rng']['after'] if i==999 else state_digest(states[i+1][1]))
    packet=dict(index=i)
    q=sample(cfg,i,states[i][1],after,direct,packet)
    stats=audit_python(cfg,states[i][1],after,packet,q,direct)
    k=start('py',n)
    if i<k:
        saved=read(H9/f'data-8000-{i//40*40:04d}.json')[i%40]
    else:
        page=k+(i-k)//50*50
        saved=expand(read(HERE/f'py-{n}-{page:04d}.json')[i-page],'py')
    need(q['index']==saved['index'],'identity')
    return dict(elements=n,index=i,schemes=SCHEMES,fresh=values(q),published=values(saved),
                stops=q['stops'],flags=q['flags'],checks=stats)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('size',type=int,choices=GRID[1:])
    p.add_argument('index',type=int)
    args=p.parse_args()
    print(json.dumps(replay(args.size,args.index),indent=2,allow_nan=False))

