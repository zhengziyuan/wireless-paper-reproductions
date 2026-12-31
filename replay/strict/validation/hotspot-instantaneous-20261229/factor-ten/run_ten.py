"""Independent full-budget PCG64 replay of one six-user draw at 10 dB."""
from pathlib import Path
import argparse,json,sys
HERE=Path(__file__).resolve().parent
CHAPTER=HERE.parent
H9=CHAPTER.parent/'hotspot-fig9-20261229'
sys.path[:0]=[str(HERE),str(CHAPTER),str(H9/'aperture'),str(H9)]


def replay(i,original=None):
    if original is None:original=CHAPTER.parents[3]/'strict'/'hotspot-satcom'
    sys.path[4:4]=[str(CHAPTER.parents[1]/'hotspot-satcom'),str(original)]
    from six_users import compute,audit,state_digest
    from results import need,read,values,SCHEMES,expand
    need(0<=i<1000,'index')
    cfg=read(CHAPTER/'configuration.json')
    cfg['reported']['kappa_satellite_db']=10
    states=read(CHAPTER/'pcg64.json')
    tail=read(CHAPTER/'observed-0960.json')[-1]['rng']['after']if i==999 else state_digest(states[i+1][1])
    packet={}
    q=compute(cfg,i,states[i][1],tail,packet)
    tests=audit(cfg,states[i][1],tail,packet,q)
    v=expand(read(HERE/f'py-{i//50*50:04d}.json')[i%50],'py',reused_direct=False)
    need(v['index']==i,'case order')
    return dict(index=i,schemes=SCHEMES,fresh=values(q),published=values(v),
                stops=q['stops'],flags=q['flags'],checks=tests)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('index',type=int)
    print(json.dumps(replay(p.parse_args().index),indent=2,allow_nan=False))
