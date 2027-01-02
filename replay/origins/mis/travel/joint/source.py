"""Extract only first-layer reference phases from the two main studies."""
import json
import sys
from pathlib import Path
from collections import Counter

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from route import ROOT, candidates, best, key, need, power, np


def records():
    out=[]
    for group in ('map','splits','users'):
        for p in sorted((HERE.parent/'cases').glob(group+'-*.json')):
            out.extend(json.loads(p.read_bytes()))
    need(Counter(r['figure']for r in out)=={9:591,10:72,11:48},'ordered points')
    need(len({(r['figure'],r['point'])for r in out})==711,'plot ids')
    return out


def unique():
    out={}
    for r in records():
        code=r['code']
        if code in out:
            a=out[code]
            for f in ('K','m','n','source','phi','theta','values','routes','free','trip','first'):
                need(r[f]==a[f],'repeat '+f)
        else:
            out[code]=r
    need(len(out)==705,'distinct geometries')
    return out


def extract():
    states,_=candidates(ROOT)
    reference={}
    for z in unique().values():
        m,n,k=z['m'],z['n'],z['K']
        code=key(m,[0,0],k)
        _,selection=best(states[code])
        phi=selection['phi']
        score=power(m,[0,0],selection,np.linspace(-60.,60.,k)).min()
        need(abs(score-z['first'])<2.e-8,'static start')
        reference[code]=phi
        src,point=best(states[z['code']])
        need(src==z['source'] and all(point[i]==z[i] for i in ('phi','theta')),'mobile start')
    return reference


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--save',type=Path)
    args=cli.parse_args()
    data=extract()
    if args.save:
        with args.save.open('x',encoding='utf8',newline='\n')as f:
            json.dump(data,f,separators=(',',':'),allow_nan=False)
            f.write('\n')
    else:
        need(data==json.loads((HERE/'first.json').read_bytes()),'static inputs')
    print(len(data),'distinct fixed designs for 705 movable geometries.')
