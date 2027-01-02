"""Verify the Figure 4 input from the public solver and its 225 echo powers."""
import argparse
import cmath
import hashlib
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent


def check(ok,name):
    if not ok:
        raise ValueError(name)


def state_metrics(packet):
    """Scalar sums in row / column order. No solver or array helper imports."""
    raw=packet['states']['851']
    check(raw['original_start']==851 and raw['language']=='python','start')
    x=raw['state']
    phases=[]
    for name,count in [('phi',400),('theta',256)]:
        item=x[name]
        f=[complex(a,b)for a,b in zip(item['real'],item['imag'],strict=True)]
        check(len(f)==count and all(abs(abs(z)-1)<1.e-12 for z in f),name)
        phases.append(f)
    tile,overlay=phases
    field=[]
    for polar in (30,50,70):
        for az in (0,45,90):
            u=math.sin(math.radians(polar))*cmath.exp(1j*math.radians(az))
            field.append([cmath.exp(2j*math.pi*(u.real*r+u.imag*c)/3)
                          for r in range(20)for c in range(20)])
    sinr=[[] for _ in range(9)]
    for dr in range(5):
        for dc in range(5):
            w=tile.copy()
            for r in range(16):
                for c in range(16):
                    w[20*(r+dr)+c+dc]*=overlay[16*r+c]
            power=[10**(-73.88/10)*abs(sum(a*b for a,b in zip(d,w,strict=True)))**4 for d in field]
            for j,v in enumerate(power):
                sinr[j].append(v/(1+math.fsum(z for k,z in enumerate(power)if j!=k)))
    soft=[]
    hard=[]
    metrics=raw['metrics']
    for prob,data,control in zip(x['X'],sinr,metrics['binary_schedule'],strict=True):
        check(len(prob)==25 and min(prob)>=-1e-12 and abs(math.fsum(prob)-1)<1e-12,'mass')
        index=prob.index(max(prob))
        check(control==[int(j==index)for j in range(25)],'schedule')
        soft.append(math.fsum(a*b for a,b in zip(prob,data,strict=True)))
        hard.append(data[index])
    errors=[abs(metrics['min_relaxed_metric']-min(soft)),
            abs(metrics['min_binary_metric']-min(hard)),
            abs(metrics['maximum_constraint']-(x['eta']-min(soft))),
            abs(metrics['eta']-x['eta'])]
    check(all(e<1.e-9 for e in errors),'physical scores')
    return max(errors)


def verify(fresh=None):
    original=json.loads((HERE/'scope.json').read_bytes())
    proof=json.loads((HERE/'public-seed.json').read_bytes())
    stamps=proof['model']
    check(set(stamps)==set(proof['git_blobs'])==set(original['strict_source_hashes'])
          and len(stamps)==6,'solver inputs')
    changed=[k for k,h in stamps.items() if h!=original['strict_source_hashes'][k]]
    check(changed==proof['source_difference']==['run.py'],'source difference')
    check(proof['run']==original['start'] and proof['phase_identical'] and
          proof['rng']==original['rng_after_initialization'],'scope')
    path=HERE/'public-selection.json'
    if fresh is not None:
        meta=json.loads((fresh/'start.json').read_bytes())
        check(meta['source_hashes']==stamps and meta['mode']=='fresh' and
              meta['rng_end']==proof['rng'] and
              meta['phases_sha256']==proof['phase_sha256'],'fresh provenance')
        path=fresh/'initial/mis-sensing-fig3-20261229/selections.json'
    b=path.read_bytes()
    check(len(b)==proof['phase_bytes'] and
          hashlib.sha256(b).hexdigest()==proof['phase_sha256'],'all state bytes')
    q=json.loads(b)
    steps=q['states']['851']['history']
    check(len(steps)==30 and sum(x['stored_entries'] for x in steps)==3317,'history')
    return state_metrics(q)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('fresh',nargs='?',type=Path)
    print('Figure 4, start 851. Largest scalar score difference',verify(cli.parse_args().fresh))
