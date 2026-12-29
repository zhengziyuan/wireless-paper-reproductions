"""Export numerical check inputs without including a private checkpoint."""
import argparse
from scipy.io import savemat
from pathlib import Path
from instant import HERE, read, need, read_batch
from rebuild import scene,stream,decode
import numpy as np


def data():
    cfg=read(HERE/'setup.json')
    source=read(HERE/'recovery.json')['records']
    out={};dims=[]
    for row in source:
        i=row['index']
        f,rng=scene(cfg,row['prior'])
        for j,x in enumerate(stream(rng),1):
            if j==row['iteration']:
                z=x
        need(rng.bit_generator.state==row['after'],'end of draw bank')
        r=read(HERE/f'phase-{i}.json')
        out[f'case{i}']=dict(direct=f['direct'],cascade=f['cascade'],nhu=f['nhu'],W=decode(row['w']),
                   phi=decode(row['phi']),qt=decode(row['a']),z=z,V=decode(r['V']),selected=decode(r['selected']),
                   dual=np.array(r['report']['dual']),gain=r['report']['objective'],rounded=r['report']['rounded'],
                   rate=r['rate'],sinr=np.array(r['sinr']))
        dims.append(i)
    need(dims==[356,398,403,824],'four restored states')
    rows=[]
    for k in (4000,8000):
        for a in read_batch(k):
            if a['status']=='executed':
                for j,obs in enumerate(a['observations']):
                    rows.append([k,a['index'],j,*obs])
    out['records']=np.asarray(rows,dtype=float)
    need(out['records'].shape==(7650,21),'sample rows')
    return out


def export(filename):
    with Path(filename).open('xb') as f:
        savemat(f,data(),oned_as='column',do_compression=False)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    export(p.parse_args().output)
