"""Extract a compact, MATLAB-only demonstration from the raw exchange."""
from argparse import ArgumentParser
from pathlib import Path
import io
import numpy as np
from scipy.io import loadmat

from records import write_new,require,population
from native import sources


def matrix(rows):
    stream = io.StringIO()
    np.savetxt(stream,np.asarray(rows),fmt='%.17g',delimiter=',')
    return stream.getvalue().encode('utf8')


def extract(folder):
    records,_,refs = sources()
    # Purposeful coverage: known cases, numerical contacts, fallback decisions,
    # a weak profile, no-surface settings, and unaltered controls.
    old_seven = ((0,80),(6,80),(74,49),(84,32),(85,32),(86,19),(86,32))
    indices = {population().index(pair) for pair in old_seven}
    indices.update((0,425,766,916,1447,2049,2091,2385,2563,2570,2936,2937,3036,
                    3271,4304,4535,4652,4789))
    indices.update(next(i for i,t in enumerate(records) if t['source']==j) for j in (1,2,3))
    indices.add(next(i for i,t in enumerate(records) if t['refined']<1.e-10 and not t['ris']))
    subset = sorted(indices)
    rows = np.vstack([loadmat(p)['data'] for p in sorted(folder.glob('states-*.mat'))])
    angles = loadmat(folder/'angles.mat')
    states = rows[np.isin(rows[:,0],subset)]
    marks = angles['marks']
    marks = marks[np.isin(marks[:,0],subset)]
    trial = np.column_stack((subset,angles['trial'][subset]))
    checks = []
    for state in states:
        i,h = map(int,state[:2])
        for a in ([h,1] if h==0 and angles['trial'][i,0] else [h]):
            t = refs[i,a]
            tags = [t[('trial_' if a==1 else '')+k] for k in ('rate','nmse','utility','ordinary','side')]
            tests = [0.,0.] if a==1 else [t['micro'],t['tick']]
            checks.append([i,a,t['id'],t['seed'],*tags,*tests])
    require(len(checks)==sum(i in indices for i,h in refs),'complete compact sample')
    data = dict(controls=states,marks=marks,angles=trial,checks=checks)
    info = {k:len(v) for k,v in data.items()}
    return info,{k+'.csv':matrix(q) for k,q in data.items()}


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path,help='exchange directory created by native.py --export')
    parser.add_argument('output',type=Path,help='unused path')
    p = parser.parse_args()
    stats,files = extract(p.input)
    write_new(p.output,files)
    print(stats)
