"""Compute the updated panels from the 1,152 verified beam and RIS designs."""
import argparse
from pathlib import Path
import math

from audit_finish import HERE, need, verify, selected
from score import assess_arch, chart, name, series, table


def products(folder=None):
    # First check the per-user physics and stopping tests. Only the selected
    # controls supply the points, including the PA updates tied to AP.
    stats, _, merged = verify(folder or HERE/'states', full=True, archived=folder is None)
    need(stats['count']['endpoints']==1152 and stats['count']['stationary_tests']==552,
         'complete physical review')
    cfgs, old, _ = selected()
    data = series({cfg:merged[key] for key,cfg in cfgs.items()})
    need(len(data)==1360, 'all tabulated points')
    for v in data:
        a=[v[f'sinr_{i}'] for i in range(1,7)]
        r=math.fsum(math.log2(1.+x) for x in a)
        need(abs(v['minimum']-min(a))<1.e-8 and abs(v['sum_rate']-r)<1.e-8,
             'six users on one control')
        need(abs(v['value']-(r if v['figure']==12 else min(a)))<1.e-8,'displayed metric')
    comparison=assess_arch(cfgs,old,merged)
    out={'curves.csv':table([dict(v,scheme=name(v['scheme'])) for v in data]),
         'architecture.csv':table(comparison)}
    for f in range(2,13):
        svg=chart(f,data)
        need('JOINT PHASE SEARCH' in svg,'heading')
        svg=svg.replace('JOINT PHASE SEARCH','FINAL PHASE CHECK')
        svg=svg.replace('Joint uses a common command set and refits power for every budget.',
                        'Joint refines the selected phases at the operating point.')
        out[f'figure-{f:02d}.svg']=svg
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--states',type=Path,help='directory with replacement angles-*.json')
    parser.add_argument('--out',type=Path,help='new destination instead of verification')
    options=parser.parse_args()
    files=products(options.states)
    if options.out:options.out.mkdir(parents=True,exist_ok=False)
    for k,v in files.items():
        if options.out:
            with (options.out/k).open('xb')as f:f.write(v.encode('utf8'))
        else:need((HERE/k).read_text('utf8')==v,k)
    print('Verified all 216 settings, 1,360 tabulated points and 11 panels.')
