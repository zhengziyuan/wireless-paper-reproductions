"""Portable numerical evidence for the two available Figure 19 populations."""
import collections
from functools import lru_cache
import json
import math
from pathlib import Path
import statistics
import sys
import numpy as np

BASE = Path(__file__).resolve().parent
if __name__ == '__main__':
    sys.path[:0] = [str(BASE.parent), str(BASE.parent/'models')]
from extract_reference import rates
from physics import scenario
from ranking import MODES, need
from portable import audit
from solve import receiver
from ordered import summarize

COUNTS = dict(python=700, matlab=208)
PAGES = range(0,700,20)
LANES = tuple(COUNTS)


def read(f):
    return json.loads(Path(f).read_bytes())


def records():
    return [q for first in PAGES for q in read(BASE/f'points-{first:03d}.json')]


@lru_cache(maxsize=2)
def primitives_page(first):
    return read(BASE/f'waves-{first:03d}.json')


def raw(i):
    need(0 <= i < 700, 'position in file')
    r = primitives_page(i-i%20)[i%20]
    need(i == r['ordinal'],'wave index')
    return r


def check_case(t, i):
    need(t['ordinal'] == i and len(t['fingerprint']) == 64,'experiment order')
    for lane in LANES:
        need((lane in t) == (i < COUNTS[lane]), 'language population')
        if lane not in t:
            continue
        for m in MODES:
            q = t[lane][m]
            ix = q['winner']
            d = 3+i//100
            need(len(ix)==4 and ix==sorted(set(ix)) and 0<=ix[0]<=ix[-1]<d*d, 'index')
            axis = np.linspace(-1.6,1.6,d)
            loc = np.array([[axis[j//d],axis[j%d]] for j in ix])
            need(abs(loc-q['physical_x']).max()<2e-15, 'coordinates')
            dist = np.linalg.norm(loc[:,None]-loc[None,:],axis=2)+np.eye(4)
            need(dist.min() >= .5, 'spacing')
            need(0 <= q['sample_error'] < 1e-8 and 0 <= q['leak'] < 1e-9
                 and 0 <= q['power_error'] < 1e-8, 'receiver error')
            need(0 < q['mean'] < 1000 and 0 < q['statistical'] < 1000, 'objectives')
            need(q['feasible'] == (126,1820,12650,58905,211876,446421,1258590)[d-3], 'feasible population')
            need(1 <= q['ties'] <= q['exact'] <= q['feasible'] and
                 all(len(q[k]) == 64 for k in ['upper_sha256','product_sha256']), 'exhaustive bounds')
    if i<208:
        for j,m in enumerate(MODES):
            x,y = (t[l][m] for l in LANES)
            need(abs(x['mean']-y['mean']) <= t['draw_gaps'][j]+1e-10, 'draw difference')
            for v in (x,y):
                need(0<=v['gap'] and (v['gap']==0)==v['equal'], 'same-model ranking')
    need(('baseline' in t)==(i<100), 'SCA population')
    if i>=100:
        return
    for l in LANES:
        z=t['baseline'][l]
        fixed = read(BASE.parent/'fig10'/f'fixed-{900+50*(i//50):04d}.json')[i%50]
        need(fixed['draw_sha256'][LANES.index(l)] == z['fixed'] and fixed['numerical_pass'], 'fixed comparator')
        for m in MODES:
            r=z[m]
            need(r['count']==4*r['sweeps'] and r['first_stop'] and r['last_increase']<5e-5,
                 'coordinate termination')
            need(r['saved_certificate_violations']==0 and r['gap_exceedances']==r['primal_exceedances']==0,
                 'first order tests')
            need(r['max_gap_ratio']<=1 and r['max_primal_ratio']<=1 and r['max_objective_error']<1e-8
                 and min(r['min_increment'],r['min_lower_slack'])>=-1e-6, 'minorant check')
            need(np.max(abs(np.asarray(r['terminal'])))<=1.6+1e-6 and r['power_error']<1e-8
                 and r['sample_error']<1e-8 and r['leak']<1e-9, 'SCA validation')


def rerun(i, row, packet, full=False, physical=False):
    need(packet['ordinal'] == i == row['ordinal'],'packet identity')
    sc = scenario(4,3,i%100,100.)
    samples = {}
    for lane,other in (LANES,LANES[::-1]):
        if lane not in row:
            continue
        x = row[lane]
        result = audit(packet[lane], x, row.get(other), full)
        for m in MODES:
            for k,v in result[m].items():
                need(x[m][k]==v, 'bound or cross-ranking')
            if physical:
                s, y = receiver(sc,x[m]['physical_x'],m)
                need(abs(s['mean']-x[m]['mean'])<1e-8, 'receiver replay')
                samples[lane,m] = y
                if lane=='matlab':
                    need(abs(abs(samples['python',m]-y).max()-row['draw_gaps'][MODES.index(m)])<2e-8, 'sample discrepancy')
                if i<100:
                    b=row['baseline'][lane][m]
                    s, _ = receiver(sc,b['terminal'],m)
                    need(abs(s['mean']-b['mean'])<1e-8, 'SCA receiver replay')


def line(values, ref, d):
    count = len(values)
    complete = count == 100
    mu = statistics.fmean(values)
    return dict(D=d, geometries=count, mean=mu, se=statistics.stdev(values)/math.sqrt(count),
                reference=ref, signed=mu-ref if complete else None)



def summarize_all(rows, vector_data, original):
    need(len(rows)==700 and len({r['fingerprint'] for r in rows})==700,'unique inputs')
    ref=rates(vector_data,19)
    for i,r in enumerate(rows):
        check_case(r,i)
    out=dict(figure=19, scope='statistical selection and fixed-sample evaluation',
             paper_pass=False, full_target_per_language=1600, axes=list(range(3,19)))
    for lang in LANES:
        n=COUNTS[lang]
        q=rows[:n]
        grid={m:[] for m in MODES}
        base={}
        all_points=[]
        for m in MODES:
            for start in range(0,n,100):
                path=q[start:start+100]
                value=line([r[lang][m]['mean'] for r in path],
                           ref[m+'_enumeration'][start//100],3+start//100)
                grid[m].append(value)
                if value['signed'] is not None:
                    all_points.append(abs(value['signed']))
            base[m]=line([r['baseline'][lang][m]['mean'] for r in rows[:100]],ref[m+'_SCA'][0],None)
        v=[r[lang][m] for r in q for m in MODES]
        out[lang]=dict(geometries=n, full_settings=n//100,
             sources=dict(collections.Counter(r[lang]['source'] for r in q)),
             grid=grid, movement=base, grid_draws=2000*n, movement_draws=200000, fixed_draws=300000,
             coordinate_count=sum(r['baseline'][lang][m]['count'] for r in rows[:100] for m in MODES),
             feasible_per_mode=sum(r[lang]['MRT']['feasible'] for r in q),
             products_computed_exactly=sum(j['exact'] for j in v),
             nonunique=sum(j['ties']>1 for j in v),
             maximum_sample_error=max(j['sample_error'] for j in v),
             maximum_grid_discrepancy=max(all_points))
    cross={}
    for j,m in enumerate(MODES):
        matched=rows[:208]
        def differ(r):
            return r['python'][m]['winner']!=r['matlab'][m]['winner']
        cross[m]=dict(different_sets=sum(differ(r) for r in matched),
             max_loss_on_other_choice=max(r[l][m]['gap'] for r in matched for l in LANES),
             max_difference_at_same_indices=max(r['draw_gaps'][j] for r in matched if not differ(r)),
             max_mean_gap=max(abs(r['python'][m]['mean']-r['matlab'][m]['mean']) for r in matched),
             max_sample_gap=max(r['draw_gaps'][j] for r in matched))
    out['paired']=cross
    out['archived_ordered_control']=summarize(original, rows[0]['python'])
    need(out['archived_ordered_control']==original['comparison'],'fixed sample control')
    return out


if __name__ == '__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ordinal',type=int,help='zero-based grid ordinal from 0 to 699')
    ap.add_argument('--all',action='store_true',help='rebuild all integer screens and 1,000-draw grid checks')
    opts=ap.parse_args()
    data=records()
    if opts.ordinal is not None:
        i=opts.ordinal
        need(0<=i<len(data),'ordinal')
        check_case(data[i],i)
        rerun(i,data[i],raw(i),True,True)
        print(json.dumps(data[i],indent=2))
    else:
        output=summarize_all(data,read(BASE.parent/'models/vectors.json'),read(BASE/'ordered.json'))
        need(output == read(BASE/'summary.json'),'summary')
        for i,r in enumerate(data):
            rerun(i,r,raw(i),opts.all,opts.all)
        print(json.dumps(output,indent=2))
