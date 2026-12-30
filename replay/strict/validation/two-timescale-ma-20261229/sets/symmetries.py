"""Classify all pairs of statistical winners without rounding their coordinates."""
from collections import Counter
from statistics import fmean
from itertools import combinations
import json
from grid_data import HERE, MODES, LANES, replay, require, read


def shape(q,d):
    u=[divmod(i,d) for i in q]
    a=min(x for x,y in u)
    b=min(y for x,y in u)
    return tuple(sorted((x-a,y-b)for x,y in u))


def distances(z):
    # Keep signed coordinate differences, including multiplicity, modulo
    # reversal of each pair. Scalar distance alone would lose direction.
    return sorted((x-u,y-v)for (u,v),(x,y) in combinations(z,2))


def relation(left,right,d):
    if tuple(left)==tuple(right):return 'same'
    a,b=shape(left,d),shape(right,d)
    if a==b:return 'translation'
    if a==shape([d*d-1-i for i in right],d):return 'inversion'
    if distances(a)==distances(b):return 'other_equal_differences'
    return 'other'


def audit(n):
    rows,summary=replay(n)
    results={}
    for m in MODES:
        categories=[]
        rates=[]
        peaks=[]
        for i,r in enumerate(rows):
            d=3+i//100
            p,t=(r[l][m] for l in LANES)
            label=relation(p['indices'],t['indices'],d)
            require((label=='same')==r['same'][m],'record identity')
            categories.append(label)
            rates.append(abs(p['implementation_mean']-t['implementation_mean']))
            peaks.append(r['peaks'][m])
        counts=dict(Counter(categories))
        require(counts['same']==sum(summary['comparison'][m]['matches']),'reported agreements')
        def example(x):
            i=max(range(len(rows)),key=x.__getitem__)
            return dict(d=3+i//100,g=i%100,difference=x[i],kind=categories[i],
                        **{l:rows[i][l][m]['indices'] for l in LANES})
        detail={}
        for l in LANES:
            stats=summary[l][m]['points']
            terms=[r[l][m]['implementation_mean']-r[l][m]['score']for r in rows]
            detail[l]=dict(total=len(terms),signed=fmean(terms),mean_absolute=fmean(map(abs,terms)),
                largest=example(list(map(abs,terms))),
                maximum_average_offset=max(abs(p['theoretical']-p['mean']) for p in stats))
        results[m]=dict(counts=counts,largest_mean=example(rates),largest_draw=example(peaks),
                        by_grid=[dict(Counter(categories[i:i+100])) for i in range(0,len(rows),100)],
                        sample_minus_statistical=detail)
    return results


def results():
    require(relation([0,1,4,8],[0,1,4,8],3)=='same','unchanged')
    require(relation([0,1,4,8],[1,2,5,9],4)=='translation','translation')
    require(relation([0,1,4,8],[7,11,14,15],4)=='inversion','central inversion')
    require(relation([0,1,4,8],[0,1,2,4],4)=='other','rotated')
    require(relation([0,1,4,10,12,17],[0,1,8,11,13,17],18)=='other_equal_differences',
            'distinct six-point sets can share every difference')
    return {str(n):audit(n) for n in (4,6)}


if __name__=='__main__':
    report=results()
    require(report==read(HERE/'symmetries.json'),'symmetry report')
    for n,data in report.items():
        for mode,v in data.items():print(n,mode,v['counts'])
