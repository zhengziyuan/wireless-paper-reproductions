"""Combine the earlier independently certified cases with the grid continuation."""
import json
import math
from pathlib import Path
import statistics
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE.parent/'models'),str(HERE.parent/'lattice'),str(HERE.parent/'six-antenna')]
from orbits import MODES,require
from extract_reference import rates
from models import operands,decode,encode,recover,fresh,close,digest
from portable import record_digest
from physics import mobile,channel,scenario
from itertools import combinations

LANES=('python','matlab')
BEGIN={4:208,6:200}
PAGE={4:20,6:10}
LAST={4:18,6:12}


def read(path):
    return json.loads(Path(path).read_bytes())


def normalize4(q):
    i=q['ordinal']
    out=dict(N=4,D=i//100+3,g=i%100,fingerprint=q['fingerprint'],peaks={},same={},changes={})
    for j,m in enumerate(MODES):
        out['peaks'][m]=q['draw_gaps'][j]
        out['same'][m]=q['python'][m]['winner']==q['matlab'][m]['winner']
        out['changes'][m]=[q[l][m]['gap']for l in LANES]
        for lane in LANES:
            t=q[lane][m]
            out.setdefault(lane,{})[m]=dict(indices=t['winner'],total=t['feasible'],mean=t['mean'],
                implementation_mean=t['mean'],power_error=t['power_error'],leak=t['leak'],
                sample_error=t['sample_error'],score=t['statistical'],screen='archived',
                product_sha256=t['product_sha256'],ties=t['ties'],finalists=t['exact'])
    return out


def normalize6(q):
    out=dict(N=6,D=q['D'],g=q['index'],input_sha256=q['source'],peaks={},same={},changes={})
    for j,m in enumerate(MODES):
        for k,kind in [('peaks','gaps'),('same','same'),('changes','cross')]:out[k][m]=q[kind][j]
        for lane in LANES:
            t=q[lane][m]
            fields={k:t[k]for k in ('indices','total','mean','power_error','leak','score','ties','finalists')}
            out.setdefault(lane,{})[m]=dict(fields,implementation_mean=t.get('native_mean',t['mean']),
                 sample_error=t['scalar_error' if lane=='python'else 'native_error'],screen='dense',
                 ratio_sha256=t['ratio_sha256'])
    return out


def prefix(n):
    if n==4:
        from panel import records
        return [normalize4(t)for t in records()[:BEGIN[n]]]
    from report_six import records
    q=records()
    require(len(q)==BEGIN[n],'dense population')
    return [normalize6(t)for t in q]


def folder(n):
    return HERE/f'fig{17+n//2}'


def study(n):
    rows=prefix(n)
    for src in sorted(folder(n).glob('cases-*.json')):
        require(src.name==f'cases-{len(rows):04d}.json','page order')
        part=read(src)
        require(0<len(part)<=PAGE[n],'page size')
        rows.extend(part)
    return rows


def waveforms(n,i,entry):
    d=i//100+3
    if i<BEGIN[n]:
        if n==4:
            from panel import raw
            from orbits import from_four
            return [from_four(raw(i)[lane])[0]for lane in LANES]
        from report_six import primitives
        from six import unpack
        return [unpack(t,d) for t in primitives(i)]
    block=BEGIN[n]+PAGE[n]*((i-BEGIN[n])//PAGE[n])
    packet=read(folder(n)/f'models-{block:04d}.json')[i-block]
    return recover_models(entry,packet,n,i)


def recover_models(entry,packet,n,i):
    require(packet['ordinal']==i,'primitive index')
    result=[]
    for lane in LANES:
        if n==4 and lane=='python' and i<700:
            from panel import raw
            from orbits import from_four
            raw_model=from_four(raw(i)[lane])[0]
        else:raw_model=recover(packet[lane],n,i//100+3)
        require(digest(encode(raw_model))==entry['digests'][lane],'frozen wave identity')
        result.append(raw_model)
    return result


def replay_case(row,models,full=False,kernel=None):
    n,d,g=[row[k]for k in ('N','D','g')]
    compare=fresh(n,d,g)
    for t in models:close(t,compare)
    sc=scenario(n,n-1,g,100.)
    exact=[operands(t,n,d)for t in models]
    if full:
        from orbits import shortlist,merge,choose
        summary=[merge([t],n,d) for t in shortlist(models,n,d,kernel)[0]]
    from fractions import Fraction
    for mode in MODES:
        y=[]
        for j,(lang,raw,score)in enumerate(zip(LANES,models,exact,strict=True)):
            t=row[lang][mode]
            ix=t['indices']
            v=score(ix,mode)
            if 'product_sha256'in t:
                require(record_digest(v)==t['product_sha256'],'exact product')
            else:
                from report_six import digest as dense_digest
                require(dense_digest(v)==t['ratio_sha256'],'dense product')
            require(abs(math.log2(float(v))-t['score'])<1.e-9,'statistical score')
            if full:
                new=choose(summary[j],mode,score)
                require(all(new[k]==t[k] for k in ('total','indices','ties')),'full search')
            u=score(row[LANES[1-j]][mode]['indices'],mode)
            require(v>=u and abs(math.log1p(float((v-u)/u))/math.log(2)-row['changes'][mode][j])<1.e-18,
                    'comparison with the choice of the other implementation')
            p=raw[0][ix]
            for a,b in combinations(p,2):
                delta=sum((Fraction(float(e))-Fraction(float(f)))**2 for e,f in zip(a,b,strict=True))
                require(delta>=Fraction(1,4),'frozen spacing')
            val,power,leak=mobile(channel(p,sc),1.,mode)
            require(abs(power-1.).max()<1.e-8 and (mode=='MRT'or leak.max()<1.e-9),'beam constraints')
            require(len(val)==1000 and abs(val.mean()-t['mean'])<1.e-8,'receiver mean')
            y.append(val)
        require(abs(abs(y[0]-y[1]).max()-row['peaks'][mode])<1.e-8,'paired draws')


def validate(n,i,row):
    d=i//100+3
    require((row['N'],row['D'],row['g'])==(n,d,i%100),'order')
    total=row['python']['MRT']['total']
    require(1<=total<=math.comb(d*d,n),'count')
    for m in MODES:
        for lane in LANES:
            t=row[lane][m]
            key=t['indices']
            require(len(key)==n and sorted(set(key))==key and 0<=key[0]<=key[-1]<d*d,'choice')
            require(1<=t['ties']<=t['finalists']<=t['total']==total,'contenders')
            require(0<=t['power_error']<1e-8 and 0<=t['leak']<1e-9,'beamforming')
            require(0<=t['sample_error']<1e-8 and abs(t['implementation_mean']-t['mean'])<1e-8,'mean check')
            require(min(t['score'],t['mean'])>0 and max(t['score'],t['mean'])<100,'positive rate')
            expected='archived'if n==4 and i<(700 if lane=='python'else 208)else (
                     'dense'if n==6 and i<200 else 'shapes')
            require(t['screen']==expected,'scope')
            if expected=='shapes':
                require(t['phase_error']<1.e-11 and t['max_product_error']<1.e-6,'phase check')
                require(1<=t['contenders']<=t['shapes']<=total,'orbit count')
        a,b=(row[lang][m]for lang in LANES)
        same=a['indices']==b['indices']
        require(same==row['same'][m] and min(row['changes'][m])>=0,'paired choices')
        require(row['peaks'][m]>=0 and (not same or row['peaks'][m]<1e-8),'aligned samples')
        require(abs(a['mean']-b['mean'])<=row['peaks'][m]+1.e-9,'peak difference')
    return total



def stats(values,reference):
    require(len(values)==100 and min(values)>0,'complete average')
    avg=statistics.fmean(values)
    return dict(mean=avg,se=statistics.stdev(values)/10,reference=reference,signed=avg-reference)


def summarize(n,rows,vectors,continuous):
    size=len(rows)
    require(300<=size<=100*(LAST[n]-2)and size%100==0,'complete settings only')
    grids=list(range(3,3+size//100))
    ref=rates(vectors,17+n//2)
    totals=[validate(n,i,row)for i,row in enumerate(rows)]
    groups=[rows[j:j+100]for j in range(0,size,100)]
    for j,g in enumerate(groups):
        require(len(set(totals[100*j:100*j+100]))==1 and len(g)==100,'population')
    q=dict(N=n,axes=grids,geometries=size,draws_per_lane=size*2000,feasible=totals[::100],
           covered_per_mode=sum(totals),continuous=continuous,comparison={})
    for lane in LANES:
        data={}
        for mode in MODES:
            points=[]
            for j,group in enumerate(groups):
                cases=[v[lane][mode]for v in group]
                means=[t['implementation_mean']for t in cases]
                theory=[t['score']for t in cases]
                choice=stats(means,ref[mode+'_enumeration'][j])
                choice.update(theoretical=statistics.fmean(theory),multiple=sum(t['ties']>1 for t in cases))
                points.append(choice)
            selected=[r[lane][mode]for r in rows]
            drops=[]
            for j,a in enumerate(grids):
                for k,b in enumerate(grids[j+1:],j+1):
                    if (b-1)%(a-1):continue
                    pairs=[(u[lane][mode],v[lane][mode])for u,v in zip(groups[j],groups[k],strict=True)]
                    declines=[u['score']-v['score'] for u,v in pairs]
                    require(max(declines)<1.e-8,'nested-grid statistical order')
                    diffs=[u['implementation_mean']-v['implementation_mean']for u,v in pairs]
                    drops.append(dict(smaller=a,larger=b,draw_average_decreases=sum(v>1.e-8 for v in diffs),
                                      largest=max(0.,max(diffs))))
            data[mode]=dict(points=points,nested=drops,maximum_plot_gap=max(abs(v['signed'])for v in points),
                    maximum_sample_error=max(v['sample_error']for v in selected),
                    ties=sum(v['ties']>1 for v in selected))
        q[lane]=data
    for m in MODES:
        q['comparison'][m]=dict(matches=[sum(t['same'][m]for t in group)for group in groups],
            max_draw_gap=max(t['peaks'][m]for t in rows),
            max_mean_gap=max(abs(t['python'][m]['mean']-t['matlab'][m]['mean'])for t in rows),
            max_aligned_gap=max(t['peaks'][m]for t in rows if t['same'][m]),
            max_statistical_cost=max(max(t['changes'][m])for t in rows))
    return q



def baselines(n,root=HERE.parent):
    p=root/('lattice' if n==4 else 'six-antenna')/'summary.json'
    q=read(p)
    return {l:{m:q[l]['movement'][m]for m in MODES}for l in LANES}


def replay(n):
    rows=study(n)
    q=summarize(n,rows,read(HERE.parent/'models/vectors.json'),baselines(n))
    require(q==read(folder(n)/'summary.json'),'summary')
    return rows,q


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('N',type=int,choices=[4,6])
    parser.add_argument('D',type=int)
    parser.add_argument('geometry',type=int)
    parser.add_argument('--library',type=Path,help='optional local build for a complete global check')
    args=parser.parse_args()
    n=args.N
    rows,q=replay(n)
    require(args.D in q['axes'] and 0<=args.geometry<100,'point')
    i=100*(args.D-3)+args.geometry
    kernel=None
    if args.library is not None:
        from orbits import library
        kernel=library(args.library)
    replay_case(rows[i],waveforms(n,i,rows[i]),kernel is not None,kernel)
    print('Verified both frozen models. The two modes select the same set across languages as follows.')
    print(rows[i]['same'])



def split(r):
    """Separate the numerical row from its lossless correction table."""
    row={k:v for k,v in r.items() if k!='model'}
    row['digests']={k:t['digest']for k,t in r['model'].items()}
    packet={k:v['packed']for k,v in r['model'].items()if 'packed'in v}
    packet.update(ordinal=100*(r['D']-3)+r['g'])
    return row,packet

