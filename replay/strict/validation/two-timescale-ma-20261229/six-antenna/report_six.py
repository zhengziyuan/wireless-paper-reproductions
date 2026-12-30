"""Figure 20. Numerical evidence by geometry, design and implementation."""
import hashlib
import statistics
from itertools import product
import json
from pathlib import Path
import sys
import math
import numpy as np
HERE=Path(__file__).resolve().parent
if __name__=='__main__':
    sys.path[:0]=[str(HERE.parent),str(HERE.parent/'models')]
from six import F,MODES,Model,pack,layout,unpack,inspect_native,receive,rank,need
from extract_reference import rates

LANES=('python','matlab')


def read(f):
    return json.loads(Path(f).read_text('utf8'))


def digest(q):
    return hashlib.sha256((str(q.numerator)+'/'+str(q.denominator)).encode()).hexdigest()


def reduce(src):
    """Keep winner, diagnostics and digest. All exact products can be rebuilt."""
    out={k:src[k]for k in ('D','index','source','same','gaps','cross')}
    for lang in LANES:
        out[lang]={}
        for m in MODES:
            data=dict(src[lang][m])
            a,b=data.pop('product')
            q=F(int(a),int(b))
            need(str(q.numerator)==a and str(q.denominator)==b,'lowest terms')
            data['ratio_sha256']=digest(q)
            out[lang][m]=data
    return out

def control(row,primitives,full=False,physical=False):
    d=row['D'];g=row['index']
    models=[unpack(p,d)for p in primitives]
    inspect_native(models[1],models[0])
    if physical:inspect_native(models[0],layout(d,g))
    z=[]
    for j,lang in enumerate(LANES):
        model=Model(models[j])
        if full:again=rank(models[j])
        obs=[]
        for i,m in enumerate(MODES):
            v=row[lang][m]
            ix=v['indices']
            a=model.exact(ix,m)
            need(digest(a)==v['ratio_sha256'],'winner fraction')
            need(abs(math.log2(float(a))-v['score'])<1.e-12,'log score')
            other=row[LANES[1-j]][m]
            b=model.exact(other['indices'],m)
            need(a>=b,'cross competitor')
            need(abs(math.log1p(float((a-b)/b))/math.log(2)-row['cross'][i][j])<1.e-20,'exact cross gap')
            if full:
                for k in ('total','indices','ties'):
                    need(again[m][k]==v[k],'complete ranking')
            if physical:
                y,p=receive(g,model.grid[ix],m)
                need(abs(v['mean']-p['mean'])<1.e-8,'receiver')
                obs.append(y)
        z.append(obs)
    if physical:
        need(np.max(abs(np.max(abs(np.array(z[0])-z[1]),axis=1)-row['gaps']))<1.e-8,'paired rates')


def line(values,b):
    need(len(values)==100 and min(values)>0 and max(values)<100,'100 geometry means')
    y=statistics.fmean(values)
    return dict(mean=y,se=statistics.stdev(values)/10.,reference=b,signed=y-b)


def observed(lane,tag):
    return lane['mean']if tag=='python' else lane['native_mean']


def summarize(rows,baseline,vectors):
    need(len(rows)%100==0 and 100<=len(rows)<=400 and len(baseline)==100,'grid coverage')
    axis=list(range(3,3+len(rows)//100))
    ref=rates(vectors,20)
    need(len(ref['MRT_enumeration'])==len(ref['ZF_enumeration'])==10,'reference axis')
    need(len({r['source']for r in rows})==len(rows),'distinct grid inputs')
    for g,r in enumerate(baseline):
        need(g==r['g']and r['source']==rows[g]['source'],'continuous inputs')
        for lane,m in product(LANES,MODES):
            d=r[lane][m]
            p=np.asarray(d['positions'])
            need(d['count']==d['sweeps']*6 and 1<=d['sweeps']<=10000,'coordinate count')
            need(d['numerical']and d['first_stop']and d['step_error']<1.e-8,'stopping')
            need(d['power_error']<1.e-8 and d['leak']<1.e-9 and d['sample_error']<1.e-8,'physical')
            need(d['source']in (7,20)and abs(d['original']-d['mean'])<1.e-9,'continuous mean')
            need(p.shape==(6,2)and p.min()>=-1.6-1e-10 and p[:,0].max()<=1.6+1e-10
                 and p[:,1].max()<=2.4+1e-10,'offset box')
            need(min(np.linalg.norm(p[i]-p[j])for i in range(6)for j in range(i))>=.5-1.e-6,'spacing')

    for ordinal,r in enumerate(rows):
        d=3+ordinal//100
        need(r['D']==d and r['index']==ordinal%100 and len(r['source'])==64,'ordinal')
        for j,m in enumerate(MODES):
            same=r['python'][m]['indices']==r['matlab'][m]['indices']
            need(r['same'][j]==same,'set identity')
            need(0<=r['gaps'][j]and (not same or r['gaps'][j]<1.e-8),'same winner')
            for lane in LANES:
                z=r[lane][m]
                ix=z['indices']
                need(ix==sorted(set(ix))and len(ix)==6 and ix[0]>=0 and ix[-1]<d*d,'six distinct sites')
                need(1<=z['ties']<=z['finalists']<=z['total']==math.comb(d*d,6),'complete search')
                need(z['leak']<1.e-9 and z['power_error']<1.e-8,'receiver constraints')
                need(m=='MRT'or z['residual']<1.e-10,'inverse')
                if lane=='python':
                    need(z['scalar_error']<1.e-8 and z['score_error']<1.e-10,'original receiver')
                else:
                    need(z['native_error']<1.e-8 and z['native_residual']<1.e-10
                         and abs(z['native_mean']-z['mean'])<1.e-9,'native receiver')

    out=dict(D=axis,geometries=len(rows),target=1000,sets_per_mode_per_lane=sum(math.comb(d*d,6)*100 for d in axis),
          paper_pass=False,grid_samples_per_lane=len(rows)*2000,continuous_samples_per_lane=200000)
    for lane in LANES:
        values={}
        for k in MODES:
            values[k]=[line([observed(z[lane][k],lane) for z in rows[i*100:i*100+100]],ref[k+'_enumeration'][i])
                       for i in range(len(axis))]
        moving={k:line([t[lane][k]['original']for t in baseline],ref[k+'_SCA'][0])for k in MODES}
        series=[t for m in MODES for t in values[m]]+list(moving.values())
        active=[r[lane][m]for r in baseline for m in MODES]
        key='native_error'if lane=='matlab'else 'scalar_error'
        out[lane]=dict(grid=values,movement=moving,largest_plot_gap=max(abs(t['signed'])for t in series),
          max_error=max(r[lane][m][key]for r in rows for m in MODES),fresh=sum(i['source']==20 for i in active),
          coordinates=sum(i['count']for i in active),longest=max(i['sweeps']for i in active),
          most_candidates=max(r[lane][m]['finalists']for r in rows for m in MODES),
          continuous_error=max(i['sample_error']for i in active))
    out['paired']={m:dict(matched=sum(r['same'][j]for r in rows),
                same_by_grid=[sum(r['same'][j]for r in rows[i*100:i*100+100])for i in range(len(axis))],
                max_exact_delta=max(max(r['cross'][j])for r in rows),
                max_gap=max(r['gaps'][j] for r in rows),
                max_when_same=max(r['gaps'][j] for r in rows if r['same'][j]),
                max_continuous=max(r['gaps'][j] for r in baseline)) for j,m in enumerate(MODES)}
    return out


def records():
    pages=sorted(HERE.glob('scores-????.json'))
    rows=[]
    for p in pages:
        need(p.name==f'scores-{len(rows):04d}.json','score page')
        rows.extend(read(p))
    return rows


def primitives(i):
    return read(HERE/f'primitives-{i-i%10:04d}.json')[i%10]


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ordinal',type=int,default=0)
    ap.add_argument('--complete',action='store_true',help='repeat both searches on this geometry')
    opt=ap.parse_args()
    rows=records()
    q=summarize(rows,read(HERE/'continuous.json'),read(HERE.parent/'models/vectors.json'))
    need(q==read(HERE/'summary.json'),'summary')
    need(0<=opt.ordinal<len(rows),'ordinal')
    control(rows[opt.ordinal],primitives(opt.ordinal),opt.complete,True)
    print(q['D'],q['paired'])

