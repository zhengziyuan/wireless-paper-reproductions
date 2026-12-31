"""Compare physical inputs, figure-derived totals and numerical histories."""
from pathlib import Path
from collections import Counter,defaultdict
from statistics import fmean
import math
import csv
import io
import json

HERE=Path(__file__).resolve().parent


def need(z,what):
    if not z:raise ValueError(what)


def read(p):
    return json.loads(p.read_bytes())


def layout_stats(v,u):
    users=v['pos_user'][-u:]
    d=[math.dist(x,y)for i,x in enumerate(users)for y in users[:i]]
    w=[math.dist(x,v['pos_RIS'][0])for x in users]
    return dict(near=min(w),far=max(w),separation=[min(d),max(d)] if d else None)


def count(q):
    items=q['records']
    need(len(items)==174 and [r['id']for r in items]==[f'H{i:03d}'for i in range(1,175)],'archive order')
    need(len(q['layouts'])==20,'geometry count')
    methods=defaultdict(Counter)
    signals=Counter()
    for r in items:
        t=r['parameters']
        need(t['N']==t['J']==16==t['K']+t['U']and t['M']in (20,25),'dimensions')
        need(t['P_T']==25 and t['B_u']==5.e8 and t['G_R']==1.e6 and t['protected']==2 and
             t['initial']==.001 and t['ground']==t['k_r']==1,'source constant')
        need(t['k']==t['K'] and t['satellite']>0 and 0<=r['layout']<20,'loop index and fading')
        need(max(r['geometry'])<1.e-7 and max(r['satellite_error'],r['ground_error'],r['attenuation_error'])<1.e-10,
             'numerical channel reconstruction')
        need(max(r['native_gaps'])<1.e-8,'MATLAB replay')
        b=r['beam']
        need(b['phase_error']<1.e-7 and b['channel_error']<1.e-7,'saved phase and channel')
        signals[b['status']]+=1
        if b['status']!='no_numeric_beam':
            need(b['physical']==(b['margin']>=-1.e-5 and b['power']<=25+1.e-5),'physical test')
            need((b['status']=='linked')==(b['gap']<1.e-7),'last row linkage')
        signals['unfinished']+=r['in_progress']
        need(r['loop']==r['history']['AO']['shape'][0]+int(r['in_progress']),'completed rows')
        for name,d in r['samples'].items():
            v=d['unique'];n=v['n']
            need(0<=n<=d['size'] and v['square']*n>=v['total']**2-1.e-6,'trajectory statistics')
            need(n or v['total']==v['square']==0,'duplicate group')
            methods[name].update(raw=d['size'],distinct=n)
            if name.startswith('AO'):
                methods[name].update(small_final_change=d['last_pairs'],decreasing_steps=d['declining_steps'])
    return dict(beams=dict(signals),methods={k:dict(z)for k,z in methods.items()},
                sources=sum(v['visits']for v in items),files=len(items),
                worst=list(map(max,zip(*(v['native_gaps']for v in items),strict=True))))


def pooled(q):
    stats=defaultdict(list)
    for r in q['records']:
        t=r['parameters']
        for m,s in r['samples'].items():
            stats[(r['layout'],t['satellite'],t['cas_PL'],m)].append((r,s))
    out=[]
    for (i,ratio,gain,method),series in sorted(stats.items()):
        p=series[0][0]['parameters']
        uid=int(p['U'])
        n=sum(y['unique']['n']for r,y in series)
        raw=sum(y['size']for r,y in series)
        total=math.fsum(y['unique']['total']for r,y in series)
        sq=math.fsum(y['unique']['square']for r,y in series)
        need(n>1 and all(r['parameters']['U']==uid for r,y in series),'panel population')
        out.append(dict(layout=i,U=uid,M=int(p['M']),coefficient=gain,ratio=ratio,db=10*math.log10(ratio),
             method=method,n=n,raw=raw,mean=total/n,
             deviation=math.sqrt(max(0.,(sq-total*total/n)/(n-1))),
             all_mean=math.fsum(y['total']for r,y in series)/raw,
             **layout_stats(q['layouts'][i],uid)))
    return out


def channel_rows(q,refs,series):
    z=pooled(q)
    out=[]
    for key,panel,ratio in [('wide','4a',15),('close','4b',99)]:
        src=refs[panel]
        curves=series[key]
        need(len(curves)==3 and all(x==src['x']for x,y in curves),'historical abscissa')
        for u in range(1,7):
            for name,j in [('NoRIS20',0),('RandRIS20',1),('AO20',2),('AO100',4)]:
                [v]=[r for r in z if r['U']==u and r['M']==25 and r['ratio']==ratio and r['method']==name]
                paper=src['values'][j][u-1];eps=src['four_pixel_increment']
                point=curves[j][1][u-1]/3 if j<3 else None
                out.append(dict(**v,panel=panel,paper=paper,allowed=eps,trace=point,
                                trace_match=abs(point-paper)<=eps if point is not None else None,
                                within=abs(v['mean']-paper)<=eps))
    return out,z



def check_figure(q,refs,figs):
    v=count(q)
    compare,points=channel_rows(q,refs,figs)
    need(sum(z['trace'] is not None for z in compare)==36 and len(compare)==48,'four series with numerical records')
    for name in ['wide','close']:
        need(len(figs[name])==3,'three series per saved plot')
    need(len(figs['early'])==9 and len(figs['trial'])==3,'older exports')
    v.update(points=points,comparison=compare,trace_matches=sum(z['trace_match']is True for z in compare),
             numeric_matches=sum(z['within']for z in compare))
    return v


def table(points):
    f=io.StringIO()
    fields=['layout','U','M','ratio','db','coefficient','method','raw','n','mean','deviation','all_mean','near','far']
    w=csv.writer(f,lineterminator='\n')
    w.writerow(fields)
    for v in points:w.writerow([v[k]for k in fields])
    return f.getvalue()


def main():
    chapter=HERE.parents[1]/'strict/validation/hotspot-instantaneous-20261229'
    q=check_figure(read(HERE/'instant-inputs.json'),read(chapter/'reference.json')['readings'],read(HERE/'lines.json'))
    from evidence import compare
    record=read(HERE/'instant.json')
    compare(q,record,'summary replay')
    need(table(record['points'])==(HERE/'instant.csv').read_text('utf-8'),'aggregates')
    print(q['files'],'distinct MAT files,',q['beams']['linked'],'independently linked beams')
    return q

if __name__=='__main__':main()

