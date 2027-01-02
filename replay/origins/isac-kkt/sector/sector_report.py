"""Recheck every service floor and finite-quadrature bound, then regenerate the comparison."""
import argparse
import csv
import io
import json
from pathlib import Path
import numpy as np
from solid import HERE, ORDERS, LABELS, IDS, need, Moments, port, vector, hermitian, NOISE
from redesign import read, input_at, extract, index, PASS
from covariance import lower_bound, policies, slack
from drawing import Chart, INK, SLATE, LIGHT, BLUE, TEAL, ORANGE, nice


def near(x,y,tol=1.e-7,reason='values'):
    a, b = np.asarray(x),np.asarray(y)
    need(a.shape == b.shape and np.all(np.isfinite(a)) and np.all(np.isfinite(b)) and
         np.all(abs(a-b) <= tol*np.maximum(1.,abs(a))), reason)


def test_basis():
    z = np.arange(48, dtype=float).reshape(3,16)/50.
    need(np.max(abs(vector(hermitian(z))-z))<1.e-12,'isometry')
    f = z[:, :4] + 1j*z[:, 4:8]
    near(port(f)@z[2],np.sum((f.conj()@hermitian(z)[2])*f,axis=1).real,1.e-12,'port response')


def reference_data():
    source = np.loadtxt(HERE.parent/'selection.csv',delimiter=',',skiprows=1,dtype=int)
    tables = list(csv.DictReader((HERE.parent/'settings.csv').read_text('utf8').splitlines()))
    for m in IDS:
        need(int(tables[m]['id'])==m and source[m,0]==m,'selected mode')
        rows = read(HERE/'reference'/f'mode-{m}.json')
        need([s['source'] for s in rows]==list(source[m,1:]),'selected sources')
        near(np.mean([v['metrics']for v in rows],axis=0),
             [float(tables[m][k])for k in ('rate','nmse')],1.e-7,'same reference cohort')


def test_design(j, r, deep):
    m,i = index(j)
    need(r['id']==m and r['seed']==i,'per-draw key')
    entry=input_at(j)
    obj=extract(entry)
    high=Moments(**r['moments'])
    low=Moments(**r['secondary'])
    if deep or i==1:
        repeat=obj.moments(ORDERS[1])
        for name in ('gram','focus','total'):
            near(getattr(high,name),getattr(repeat,name),1.e-8,'field moments')
    W=(np.array(r['design'][0])+1j*np.asarray(r['design'][1])).reshape(4,6)
    choices=r['trials']
    need(0 < len(choices) <= 3 and -1<=r['chosen']<len(choices),'choice')
    if r['chosen']==-1:
        near(obj.original,W,1.e-10,'original retained')
    margins=slack(obj,W)
    need(min(margins)>=-PASS-1.e-10,'normalized service floors')
    prev,cur=obj.entry,obj.evaluate(W)
    for k in prev:
        near(prev[k],r['before'][k]);near(cur[k],r['after'][k])
    v,w=[high.evaluate(a) for a in (obj.original,W)]
    for name in v:
        near(v[name],r['start'][name]);near(w[name],r['result'][name])
    coarse=[low.evaluate(a)['error'] for a in (obj.original,W)]
    near(coarse,r['coarse'])
    bounds=[]
    for t in choices:
        need(t['names']==policies(obj)[1],'inequalities')
        if t['solver'] in ('ZeroFocus','SmallFocus'):
            need(np.linalg.norm(high.focus) <= 1.e-16 and not t['steps'],'vanishing focus')
            if t['solver']=='ZeroFocus':
                need(not np.any(high.focus) and w['error']==1. and w['scale']==0.,'blind windows')
            near(obj.original,W,1.e-10,'unchanged beam in blind case')
        b=lower_bound(obj,high,t['proxy'],t['multipliers'])
        for name in b:
            near(b[name],t[name])
        bounds.append(b['lower'])
    a=choices[int(np.argmax(bounds))]
    dual2=lower_bound(obj,low,a['proxy'],a['multipliers'])
    for name in dual2:
        near(dual2[name],r['low_bound'][name])
    optimum=max(bounds)
    gap=w['error']-optimum
    near(gap,r['gap']);near(optimum,r['lower'])
    need(gap>=-1.e-6 and w['error']<=v['error']+1.e-9,'new and lower bound')
    if r['chosen']>=0:
        chosen=choices[r['chosen']]
        near(chosen['error'],w['error'])
        near(chosen['minimum'],min(margins))
    stats=dict(id=m,mode=LABELS[m-42],seed=i,source=entry['source'],chosen=r['chosen'],
               original_rate=prev['rate'],new_rate=cur['rate'],rate_gain=cur['rate']-prev['rate'],
               original_grid=prev['nmse'],new_grid=cur['nmse'],
               old_band=v['error'],new_band=w['error'],nmse_reduction=v['error']-w['error'],
               measure_change=v['error']-prev['nmse'],lower=optimum,gap=gap,
               coarse_original=coarse[0],coarse_new=coarse[1],coarse_bound=dual2['lower'],
               shift=max(abs(coarse[0]-v['error']),abs(coarse[1]-w['error'])),
               sinr_margin=min(margins[:2]),power_margin=min(margins[2:]),
               status=choices[r['chosen']]['solver'] if r['chosen']>=0 else 'incumbent',
               attempts=len(choices),steps=sum(t['steps'] for t in choices))
    return stats, [v['error'],w['error'],v['scale'],w['scale']]


def group(data):
    t=dict(mode=data[0]['mode'],count=len(data))
    need(len(data)==100 and len({v['id'] for v in data})==1,'one hundred paired channels')
    for key in ('original_rate','new_rate','rate_gain','original_grid','new_grid',
                'old_band','new_band','nmse_reduction','measure_change','lower','gap'):
        d=np.array([r[key] for r in data])
        t[key]=float(d.mean())
        t[key+'_se']=float(d.std(ddof=1)/10)
    t.update(improved=sum(r['nmse_reduction']>1.e-6 for r in data),
             discrete_loss=sum(r['new_grid']-r['original_grid']>1.e-6 for r in data),
             close=sum(r['gap']<=1.e-5 for r in data),max_gap=max(r['gap']for r in data),
             max_shift=max(r['shift']for r in data),retained=sum(r['chosen']<0 for r in data),
             margin=min(min(r['sinr_margin'],r['power_margin'])for r in data))
    return t


def chart(data):
    c=Chart(1270,724,'ISAC    /    Sensing across the angular windows',
           '30 dBm   ·   b = 2   ·   100 paired channels per configuration   ·   The redesign keeps both user SINRs and both illumination floors')
    x1,x2,width=270,807,401
    c.label(34,137,'BS   /   RIS',16,INK,bold=True)
    c.label(x1,119,'Same precoder, different measures',18,INK,bold=True)
    c.label(x2,119,'Solid-angle NMSE reduction',18,INK,bold=True)
    def dot(x,y,color):
        c.data.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5" fill="{color}"/>')
    for x,col,name in [(x1+5,BLUE,'Grid'),(x1+103,ORANGE,'Angular band'),(x2+5,TEAL,'Redesigned beam     ± 1.96 SE')]:
        dot(x,149,col)
        c.label(x+13,154,name,14,col,bold=True)
    bound=max(1.e-5,max(d['nmse_reduction']+2.*d['nmse_reduction_se'] for d in data))
    ticks=nice([0.,bound],5)
    def u(q):return x1+q*width
    def v(q):return x2+width*(q-ticks[0])/(ticks[-1]-ticks[0])
    for left,scale,marks in ((x1,u,np.arange(6)*.2),(x2,v,ticks)):
        for a in marks:
            c.path([(scale(a),182),(scale(a),573)])
            c.label(scale(a),599,f'{a:.4g}',14,SLATE,'middle')
    for j,d in enumerate(data):
        y=203+j*69
        label=d['mode'].replace('+','  /  ').replace('None','absent').replace('Rot','rotates').replace('Fix','fixed')
        c.label(34,y+5,label,16,INK,bold=True)
        p,q=d['original_grid'],d['old_band']
        c.path([(u(p),y),(u(q),y)],SLATE,1.8)
        dot(u(p),y,BLUE);dot(u(q),y,ORANGE)
        c.label(u(p),y-12,f'{p:.3f}',13,BLUE,'middle')
        c.label(u(q),y+23,f'{q:.3f}',13,ORANGE,'middle')
        a=d['nmse_reduction']; e=1.96*d['nmse_reduction_se']
        l,r=v(a-e),v(a+e)
        c.path([(l,y),(r,y)],TEAL,2.4)
        for x in (l,r):
            c.path([(x,y-6),(x,y+6)],TEAL,1.7)
        dot(v(a),y,TEAL)
        c.label(v(a),y-12,f'{a:.5f}',13,TEAL,'middle',True)
    c.path([(31,630),(1239,630)])
    c.label(34,661,'Left     Lower error is better. The fitted scale is determined separately for each measure. Both use the same physical target windows.',15)
    c.label(34,691,'Right   The new precoder changes neither angle nor surface phase. Error bars summarize paired changes across the 100 channels.',15,SLATE)
    return c.end()


def as_csv(d):
    buf=io.StringIO()
    w=csv.DictWriter(buf,fieldnames=list(d[0]),lineterminator='\n')
    w.writeheader();w.writerows(d)
    return buf.getvalue()


def products(deep=False):
    test_basis()
    reference_data()
    data=[]; stats=[]; moments=[]
    for lo in range(0,600,10):
        entries=read(HERE/'results'/f'rec-{lo:03d}.json')
        need(len(entries)==10,'ten physical states')
        for j,v in enumerate(entries,lo):
            row,g=test_design(j,v,deep)
            data.append(row);moments.append(g)
        if len(data)%100==0:
            stats.append(group(data[-100:]))
    current=0; error=np.zeros(8)
    for f in sorted((HERE/'native').glob('native-*.json')):
        q=read(f)
        need(q['first']==current and current<q['stop']<=600 and
             q['designs']==q['integrated']==2*(q['stop']-current),'MATLAB coverage')
        near(q['moments'],moments[current:q['stop']],1.e-7,'direct integration')
        error=np.maximum(error,q['errors'])
        current=q['stop']
    need(current==600 and max(error)<=1.e-7,'MATLAB checked all entries')
    return dict(table=as_csv(data),summary=as_csv(stats),fig=chart(stats),native=error.tolist())


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--deep',action='store_true',help='recompute the high-order moments for all 600 designs')
    result=products(cli.parse_args().deep)
    need((HERE/'windows.svg').read_text('utf8')==result['fig'],'chart')
    for key,name in (('table','designs'),('summary','policies')):
        first=csv.DictReader(io.StringIO(result[key]))
        second=csv.DictReader((HERE/(name+'.csv')).read_text('utf8').splitlines())
        for x,y in zip(first,second,strict=True):
            need(x.keys()==y.keys(),'columns')
            for k in x:
                if x[k]!=y[k]:near(float(x[k]),float(y[k]),1.e-7,'table comparison')
    print('Verified 600 beam pairs in the 30 dBm solid-angle study.', result['native'])
