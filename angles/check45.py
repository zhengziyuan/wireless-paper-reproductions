"""Verify scores, assignments, angular checks and chart coordinates without a solver."""
import argparse
import csv
import json
import math
from pathlib import Path
from xml.etree import ElementTree as ET

METHODS={'AP':'AP-AO','MR-S':'MR-S-TS','MR-TTS':'MR-TTS-TS'}


def require(ok,why):
    if not ok:
        raise ValueError(why)


def near(x,y,tol=1e-13):
    require(abs(float(x)-float(y))<=tol,'inconsistent numbers')


def physical(p,cap,ap):
    require(len(p['power'])==3 and min(p['power'])>=0 and max(p['power'])<=50+1e-7,'power')
    require(0<=p['gt']<=cap+1e-8,'interference')
    require(len(p['sinr'])==len(p['angles'])==6 and min(p['sinr'])>0,'configuration')
    require(all(len(v)==25 and all(-math.pi<=a<=math.pi for a in v) for v in p['angles']),'angles')
    near(min(p['sinr']),p['value'])
    near(p['gap'],(p['upper']-p['value'])/max(1.,p['upper']),1e-12)
    require(-1e-9<=p['gap']<=2e-7 and p['dense_error']<1e-6,'fixed phase replay')
    require(p['balanced']==(p['gradient_inf']<=5e-8 and
                            (not ap or p['ap_max_block']<=5e-6)),'stopping rule')


def check_svg(svg,series,f):
    root=ET.fromstring(svg)
    ns='{http://www.w3.org/2000/svg}'
    curves={a.get('id'):a for a in root.iter(ns+'polyline')}
    require(set(curves)==set(METHODS)|{'difference'},'curves')
    labels=list(root.iter(ns+'text'))
    def ticks(key,value):
        return [t for t in labels if abs(float(t.get(key))-value)<1e-5]
    x=ticks('y',505)
    x2=ticks('y',731)
    require(len(x)==len(x2)==12,'tick count')
    for i,(a,b) in enumerate(zip(x,x2)):
        near(a.text,(i+1)/100)
        near(a.text,b.text)
        near(a.get('x'),b.get('x'))
        near(a.get('x'),88+59*i)
    y=ticks('x',71)
    stop=8 if f==4 else 5
    require(len(y)==stop+5,'y ticks')
    def read(t):return float(t.text.replace('−','-'))
    def scale(seq):
        base=float(seq[0].get('y'))-5
        slope=(read(seq[-1])-read(seq[0]))/(float(seq[-1].get('y'))-5-base)
        for tick in seq:
            near(read(tick),read(seq[0])+(float(tick.get('y'))-5-base)*slope,1e-5)
        return lambda pixel:read(seq[0])+(pixel-base)*slope
    score,diff=scale(y[:stop]),scale(y[stop:])
    for name,line in curves.items():
        pts=line.attrib['points'].split()
        require(len(pts)==12,'vertices')
        for i,pt in enumerate(pts):
            a,b=map(float,pt.split(','))
            near(a,x[i].get('x'))
            if name=='difference':
                near(diff(b),series['MR-S'][i]-series['MR-TTS'][i],1e-7)
            else:
                near(score(b),series[name][i],3e-7)
    return 48


def verify(folder):
    read=lambda path:json.loads(path.read_bytes())
    meta=read(folder/'run.json')
    require(meta['source']=='geometry' and not meta['forbidden_opens'],'source')
    with (folder/'scores.csv').open(encoding='utf8',newline='') as f:
        table=list(csv.DictReader(f))
    keys={(name,method) for name in meta['cases'] for method in METHODS}
    require(len(keys)==len(table)==meta['rows'] and len(keys) in (3,36,72),'coverage')
    require({(r['case'],r['method']) for r in table}==keys,'row identity')
    stats=dict(initial_pass=0,final_pass=0,rows=len(table),charts=0,points=0,
               max_change=0.,max_component=0.,max_block=0.,mr_negative=0)
    for r in table:
        tag,method=r['case'],r['method']
        f=int(r['figure'])
        m=METHODS[method]
        index=int(tag[1:])
        require(f in (4,5) and tag.startswith('M') and 0<=index-35-20*(f-4)<=11,'case')
        cap=(index-34-20*(f-4))/100
        near(r['cap'],cap)
        d=read(folder/'records'/(tag+'-'+m+'.json'))
        require(d['case']==tag and d['method']==m and f==d['figure'] and
                d['settings']==dict(limit=cap,leo_db=20 if f==4 else 0,ground_db=10,
                                   power=50,signed=True,single=0,cells=25),'settings')
        a=d['paths']['follow_up']
        prior,now=a['start'],a['end']
        ap=method=='AP'
        for p,user,score,gt,w,passed in [(prior,'prior_user_','refined','prior_interference',
                                         'prior_power_max_W','angle_pass'),
                                        (now,'after_user_','follow_up','gt_after','max_W_after','follow_pass')]:
            physical(p,cap,ap)
            near(r[score],p['value'])
            near(r[gt],p['gt'])
            near(r[w],max(p['power']))
            require(int(r[passed])==int(p['balanced']),'pass flag')
            for k,v in enumerate(p['sinr'],1):
                near(r[user+str(k)],v)
        near(r['change'],now['value']-prior['value'])
        near(r['gradient_before'],prior['gradient_inf'])
        near(r['gradient_after'],now['gradient_inf'])
        near(r['gap'],now['gap'])
        g=d['selected_gradient']
        require(len(g)==6 and all(len(x)==25 for x in g),'derivative count')
        near(max(abs(q) for line in g for q in line),now['gradient_inf'])
        stats['initial_pass']+=int(prior['balanced'])
        stats['final_pass']+=int(now['balanced'])
        stats['max_change']=max(stats['max_change'],abs(float(r['change'])))
        stats['max_component']=max(stats['max_component'],now['gradient_inf'])
        if ap:
            near(r['block_before'],prior['ap_max_block'])
            near(r['block_after'],now['ap_max_block'])
            stats['max_block']=max(stats['max_block'],now['ap_max_block'])
        else:
            check=d['checks']['final_check']
            if 'error' not in check:
                near(r['largest_MR_eigenvalue'],check['largest_eigenvalue'])
                near(r['difference_check'],check['hv_error'])
                require(check['negative']==(check['largest_eigenvalue'] < -check['uncertainty']),
                        'curvature sign')
                stats['mr_negative']+=int(check['negative'])
    require((stats['initial_pass'],stats['final_pass'])==
            (meta['angle_checks'],meta['follow_pass']),'pass counts')
    for f in {int(r['figure']) for r in table}:
        rows=[r for r in table if int(r['figure'])==f]
        if len(rows)==3:
            continue
        rows.sort(key=lambda r:float(r['cap']))
        series={k:[float(r['follow_up'])for r in rows if r['method']==k] for k in METHODS}
        stats['points']+=check_svg((folder/f'figure-{f}.svg').read_bytes(),series,f)
        stats['charts']+=1
    return stats


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    print(json.dumps(verify(cli.parse_args().folder),indent=2))
