"""Figures 11 and 12 with the same phase search opportunities.

Use only source algorithms that exist for both satellite arrays. For each
of their matching twelve budgets, build five angle arrays from the same
prescribed phase and price protocols. Reprice all 60, refine the winner
for each target and method, then reprice all 84. Both groups use the
same maximum attempts. No historical curve or full-library winner is read.
"""
from pathlib import Path
import json
import argparse

from transfer import (HERE,AP,FAST,STEPS,bank,same,channels,need,np,Prices,
                      proposals,input_rows,screen,local,maximum)
from verify_exact import decode,Channel,fields,finite

METHODS=(AP,FAST)
TARGET=HERE/'matched'
SAFETY=1.-1.e-7


def layouts(cfgs):
    """Group by the entire physical key, including unfurled antenna shape."""
    groups={}
    for key,c in cfgs.items():
        if c.cells==25 and c.ground_db==10 and c.leo_db in (0,20) and (
                 c.single or c.power==50.):
            groups.setdefault(same(c),[]).append(key)
    runs=list(groups.values())
    need(len(runs)==10 and sum(not cfgs[row[0]].single for row in runs)==2,'architectures')
    for row in runs:
        row.sort(key=lambda k:cfgs[k].limit)
        need(len(row)==12 and all(abs(cfgs[k].limit-.01*j)<1.e-12
                                for j,k in enumerate(row,1)),'budget grid')
        need(all(cfgs[k].counts[0]*cfgs[k].counts[2]==48 and
                 cfgs[k].counts[0]*cfgs[k].power==150. for k in row),'matched physical budget')
    return runs


def explicit(cfg,name,r):
    raw,_=fields(cfg,'sphere')
    original=[Channel(cfg,d,raw)for d in (False,True)]
    corr,_=finite(cfg)
    a,b,p,g=decode(r,{name:r},name,cfg,original,corr)
    err=max(maximum(a-r['sinr']),abs(min(a)-r['value']),abs(b-r['upper']),
            maximum(p-r['power']),abs(g-r['gt']))
    need(err<1.e-6 and max(p)<=cfg.power+1.e-7 and g<=cfg.limit+1.e-8
         and min(a)>0 and -1.e-8<=(b-min(a))/max(1.,b)<=2.1e-7,'matched physical endpoint')
    return float(err)


def clean(result):
    """Retain source, attained lower bound and price upper bound for each command."""
    return [r[3:]for r in result]


def full_group(index,cfgs,sources):
    row=layouts(cfgs)[index]
    options=[(label,phi) for label,phi in proposals(cfgs,row[0],sources)if label[2] in METHODS]
    need(len(options)==60,'shared first-round size')
    new=[]
    points=[]
    audit=Prices()
    trajectory={}
    with audit.installed():
        for key in row:
            ch,*_=channels(cfgs[key])
            audit.case=key
            for name in METHODS:
                winner,source,stages=screen(ch,name,options)
                p,steps=local(winner,STEPS)
                out=p.final()
                agreement=explicit(cfgs[key],name,out)
                new.append((('local',key,name),np.exp(1j*np.asarray(out['angles']))))
                trajectory[key,name]=dict(first=clean(stages),start=list(source),
                                             steps=steps,endpoint=out,replay=agreement)
        choices=options+new
        for key in row:
            ch,*_=channels(cfgs[key])
            audit.case=key
            for name in METHODS:
                p,source,stages=screen(ch,name,choices)
                out=p.final()
                trace=trajectory[key,name]
                results=clean(stages)
                upper=max(v[1]for v in results)
                need(trace['first']==results[:60] and len(results)==84,'identical first offers')
                need(out['value']>=trace['endpoint']['value']-2.e-7*max(1.,upper),'local incumbent')
                points.append(dict(case=key,method=name,design=trace,final=results[60:],
                    chosen=list(source),endpoint=out,upper=upper,replay=explicit(cfgs[key],name,out)))
    return dict(id=index,settings=[cfgs[k].fields()for k in row],cases=row,labels=[list(a)for a,_ in choices],
                attempts=STEPS,points=points,prices=audit.stats())


def run(first,stop,folder=HERE):
    cfgs=bank()
    need(0<=first<stop<=10,'range')
    # The linked first-phase and three-start builds also contain MR-S
    # outputs. Never include them as sources for this comparison.
    inputs=input_rows('joint',folder)
    need(tuple(inputs)==('finite','main','first'),'independent inputs')
    for i in range(first,stop):
        yield full_group(i,cfgs,inputs)


def read(path):
    return json.loads(path.read_bytes())


def groups(path=TARGET):
    return [read(path/f'family-{i:02d}.json')for i in range(10)]


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('target',type=Path)
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--stop',type=int,default=10)
    parser.add_argument('--inputs',type=Path,default=HERE,help='pool directory holding first/states')
    args=parser.parse_args()
    args.target.mkdir(exist_ok=True,parents=True)
    for group in run(args.first,args.stop,args.inputs):
        path=args.target/f"family-{group['id']:02d}.json"
        with path.open('x',encoding='utf8')as f:
            json.dump(group,f,separators=(',',':'),allow_nan=False)
        print(path,group['prices'])
