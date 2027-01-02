"""Separate continuations. All original states remain in their initial tables."""
from pathlib import Path
import json
import argparse
import time
import numpy as np
from aperture import HERE,SENSE,need,read,unpack
from comm_grid import load,parse,Downlink,SNR
from ensemble import LAWS,Echo,DB
from sense_grid import get,KINDS
from second_pass import tests,accelerate


def jobs(label,root=HERE,inputs=SENSE):
    if label=='ensemble':
        scene=read(inputs/'settings.json')['points'][0]
        for path in sorted((root/'ensemble').glob('batch-*.json')):
            for r in read(path):
                model=Echo(scene,LAWS[r['law']])
                yield r['first']//32,r['law'],r['winner'],model,r['phases'],r['peak'],DB
    elif label=='echo':
        for r in get(root/'echo'):
            for tag,z in r['designs'].items():
                if not z['certificate']['passed']:
                    x=np.angle(np.r_[unpack(z['phi']),unpack(z['theta'])])
                    yield r['index'],tag,z['selected'],Echo(r['scene'],KINDS[tag]),x,z['solution']['worst']/DB,DB
    elif label=='comm':
        no=0
        for group in ('fixed','users','splits','map','extra'):
            for code,z in load(group,root/'communications').items():
                if not z['certificate']['passed']:
                    model=Downlink(*parse(code))
                    x=np.angle(np.r_[unpack(z['phi']),unpack(z['theta'])])
                    unit=SNR/model.scale
                    yield no,code,z['selected'],model,x,z['score']/unit,unit
                no+=1
    else:raise ValueError(label)


def run(label,first,last,root=HERE,inputs=SENSE,timeout=float('inf')):
    t=time.perf_counter()
    check=tests()
    new=[]
    stop=last
    for j,law,seed,model,x,y,scale in jobs(label,root,inputs):
        if j<first or j>=last:continue
        if new and j!=new[-1]['index'] and time.perf_counter()-t>timeout:
            stop=j
            break
        r=accelerate(model,x)
        need(abs(y-r['first'])<1.e-8,'start value')
        model.response(*model.angles(np.asarray(r['x'])))
        setting=dict(first=model.first,second=model.second,users=model.k)
        if isinstance(model,Echo):
            setting.update(scene=model.scene,coefficient=model.eta)
        r['terminal']=r.pop('end')
        new.append(dict(index=j,law=law,seed=seed,before=scale*y,after=scale*r['terminal'],setting=setting,**r))
    if label=='ensemble':
        need(len(new)==2*(stop-first) and all(q['index']==first+i//2 for i,q in enumerate(new)),'pair order')
    return dict(group=label,first=first,stop=stop,data=new,check=check,seconds=time.perf_counter()-t)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('group',choices=('ensemble','echo','comm'))
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--last',type=int)
    p.add_argument('--save',type=Path)
    a=p.parse_args()
    high={'ensemble':188,'echo':150,'comm':930}
    q=run(a.group,a.first,a.last or high[a.group])
    for v in q['data']:
        print(v['index'],v['law'],v['seed'],v['before'],v['after'],v['reason'])
    if a.save:
        with a.save.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
