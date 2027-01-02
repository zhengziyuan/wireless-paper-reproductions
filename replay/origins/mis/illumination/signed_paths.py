"""Recompute the per-target RIS controls for three illumination conventions."""
from pathlib import Path
import argparse
import json
import sys
from itertools import product

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT))
from independent_ris import (np,need,math,read,unpack,pack,SENSE,DECLARED,
           RECOVERED,targets,response,level,grid,verify,score,oracle,local)

GAINS={'archived':RECOVERED,'declared':DECLARED}
SIGNS={-1:'path',0:'normal',1:'program'}


def slots(base,incidence,gain):
    if base:
        return [read(base/(gain+'-'+SIGNS[incidence]+'-%02d.json'%j))for j in range(12)]
    if incidence<0:
        return [read(HERE/'stops'/(gain+'-%02d.json'%j))for j in range(12)]
    return read(ROOT/(('ris-' if gain=='archived' else 'pulse-')+
                         ('normal.json' if incidence==0 else 'records.json')))


def indexed(config=SENSE):
    settings=read(config/'settings.json')
    layouts=[(f,i,k,settings['points'][k])for f,i,k in settings['lookup']if f in (15,16)]
    need([(f,i)for f,i,_,_ in layouts]==list(product((15,16),range(6))),'12 settings')
    return layouts


def controls(base=None,config=SENSE):
    meta=indexed(config)
    for gain,ref in GAINS.items():
        for sign in SIGNS:
            data=slots(base,sign,gain)
            verify(data,config,ref)
            for t,(f,j,k,scene)in zip(data,meta,strict=True):
                need((t['figure'],t['point'],t['index'],t['incidence'])==
                    (f,j,k,sign),'profile mapping')
                A=response(scene,sign)
                p=level(scene,ref)
                need(len(t['values'])==3*len(A),'all targets and alphabets')
                for v in t['values']:
                    i=v['target']
                    R=np.vstack((A[i],np.delete(A,i,axis=0)))
                    yield (gain,sign,f,j,i,v['bits']),R,p,v


def dump(p,obj):
    with p.open('x',encoding='utf8',newline='\n') as f:
        json.dump(obj,f,separators=(',',':'),allow_nan=False)
        f.write('\n')


def generate(folder,config=SENSE,*,check=False):
    folder.mkdir(parents=True)
    for gain,ref in GAINS.items():
        for sign in SIGNS:
            data=grid(config,sign,ref)
            verify(data,config,ref)
            for j,record in enumerate(data):
                dump(folder/(gain+'-'+SIGNS[sign]+'-%02d.json'%j),record)
            if check:
                need(data==slots(None,sign,gain),'reference controls')
            print(gain,SIGNS[sign],sum(len(z['values'])for z in data),'controls')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--make',type=Path,help='unused directory to solve all 810 target controls')
    cli.add_argument('--check',action='store_true',help='require exact control identity after --make')
    args=cli.parse_args()
    if args.make:
        generate(args.make,check=args.check)
    print(sum(1 for _ in controls(args.make)),'verified target controls')
