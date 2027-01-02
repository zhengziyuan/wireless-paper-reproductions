"""Solve both angular studies using only reference incident geometry and waveforms."""
import argparse
import csv
import io
import json
from pathlib import Path
import brackets
from feasible import make,table,verify
from redesign import input_at,compute,read,need
from sector_report import test_design,group,as_csv,chart


def store(path,d):
    data=d if isinstance(d,str)else json.dumps(d,separators=(',',':'),allow_nan=False)+'\n'
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open('xb')as f:f.write(data.encode('utf8'))


def solve(out,first,stop):
    need(0<=first<stop<=600 and first%10==stop%10==0,'interval in full batches')
    for k in range(first,stop,10):
        name=out/'results'/f'rec-{k:03d}.json'
        cert=out/'certificates'/f'interval-{k:03d}.json'
        entries=[input_at(i)for i in range(k,k+10)]
        raw=[compute(v)for v in entries]
        strict=[make(p,e)for p,e in zip(raw,entries,strict=True)]
        verify(strict,len(raw),zip(raw,entries,strict=True))
        store(name,raw)
        store(cert,strict)
        print(k,max(z['strict_gap']for z in strict),flush=True)


def present(out):
    earlier=[]
    later=[]
    for k in range(0,600,10):
        earlier.extend(read(out/'results'/f'rec-{k:03d}.json'))
        later.extend(read(out/'certificates'/f'interval-{k:03d}.json'))
    need(len(earlier)==len(later)==600,'coverage')
    scores=[test_design(i,x,False)[0]for i,x in enumerate(earlier)]
    verify(later,len(earlier),((p,input_at(i))for i,p in enumerate(earlier)))
    summary=[group(scores[i:i+100])for i in range(0,600,100)]
    text=as_csv(scores)
    rows=list(csv.DictReader(io.StringIO(text)))
    products=dict(brackets.render(later,rows))
    products.update({'designs.csv':text,'policies.csv':as_csv(summary),'windows.svg':chart(summary),
                     'certificates/bounds.csv':table(later)})
    for k,s in products.items():store(out/k,s)
    return products


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('step',choices=('solve','present','all'))
    cli.add_argument('output',type=Path)
    cli.add_argument('--first',type=int,default=0)
    cli.add_argument('--stop',type=int,default=600)
    a=cli.parse_args()
    if a.step!='present':solve(a.output,a.first,a.stop)
    if a.step!='solve':print(*present(a.output))
