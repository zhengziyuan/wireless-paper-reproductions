"""Rebuild numbered travel experiments independently or in 15-case blocks.

The starting two-layer controls are from the separate, free-motion study.
No saved joint score or phase is read during the search. The optional
comparison with the archive is performed only after generating a block.
"""
from pathlib import Path
import argparse
import json
from source import HERE, need, unique, extract
from solve_visits import design, read
from visit_review import inspect
from review_more import load_all,audit
from alternatives import extra


def encode(rows):
    return (json.dumps(rows,separators=(',',':'),allow_nan=False)+'\n').encode('utf8')


def replay(lo,hi,ref):
    need(0<=lo<hi<=705 and lo%15==hi%15==0,'use whole 15-case blocks')
    geometries=unique()
    for start in range(lo,hi,15):
        rows=[]
        for code in list(geometries)[start:start+15]:
            item=geometries[code]
            result=design(item,ref)
            inspect(item,result)
            rows.append(result)
        yield 'states/block-%03d.json'%start,encode(rows)


def verification(rows,inputs):
    for name,lift in [('projection',False),('expanded',True)]:
        data=list(extra(rows,lift=lift))
        scores=audit(rows,inputs,data)
        passed=sum(d['passed'] for v in scores.values() for d in v['current'])
        print(name,passed,'of',len(rows)*3)
        yield name+'.json',encode(data)


def publish(path,data,compare):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('xb')as stream:
        stream.write(data)
    if compare:
        need((HERE/path.relative_to(compare)).read_bytes()==data,'differs from archive: '+path.name)
    print('wrote',path.name)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    cli.add_argument('--start',type=int,default=0)
    cli.add_argument('--stop',type=int,default=705)
    cli.add_argument('--check',action='store_true',help='require identical bytes to the reference environment')
    cli.add_argument('--assemble',action='store_true',help='continue with 47 freshly generated blocks in folder/states')
    args=cli.parse_args()
    root=args.folder.resolve()
    need(HERE!=root,'use a different output directory')
    check=root if args.check else None
    refs=extract()
    need(refs==read(HERE/'first.json'),'first-layer source verification')
    if not args.assemble:
        for name,data in replay(args.start,args.stop,refs):
            publish(root/name,data,check)
        if args.start>0 or args.stop<705:
            raise SystemExit(0)
    rows,items=load_all(root/'states')
    for name,data in verification(rows,items):
        publish(root/name,data,check)
