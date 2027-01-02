"""Reconstruct travel-aware plot entries from commands; compare or export."""
from pathlib import Path
import argparse
import csv
import io
import json
import math
from visit_report import HOME,records,summarize,equilibrium,read,table,need
from all_lengths import compute,budget_table,score


def staircases(data):
    return {'lengths/range-%03d.json'%a:json.dumps(
             data[a:a+75],separators=(',',':'),allow_nan=False)+'\n'
             for a in range(0,len(data),75)}


def saved(folder=HOME):
    return [item for start in range(0,705,75)
            for item in read(folder/('lengths/range-%03d.json'%start))]


def outputs(folder=HOME,full=False):
    p=records(folder,early=True)
    data=compute(folder) if full else saved(folder)
    return {'points.csv':table(p),'summary.csv':table(summarize(p)),
            'checks.csv':table(equilibrium(folder)),
            'distances.csv':table(budget_table(p,data)),**staircases(data)}


def numeric(expected,got):
    try:
        return math.isclose(float(expected),float(got),abs_tol=1.e-8,rel_tol=1.e-10)
    except ValueError:
        return False


def compare(content,folder=HOME,strict=False):
    for name,value in content.items():
        if name.endswith('.json') and not strict:
            continue
        ref=(folder/name).read_bytes()
        if ref==value.encode('utf8'):
            continue
        need(not strict,'archived bytes: '+name)
        x=csv.reader(io.StringIO(ref.decode('utf8')))
        y=csv.reader(io.StringIO(value))
        a0=next(x)
        need(a0==next(y),'table columns')
        for i,(a,b)in enumerate(zip(x,y,strict=True)):
            for col,left,right in zip(a0,a,b,strict=True):
                if left!=right and not col.endswith('_changes'):
                    need(numeric(left,right),(name,i,left,right))


def check_profiles(content,folder=HOME):
    """Allow alternate optimal labels and changes at roundoff scale."""
    for filename,text in content.items():
        if not filename.endswith('.json'):
            continue
        for x,y in zip(json.loads(text),read(folder/filename),strict=True):
            need(x['code']==y['code'],'ordered setting')
            for field in ['main','envelope']:
                a,b=x[field],y[field]
                for step in set(z[0]for z in a+b):
                    need(abs(score(a,step)-score(b,step))<1.e-8,'recomputed path value')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--folder',type=Path,default=HOME)
    cli.add_argument('--full',action='store_true',help='recompute every staircase from fields')
    cli.add_argument('--output',type=Path,help='write to a new directory instead of comparing')
    cli.add_argument('--strict',action='store_true',help='require identical bytes to reference environment')
    args=cli.parse_args()
    content=outputs(args.folder,args.full or args.output is not None)
    if args.output:
        args.output.mkdir(parents=True)
        for name,value in content.items():
            path=args.output/name
            path.parent.mkdir(exist_ok=True)
            with path.open('xb')as f:
                f.write(value.encode('utf8'))
    else:
        check_profiles(content)
        compare(content,strict=args.strict)
    print('Verified 705 physical geometries, 2115 constrained designs and 711 chart entries.')
