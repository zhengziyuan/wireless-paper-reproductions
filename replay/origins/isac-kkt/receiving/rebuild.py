"""Repeat local optimization and the first cross-setting comparison.

Start from the saved incoming complex designs. The separate regeneration
instructions describe how to solve the preceding stages from the inputs.
Use --first and --stop to split the 46 groups. After completing them, use
--present on the same target directory. No old transfer result is read.
"""
from pathlib import Path
import argparse
from scope import HERE,read,write,need
from retune import solve_files
import review_reception as audit
import transfer as promote
import report_receive as rr


def save(base,items):
    base.mkdir(parents=True,exist_ok=True)
    for file,data in items.items():
        if file.endswith('.json'):
            write(base/file,data)
        else:
            path=(base/'charts'/file) if file.endswith('.svg') else (base/file)
            path.parent.mkdir(parents=True,exist_ok=True)
            with path.open('xb')as out:out.write(data.encode('utf8'))


def solve(root,first,stop):
    need(0<=first<stop<=46,'interval')
    for k in range(first,stop):
        key=f'group-{k:03d}.json'
        write(root/'starts'/key,read(HERE/'starts'/key))
    solve_files(root/'starts',root/'results',first,stop)


def present(root):
    for i,j in audit.intervals():
        save(root/'checks',audit.products(i,j,root,deep=True))
    save(root/'exchange',promote.products(root))
    data,rows=rr.audit(root)
    save(root,{'assessment.json':data,'summary.csv':rr.csv_text(rows),**rr.plots(rows)})
    return data


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('target',type=Path)
    ap.add_argument('--first',type=int,default=0)
    ap.add_argument('--stop',type=int,default=46)
    ap.add_argument('--present',action='store_true')
    opt=ap.parse_args()
    if opt.present:
        print(present(opt.target))
    else:
        solve(opt.target,opt.first,opt.stop)
