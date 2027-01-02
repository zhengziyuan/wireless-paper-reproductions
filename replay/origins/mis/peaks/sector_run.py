"""Continuous local peak search on a fixed nine-target displacement schedule."""
import argparse
from pathlib import Path
import json
from peak_model import extract,read
from peak_solver import START,design
from moving_peaks import Moving
from peak_check import check

COOLING=(.012,.003,.00075,.00018,4.5e-5,1.e-5,2.e-6,4.e-7,8.e-8)


def run(source=START,cap=90,stages=9,seconds=None):
    state=read(source)
    x,slots=extract(state)
    model=Moving(slots)
    result=design(model,x,COOLING[:stages],cap,seconds)
    result.update(source=source.name)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=START)
    p.add_argument('--cap',type=int,default=90)
    p.add_argument('--stages',type=int,default=len(COOLING),choices=range(1,len(COOLING)+1))
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    q=run(a.source,a.cap,a.stages)
    print(q['initial'],q['final'],q['point']['min_db'],q['dense']['min_db'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
