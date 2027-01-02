"""Export geometric complex amplitudes for the matched-input MATLAB control."""
import argparse
import json
from pathlib import Path

from search import designs, grid, need
from propagate import fields
import numpy as np


def encode(x):
    return dict(re=x.real.tolist(),im=x.imag.tolist())


def inputs():
    [wide] = [p for f,x,p in designs() if f==6 and x==45]
    out = {}
    cases = [cfg for _,_,cfg in grid()]+[wide]
    for cfg in cases:
        raw,_ = fields(cfg,'sphere')
        direct = {key:encode(raw[key]) for key in ('d','a','b','r','gd','gr','t')}
        direct['gain'] = {key:arr.tolist() for key,arr in raw['gain'].items()}
        need(all(np.max(abs(abs(raw[k])-1.)) < 1.e-12 for k in direct if k!='gain'),
             'geometric phases')
        name = f'm{cfg.cells}'
        need(out.setdefault(name,direct)==direct,'same channels across budget and K-factor settings')
    need(set(out)=={'m25','m45'},'both apertures')
    return out


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out',type=Path,required=True,help='new JSON file')
    args = cli.parse_args()
    data = inputs()
    with args.out.open('x',encoding='utf8',newline='\n') as fp:
        json.dump(data,fp,separators=(',',':'),allow_nan=False)
        fp.write('\n')
