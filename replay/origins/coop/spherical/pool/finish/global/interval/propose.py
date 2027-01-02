"""Optional generation of integer witnesses from AP controls and prices.

Only this step imports the optimizer. The test of each inequality and
the physical model in certify.py are independent of this file.
"""
import argparse
import json
from pathlib import Path
import sys

from grid import Q, pairs
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from envelope import AP, material, channels, np, need
from close_angles import problem


def phase(v):
    # Stereographic coordinates in the closer of the two half circles.
    sign = 1 if v.real >= 0 else -1
    return [sign, round(Q*float(sign*v.imag/(1+abs(v.real))))]


def policy(cfg, sol):
    ch = channels(cfg)[0]
    z = np.exp(1j*np.asarray(sol['angles']))
    prob = problem(ch,AP,z)
    block = prob.matrix(np.asarray(sol['t']),np.asarray(sol['rho']))
    beam = block.direction*np.sqrt(np.asarray(sol['coeff']))[...,None]
    a,d,watts,gt = prob.x.active(beam)
    need(abs(np.min(a/d)-sol['value']) < 1.e-8 and max(watts) <= cfg.power+1.e-8
         and gt <= cfg.limit+1.e-8, 'recover AP')
    # A little room for replacing floating-point rays by decimal geometry.
    w = beam*(1-1.e-4)
    return dict(commands=[[phase(x) for x in row] for row in z],
                beams=[[[[round(Q*float(x.real)),round(Q*float(x.imag))] for x in v]
                        for v in sat] for sat in w])


def weights(item):
    price, = [z for z in item['options'] if z['rule']=='paid' and z['parameter']==0]
    return {k:[round(Q*float(x)) for x in price[k]] for k in ('lambda','rho')}


def build(prices=HERE.parent):
    cfg,sol = material()
    records = {r['case']:r for key in ('multi','single')
               for r in json.loads((prices/(key+'.json')).read_bytes())}
    out = {}
    for multi,single in pairs():
        winning = multi if single.latitude==1250 else single
        for setting in (multi,single):
            tag = setting.name()
            conf = cfg[tag]
            need((conf.single,conf.antenna_shape[0],conf.leo_db,conf.ground_db,
                  conf.power,conf.limit,conf.cells) ==
                 (setting.latitude/1000,setting.rows or 4,setting.db,10,
                  setting.power(),setting.cents/100,25), 'physical key')
            if tag not in out:
                out[tag] = {}
            role = 'achievable' if winning==setting else 'upper'
            if role not in out[tag]:
                out[tag][role] = (policy(conf,sol[tag]) if role=='achievable'
                                   else weights(records[tag]))
    need(len(out)==120 and sum(map(len,out.values()))==144, 'witness inventory')
    return out


def save(items,target):
    target.mkdir(parents=True,exist_ok=False)
    for key in ('M','S'):
        for group in range(2):
            chosen = {k:v for k,v in sorted(items.items()) if k.startswith(key)
                      and int(int(k[1:])>=(47 if key=='M' else 48))==group}
            with (target/(key+str(group)+'.json')).open('x',encoding='utf8',newline='\n') as f:
                json.dump(chosen,f,separators=(',',':'),allow_nan=False)
                f.write('\n')


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('new_directory',type=Path)
    cli.add_argument('--prices',type=Path,default=HERE.parent)
    args = cli.parse_args()
    save(build(args.prices),args.new_directory)
