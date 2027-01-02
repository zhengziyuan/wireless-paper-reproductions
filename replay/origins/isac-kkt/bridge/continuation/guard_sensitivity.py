"""Resolve rounding at the numerical step guard separately from illumination."""
import argparse
import json
from decimal import Decimal as D, localcontext
from pathlib import Path

import numpy as np

from branch_checks import (BRIDGE, HERE, CASES, CHALLENGES, SPANS, need, controls, scene, put,
    regions, EPS, FLOOR, table)
from continue_bridge import file_name, INPUTS, unpack
from decimal_check import cis, real, TAU
from field_replay import bank, GRID

G = 1.e-9
WINDOW = 2.e-15
METHODS = ('binary','wide','narrow','stored','source')


def direction(raw,side,idx,mirror):
    if 4<=idx<70:
        yaw,elevation = [TAU*d/D(360) for d in GRID[idx-4]]
    else:
        col = (17+16*side+8*(idx//2)+2*(idx%2)) if idx<4 else (49+2*side+4*(idx-70))
        yaw = TAU*(real(raw[col])-D('.5'))
        elevation = TAU*(real(raw[col+1])-D('.5'))/3
    x,y = cis(yaw)
    z,h = cis(elevation)
    sign = -1 if idx>=70 and side and mirror else 1
    return x*z*sign,y*z*sign,h


def margins(x,mirror,raw,rays,r,i):
    """All competitors in a narrow band. The Euler trial stays binary64."""
    with localcontext() as ctx:
        ctx.prec = 36
        a = b = D(1)
        for col in np.flatnonzero(abs(abs(rays)-G)<WINDOW):
            side,idx = divmod(int(col),72)
            panel = x.ris if side else x.bs
            fixed = list(map(real,panel.u[i,idx]))
            u = direction(raw[i],side,idx,mirror)
            cx,sx = cis(real(r[i,3*side]))
            cy,sy = cis(real(r[i,3*side+1]))
            def z(v):
                return abs(v[0]*sy+(v[2]*cx-v[1]*sx)*cy)
            a,b = min(a,z(fixed)),min(b,z(u))
        return float(a),float(b)


def gate(x,c,raw,r,selected):
    dots = regions(x,x.channels(r))
    height = abs(dots).min(1)
    a = height.copy()
    b = height.copy()
    for j in np.flatnonzero((abs(height-G)<WINDOW)&selected):
        a[j],b[j] = margins(x,c.mirror,raw,dots[j],r,j)
    return np.stack((height,height+WINDOW,height-WINDOW,a,b))


def score(x,c,raw,cmd,level):
    w,p,r = cmd
    d = x.diagnostics(w,p,r)
    angle = gate(x,c,raw,r,np.ones(100,bool))
    limits = x.limits
    maximum = np.zeros((len(METHODS),100))
    for j in np.flatnonzero(limits):
        for delta in (2.e-7,-2.e-7,np.pi/18000,-np.pi/18000):
            t = r.copy()
            t[:,j] = np.clip(t[:,j]+delta,-limits[j],limits[j])
            f = x.field(x.channels(t),p)
            q = x.metrics(w,f)
            gain = q['utility']-d['utility']
            ok = (q['overlap']>FLOOR)&(q['inv']>0.)&(gain>0.)
            clearance = gate(x,c,raw,t,ok)
            maximum = np.maximum(maximum,np.where((clearance>G)&ok,gain,0.))
    return angle,maximum

def assemble(root,records):
    raw = bank()
    changed = {}
    for span in SPANS:
        for v in json.loads((records/file_name(span)).read_bytes()):
            changed[v['id'],v['family'],v['draw']] = v
    for m in json.loads((records/'contacts.json').read_bytes()):
        changed[m['id'],m['family'],m['draw']]['rescue'] = m['retained']
    details,totals = [],[]
    for c in CASES:
        if c.b:
            continue
        x = scene(c)
        for band,folder in enumerate(INPUTS):
            if band and c not in CHALLENGES:
                continue
            first = controls(json.loads((root/folder/c.file).read_bytes()))
            for level,item in enumerate((None,'matched','rescue')):
                state = tuple(t.copy() for t in first)
                if level:
                    for i in range(100):
                        record = changed.get((c.number,band,i+1))
                        if record:
                            put(state,i,unpack(record[item]))
                cos,gain = score(x,c,raw,state,level)
                miss = gain>EPS
                far = (abs(cos[0]-G)<WINDOW)
                for j,method in enumerate(METHODS):
                    totals.append(dict(id=c.number,family=band,level=level,method=method,rows=100,
                        below_guard=sum(cos[j]<=G),band=sum(far),step_over=sum(miss[j]),
                        step_difference=sum(miss[j]!=miss[0]),largest=gain[j].max()))
                for i in np.flatnonzero(far|(np.ptp(gain,axis=0)>1.e-9)):
                    rec = dict(id=c.number,family=band,level=level,draw=i+1)
                    for j,k in enumerate(METHODS):
                        rec[k+'_margin'] = cos[j,i]-G
                        rec[k+'_gain'] = gain[j,i]
                    details.append(rec)
    summary = []
    for lvl in range(3):
        for k in METHODS:
            rows = [r for r in totals if r['method']==k and r['level']==lvl]
            record = {key:int(sum(r[key]for r in rows)) for key in
                      ('rows','below_guard','band','step_over','step_difference')}
            need(record['rows']==3000,'all b=0 controls')
            summary.append(dict(level=lvl,method=k,**record,largest=max(r['largest']for r in rows)))
    tables = {'guard.csv':table(summary),'guard-detail.csv':table(details),'guard-by-case.csv':table(totals)}
    return tables,{r['method']:r['step_over'] for r in summary if r['level']==2}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=BRIDGE)
    parser.add_argument('--records',type=Path,default=HERE)
    parser.add_argument('--out',type=Path)
    args = parser.parse_args()
    content,report = assemble(args.root,args.records)
    print(report)
    if args.out:
        args.out.mkdir(parents=True,exist_ok=True)
        for f,s in content.items():
            with (args.out/f).open('xb') as stream:
                stream.write(s.encode('utf8'))


if __name__=='__main__':
    main()
