"""Profile the added phase in radians and show its benefit across layouts."""
import io
import csv
import json
import sys
import argparse
import numpy as np
from pathlib import Path
import phase_offset as o
from phase_offset import HERE, CAT
sys.path.insert(0,str(HERE.parent))
from chartformat import Canvas, axis, line, key, ticks, MUTED, BLUE, GREEN, ORANGE, INK

DEG = np.arange(361)


def show(root=CAT,folder=HERE):
    cases=o.settings(root)
    results=json.loads((folder/'phase-offset.json').read_bytes())
    # Evaluate both position rules at each angle for the principal geometry.
    # The two curves can agree. The visible line keeps the geometric rule.
    parts=o.direct(cases[0])
    prof=[]
    c=Canvas(1180,762,'Two finite layers    /    Tuning one shared phase',
       'Left    Nine targets at 1 W, with geometric stops.      Right    Gain over zero offset, sorted separately for each rule.')
    c.label(81,114,'Minimum echo SINR    /    dB',17,bold=True)
    c.dot(405,109,ORANGE,4.5)
    c.label(420,114,'Best offset',14,ORANGE,bold=True)
    c.label(656,114,'Gain    /    dB',17,bold=True)
    key(c,790,109,'Geometric',GREEN,dot=False)
    key(c,964,109,'Best stop',BLUE,'7 5',False)
    for i,(g,caption) in enumerate(zip(o.LAWS,('Single PRI','Archive scaling'),strict=True)):
        top=184+283*i
        variants={rule:o.Offset(parts,cases[0],g,rule) for rule in ['round','scan']}
        z=[v for v in results if v['law']==g and v['choice']=='round' and v['index']==0][0]
        x=float(np.rad2deg(z['angle_rad']))
        y=10.*np.log10(z['achieved'])
        raw=np.array([10.*np.log10(m.evaluate(np.deg2rad(DEG))[0])for m in variants.values()])
        o.require(raw.shape==(2,361) and np.min(raw[1]-raw[0])>-1e-9,'ordered choices')
        for j,deg in enumerate(DEG):
            prof.append(dict(law=g,degree=int(deg),radians=np.deg2rad(deg),
                             geometric_dB=raw[0,j],free_dB=raw[1,j]))
        yt=ticks([*raw[0],y],start=float(min(raw[0])))
        xy=axis(c,81,top,426,178,('A' if i==0 else 'C')+'    '+caption,
             range(0,361,60),yt,'Phase added to the moving layer (degrees)')
        line(c,xy,DEG,raw[0],GREEN,2.55)
        X,Y=xy
        c.line(X(x),Y(y),X(x),top+178,ORANGE,1.3,'4 4')
        c.dot(X(x),Y(y),ORANGE,4.6)
        c.label(507,top-29,f'{x:.2f}°    {y:.3f} dB',15,ORANGE,'end',True)
        yr=axis(c,656,top,458,178,('B' if i==0 else 'D')+'    '+caption,
             [1,15,30,45,60,75,90],[0,5,10,15,20],'Rank among 90 defined settings')
        meds=[]
        for rule,color in [('round',GREEN),('scan',BLUE)]:
            vals=sorted(10.*np.log10(r['achieved']/r['initial']) for r in results
                        if r['law']==g and r['choice']==rule and r['index']<92)
            o.require(len(vals)==90 and min(vals)>-1.e-8 and max(vals)<20.,'display range')
            line(c,yr,range(1,91),vals,color,2.55,rule=='round')
            meds.append(np.median(vals))
        c.label(1114,top-29,'Medians    %.2f / %.2f dB'%tuple(meds),14,MUTED,'end',True)
    c.line(32,719,1148,719)
    c.label(32,744,'Each gain keeps the same geometry, echo law and stop rule. Equal layer sizes have zero travel and no chirp solution.',14,MUTED)
    buf=io.StringIO()
    w=csv.DictWriter(buf,fieldnames=list(prof[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(prof)
    return {'offset-profile.csv':buf.getvalue(),'offset-profile.svg':c.finish()}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=HERE)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    files=show(folder=a.input)
    if a.output:a.output.mkdir(parents=True)
    for k,v in files.items():
        if a.output:(a.output/k).write_bytes(v.encode('utf-8'))
        elif k.endswith('.svg'):o.require((HERE/k).read_bytes()==v.encode(),'chart')
        else:
            old=list(csv.DictReader((HERE/k).open(encoding='utf8')))
            new=list(csv.DictReader(io.StringIO(v)))
            for u,t in zip(old,new,strict=True):
                o.require(u['law']==t['law'] and all(abs(float(u[f])-float(t[f]))<1.e-8
                          for f in t if f!='law'),'profile values')
        print(k)
