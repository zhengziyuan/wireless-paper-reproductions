"""Per-target RIS calculation with interference, for revised Figure 15."""
from pathlib import Path
import json
import math
import numpy as np

HERE=Path(__file__).resolve().parent
POWER=(15,18,21,24,27,30)
LABELS={1:'RIS 1-bit',2:'RIS 2-bit',0:'RIS continuous'}
ANGLES=((0,30),(90,30),(0,70),(90,70))
PAD=1e-8


def need(x,what):
    if not x:raise ValueError(what)


def steering():
    cells=np.indices((10,10)).reshape(2,-1)
    a,e=np.deg2rad(ANGLES).T
    xy=np.sin(e)[:,None]*np.column_stack((np.cos(a),np.sin(a)))
    return np.exp((2j*np.pi/3)*(xy@cells))


def alpha(dbm):
    need(dbm in POWER,'power level')
    return 10.**((dbm-30-73.88)/10)


def encode(z):
    return np.column_stack((z.real,z.imag)).tolist()


def decode(x):
    a,b=np.asarray(x).T
    return a+1j*b


def gain(z,p):
    return p*abs(z[...,0])**4/(1.+p*(abs(z[...,1:])**4).sum(axis=-1))


def support(c,bits):
    """Return the best magnitude for a complex linear functional and a witness."""
    need(bits in LABELS,'phase alphabet')
    if bits==0:
        return abs(c).sum(),np.exp(-1j*np.angle(c))
    h=2*np.pi/(1<<bits)
    phase=np.angle(c)
    events=np.sort((phase+h/2)%h)
    test=(events+np.r_[events[1:],events[:1]+h])/2.
    indices=np.floor((test[:,None]-phase)/h+.5)
    v=np.exp(1j*h*indices)
    means=abs(v@c)
    i=int(means.argmax())
    return means[i],v[i]


def match(z,p):
    return z[0]*p*abs(z[1:])**2*z[1:].conj()/(1.+p*(abs(z[1:])**4).sum())


def envelope(a,p,bits,w):
    amp,v=support(a[0]-w@a[1:],bits)
    total=(amp+PAD)**(4./3.)+p**(-1./3.)*(abs(w)**(4./3.)).sum()
    return float(p*total**3),v


def certify(a,p,bits,v,w):
    need(v.shape==(100,)and w.shape==(3,),'input shapes')
    need(np.isfinite(w).all()and abs(abs(v)-1.).max()<1.e-12,'unit coefficients')
    if bits:need(abs(v**(1<<bits)-1).max()<1e-10,'alphabet')
    z=a@v
    bound,_=envelope(a,p,bits,w)
    score=float(gain(z,p))
    need(0<score<=bound and bound<=p*100**4*(1+1.e-8),'bound')
    return dict(value=score,limit=bound,fields=encode(z),gap_db=10*math.log10(bound/score))


def select(a,p,bits):
    """Optimize a supporting inequality. Its validity does not depend on a stop flag."""
    w=np.zeros(3,complex)
    best=np.inf;left=-np.inf
    for it in range(240):
        y,v=envelope(a,p,bits,w)
        z=a@v
        x=float(gain(z,p))
        if x>left:left=x;point=v
        if y<best:best=y;proof=w.copy()
        if best/left<1.+5.e-10:break
        updated=match(z,p)
        factor=.5 if it<24 else 6./(it-11)
        w+=factor*(updated-w)
    return dict(phase=encode(point),weights=encode(proof),trials=it+1,
                **certify(a,p,bits,point,proof))


def run():
    a=steering()
    records=[]
    for dbm in POWER:
        p=alpha(dbm)
        for k in range(4):
            h=a[[k]+[j for j in range(4)if k!=j]]
            for bits in LABELS:
                records.append(dict(dbm=dbm,target=k,bits=bits,**select(h,p,bits)))
    return records


def compare(records,reference):
    from itertools import product
    a=steering()
    need(len(records)==72,'individual target count')
    index={(r['dbm'],r['target'],r['bits']):r for r in records}
    need(set(index)==set(product(POWER,range(4),LABELS)),'keys')
    for (dbm,k,bits),r in index.items():
        h=a[[k]+[j for j in range(4)if j!=k]]
        val=certify(h,alpha(dbm),bits,decode(r['phase']),decode(r['weights']))
        need(1<=r['trials']<=240 and all(np.allclose(val[k],r[k],atol=1.e-9,rtol=0.)for k in val),'feasible and upper evaluations')
    readings={q['label']:q for q in reference['points']}
    rows=[]
    for bits,label in LABELS.items():
        need(readings[label]['x']==list(POWER),'axis')
        for dbm,observed in zip(POWER,readings[label]['y'],strict=True):
            v=[index[dbm,k,bits]for k in range(4)]
            ifloor=min(range(4),key=lambda i:v[i]['value'])
            icap=min(range(4),key=lambda i:v[i]['limit'])
            lower=10*math.log10(v[ifloor]['value'])
            upper=10*math.log10(v[icap]['limit'])
            need(upper>=lower,'worst-target interval')
            rows.append(dict(label=label,dbm=dbm,attained=lower,upper=upper,width=upper-lower,
                worst_design=ifloor,limiting_target=icap,reading=observed,excess=observed-upper))
    return rows


def read(file):
    return json.loads(file.read_bytes())


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--save',type=Path,help='write an additional candidate design set at a new path')
    args=parser.parse_args()
    records=run()
    for row in compare(records,read(HERE.parent/'figure15.json')):
        print(row['label'],row['dbm'],'dBm',round(row['attained'],8),round(row['upper'],8),'dB')
    if args.save:
        with args.save.open('x',encoding='utf8') as out:
            json.dump(records,out,allow_nan=False)

