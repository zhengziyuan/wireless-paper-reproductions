"""Gather published controls for a separate MATLAB calculation.

The exchange carries the stored floating-point controls and channel samples.
No optimizer, trajectory evaluator, saved utility or reference gradient is loaded
by MATLAB. Angles close to a hemisphere transition receive an independent sign
check using the initial variates and the stored Euler coordinates.
"""
import argparse
import csv
from decimal import Decimal as D, localcontext
from functools import lru_cache
import json
import math
from pathlib import Path

import numpy as np
from scipy.io import savemat

HERE = Path(__file__).resolve().parent
CORNER = HERE.parent
RECEIVING = CORNER.parent
FINAL = RECEIVING/'final'
PHYSICAL = RECEIVING.parents[1]/'isac'
PI = D('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628')
PARTS = ('start','local','box','round1','round2','round3','round4')
LENGTHS = (63,63,14,60,6,2,1)
LABELS = ('rate','nmse','utility','inv','overlap','power_error','modulus','box',
          'w_residual','phase_residual','rotation_residual','cosine','branch','slack',
          'ordinary','side','micro','tick')


def require(ok,message):
    if not ok:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def csv_rows(path):
    with path.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def key(row):
    return int(row['id']),int(row['seed'])


def joined(folder,mask,reader):
    return [r for f in sorted(folder.glob(mask)) for r in reader(f)]


@lru_cache(None)
def draws(m,k):
    q = np.loadtxt(PHYSICAL/'draws'/f'm{m}k{k}.csv',delimiter=',')
    require(q.shape==(100,1+2*m*k+16*k+12) and np.array_equal(q[:,0],np.arange(1,101)),'draw order')
    return q


def stages():
    """Look up each actual input to the published tests, retaining stage labels."""
    pairs = joined(RECEIVING/'checks','pairs-*.csv',csv_rows)
    require([int(q['pair']) for q in pairs]==list(range(1831)),'pair order')
    table = {key(q):q for q in pairs}
    require(len(table)==1831,'unique incoming channel keys')
    start = read(CORNER/'states.json')
    boxes = read(CORNER/'box.json')
    models = csv_rows(CORNER/'models.csv')
    cases = csv_rows(CORNER/'cases.csv')
    solved = csv_rows(CORNER/'resolved.csv')
    remaining = csv_rows(RECEIVING/'rounds'/'remaining.csv')
    require({key(q) for q in models}=={key(q) for q in remaining},'last unresolved keys')
    require({key(q) for q in cases if q['reason']!='clear'}=={key(q) for q in solved},
            'box step targets exactly the 14 unresolved states')
    signs = joined(RECEIVING/'checks','contacts-*.csv',csv_rows)
    for j,(model,state) in enumerate(zip(models,start,strict=True)):
        tag = key(model)
        require(key(state)==tag,'paired input and local state')
        pair = table[tag]
        idx = int(pair['pair'])
        received = int(model['received'])
        prefix = 'after_' if received else 'before_'
        group = 'results' if received else 'starts'
        control = read(RECEIVING/group/f'group-{idx//40:03d}.json')[idx%40]
        require(key(control)==tag and int(pair[prefix+'clear'])==0,'incoming control provenance')
        ref = {k:float(pair[prefix+k]) for k in LABELS}
        ref.update({k:float(v) for k,v in model.items() if k not in ref})
        require(abs(ref['utility']-ref['value'])<1.e-8 and abs(ref['side']-float(model['branch']))<1.e-8
                and abs(max(ref['micro'],ref['tick'])-ref['finite_probe'])<1.e-8,'incoming diagnostics')
        yield 'start',j,control,model,ref,[r for r in signs if int(r['id'])==2*idx+1+received]
    for tag,data,marks,ids in (('local',start,cases,'contacts.csv'),
                                ('box',boxes,solved,'box-contacts.csv')):
        signs = csv_rows(CORNER/ids)
        for j,(control,ref) in enumerate(zip(data,marks,strict=True)):
            require(key(control)==key(ref),'corner order')
            yield tag,j,control,ref,ref,[r for r in signs if int(r['id'])==j+1]
    latest = {key(q):q for q in start}
    latest.update({key(q):q for q in boxes})
    for n in range(1,5):
        f = FINAL/f'round-{n:02d}'
        trials = joined(f,'trial-*.json',read)
        if n==1:
            require(trials==list(latest.values()),'first merge candidates')
        signs = csv_rows(f/'contacts.csv')
        for j,ref in enumerate(csv_rows(f/'updates.csv')):
            item = trials[int(ref['label'])]
            require(key(item)==(int(ref['origin']),int(ref['seed'])),'promoted trial')
            yield 'round'+str(n),j,item,ref,ref,[r for r in signs if int(r['id'])==j+1]


def sc(theta):
    """Compute sine and cosine by half-angle reduction and backward summation."""
    u = theta / D(8)
    v = -u*u
    c = s = D(1)
    for j in range(38,0,-1):
        c = 1+v*c/(2*j*(2*j-1))
        s = 1+v*s/(2*j*(2*j+1))
    s *= u
    for _ in range(3):
        s,c = 2*s*c,c*c-s*s
    return s,c


def bearings(raw,k,panel,i):
    if 2*k<=i<2*k+66:
        a,e = divmod(i-2*k,6)
        return D(36*a-180)/180,D(18*e-45)/180
    if i<2*k:
        z = 8*(panel*k+i//2)+2*(i%2)
    else:
        z = len(raw)-12+4*(i-2*k-66)+2*panel
    return 2*D.from_float(float(raw[z]))-1,(2*D.from_float(float(raw[z+1]))-1)/3


def precise(raw,k,panel,i,r,precision):
    with localcontext() as context:
        context.prec = precision
        a,b = bearings(raw,k,panel,i)
        sa,ca = sc(a*PI)
        sb,cb = sc(b*PI)
        sx,cx = sc(D.from_float(float(r[0])))
        sy,cy = sc(D.from_float(float(r[1])))
        return ca*cb*sy+cy*(cx*sb-sx*sa*cb)


def check_signs(raw,c,angle):
    near = []
    k = int(c[2])
    for panel in range(1+int(c[7]>=0)):
        r = angle[3*panel:3*panel+3]
        for i in range(2*k+68):
            a,e = (float(u)*math.pi for u in bearings(raw,k,panel,i))
            v = (math.cos(a)*math.cos(e)*math.sin(r[1])+
                 math.cos(r[1])*(math.cos(r[0])*math.sin(e)-math.sin(r[0])*math.sin(a)*math.cos(e)))
            if abs(v)<3.e-14:
                fine = precise(raw,k,panel,i,r,66)
                base = precise(raw,k,panel,i,r,44)
                require(abs(fine-base)<D('1.e-39') and abs(fine)>D('1.e-38'),'resolved edge sign')
                near.append((panel+1,i+1,float(fine)))
    return np.array(near,float).reshape(-1,3)


def controls():
    settings = read(PHYSICAL/'run.json')['settings']
    ids = []
    for stage,j,row,target,ref,signs in stages():
        label,seed = key(target)
        index = PARTS.index(stage)
        c = settings[label]
        old = settings[row['id']]
        require(0<=label<390 and 1<=seed<=100 and c[8]==0 and c[3] in (0,2),'scope')
        require(c[:4]==old[:4] and c[6]>=old[6] and c[7]>=old[7] and
                (c[7]<0)==(old[7]<0) and c[8]==old[8],'same family and admissible transplant')
        z = float(target.get('scale',1.))
        require(abs(z-10.**((c[4]-old[4])/10.))<1.e-13,'target power ratio')
        m,k = c[0]*c[1],c[2]
        state = row['state']
        def complex_array(name):
            u,v = np.asarray(state[name],float)
            return u+1j*v
        w = complex_array('w').reshape(m,m+k)*math.sqrt(z)
        p = complex_array('phase')
        r = np.array(state['angles'],float)
        sample = draws(m,k)[seed-1,1+2*m*k:]
        require(p.shape==(36,) and r.shape==(6,) and np.all(np.isfinite(w)),'control dimensions')
        ids.append((stage,j))
        packet = dict(number=len(ids),part=index,setting=label,seed=seed,origin=row['id'],
                      cfg=np.array(c,float),sample=sample,w=w,phase=p,angles=r)
        yield packet,ref,signs
    require(ids==[(s,j) for s,n in zip(PARTS,LENGTHS,strict=True) for j in range(n)],'stage coverage')


def make():
    data = []
    contacts = []
    for p,_,signs in controls():
        p['near'] = check_signs(p['sample'],p['cfg'],p['angles'])
        lookup = {(int(k),int(i)):d for k,i,d in p['near']}
        for r in signs:
            require(int(r['seed'])==p['seed'],'contact seed')
            panel,ix = int(r['panel']),int(r['column'])
            a = p['angles'][3*panel-3:3*panel]
            require(np.array_equal(a,[float(r[x]) for x in ('a','b','c')]),'contact angle')
            y = float(r['numpy'])
            d = lookup[panel,ix]
            require(abs(float(r['decimal'])-d)<1.e-30 and abs(y-d)<3.e-15,'signed cosine')
            contacts.append([p['number'],panel,ix,y,d])
        data.append(p)
    return data,contacts


def write(path):
    controls0,contacts = make()
    with path.open('xb') as f:
        savemat(f,dict(data=np.asarray(controls0,dtype=object)),oned_as='column')
    return dict(states=len(controls0),contacts=len(contacts),
                same_sign=int(sum((q[3]>0)==(q[4]>0) for q in contacts)),
                edge_entries=sum(len(d['near']) for d in controls0))


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('file',type=Path)
    print(write(cli.parse_args().file))
