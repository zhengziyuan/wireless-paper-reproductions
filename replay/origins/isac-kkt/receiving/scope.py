"""Audit the last comparison under the objective where a beam is used."""
import argparse
import csv
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path[:0]=[str(ROOT/'selected'),str(ROOT/'extension')]
from grazing import (MEASURES,DIST,TOL,CHANGE,FLOOR,layout,need,decode,mask,boundary,probe,
                     load_bank,stable,check_geometry,core_metrics)
from rolling import coordinates


def read(p):
    return json.loads(p.read_bytes())


def write(p,rows):
    p.parent.mkdir(parents=True,exist_ok=True)
    data=(json.dumps(rows,allow_nan=False,separators=(',',':'))+'\n').encode()
    with p.open('xb')as f:f.write(data)


def screen(r):
    weak=max(float(r[k])for k in ('w_residual','phase_residual','branch','slack'))>TOL
    gain=max(float(r[t+'_best'])for t,h in DIST)>CHANGE
    return ('both'if weak else 'probe')if gain else ('residual'if weak else 'skip')


def source(i,folder=ROOT/'selected/results'):
    with (folder/f'draws-{i:03d}.csv').open(encoding='utf8')as f:
        data=list(csv.DictReader(f))
    need(len(data)==100 and [(int(q['id']),int(q['seed']))for q in data]==
         [(i,j)for j in range(1,101)],'matched 100-channel table')
    return data


def diagnostics(x,state):
    arrays=tuple(z[None]for z in state)
    need(x.size==1 and stable(x,x.channels(arrays[2]))[0],'admissible visibility')
    d=core_metrics(x.seed,x.diagnostics(*arrays))
    check_geometry(d)
    need(d['overlap'][0]>FLOOR and d['inv'][0]>0.,'positive energy')
    ray=mask(x.channels(arrays[2]))
    c=np.min(abs(ray),axis=1)
    b,s=boundary(x,arrays,d,c)
    q={k:float(v[0])for k,v in d.items()if k!='seed'}
    ordinary=max(q[k]for k in ('w_residual','phase_residual','rotation_residual'))
    side=max(q['w_residual'],q['phase_residual'],float(b[0]),float(s[0]))
    q.update(cosine=float(c[0]),branch=float(b[0]),slack=float(s[0]),ordinary=ordinary,side=side)
    return q


def near(x,y,tol=1.e-7):
    need(abs(x-y)<=tol*max(1.,abs(x),abs(y)),('agreement',x,y))


def load(row):
    i=row['id']
    p=layout()[0][i]
    need(p.contains(layout()[0][row['source']]),'layout compatibility')
    x=p.active([row['seed']])
    a=decode(row['state'],p.m)
    need([z.shape for z in a]==[(p.m,p.m+p.k),(36,),(6,)],'physical dimensions')
    return x,a


def compare(row,ref):
    need((row['id'],row['seed'],row['source'],row['why'])==
        (int(ref['id']),int(ref['seed']),int(ref['source']),screen(ref)),'case selection')
    x,s=load(row)
    q=diagnostics(x,s)
    for k in (*MEASURES[1:],'cosine','branch','slack'):
        near(q[k],float(ref[k]),2.e-6 if k in ('branch','slack','rotation_residual')else 1.e-7)
    return q


def collect(paths,folder=ROOT/'selected/results',first=0,stop=390):
    points=layout()[0]
    states={}
    for label,item in load_bank(paths).items():
        i=label-3000
        need(0<=i<390 and item['id']==6000+i and np.array_equal(item['config'],points[i].vector()),
             'post-selection exchange')
        need(np.array_equal(item['records'][:,0],np.arange(1,101)),'channel labels')
        states[i]=item
    rows=[]
    for i in range(first,stop):
        item=states[i]
        for j,r in enumerate(source(i,folder)):
            tag=screen(r)
            if tag=='skip':continue
            a=tuple(item[k][j]for k in ('w','phase','angle'))
            row=dict(id=i,seed=j+1,source=int(r['source']),why=tag,state=coordinates(a))
            compare(row,r)
            rows.append(row)
    return rows


def groups(data,n=40):
    for i in range(0,len(data),n):
        yield i//n,data[i:i+n]


def cases(folder=HERE/'starts'):
    parts=sorted(folder.glob('group-*.json'))
    need(parts and parts==[folder/f'group-{j:03d}.json'for j in range(len(parts))],'case files')
    return [r for f in parts for r in read(f)]


def verify(data,folder=ROOT/'selected/results'):
    order=[r for i in range(390)for r in source(i,folder)if screen(r)!='skip']
    for r,v in zip(data,order,strict=True):
        compare(r,v)
    return len(order)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--from-selected',type=Path,help='directory with selected-*.mat and draws-*.csv')
    p.add_argument('--write',type=Path,help='new directory for the screened starts')
    a=p.parse_args()
    if a.from_selected:
        d=a.from_selected
        rows=collect(sorted(d.glob('selected-*.mat')),d)
        if not a.write:p.error('supply --write for a new collection')
        a.write.mkdir(parents=True)
        for i,z in groups(rows):write(a.write/f'group-{i:03d}.json',z)
        print('Collected',verify(rows,d))
    else:
        print('Verified',verify(cases()))
