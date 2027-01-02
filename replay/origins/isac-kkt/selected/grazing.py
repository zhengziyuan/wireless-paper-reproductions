"""Physical re-evaluation after the last ISAC candidate comparison.

Every probe keeps the transmitted signal and the surface phases unchanged.
Test both sides of each free Euler coordinate at two stated distances.
A probe is not a claim of stationarity in all directions.
"""
import argparse
import csv
import io
import json
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT))
from rolling import (layout,decode,MEASURES,core_metrics,need,exchange,
                     evidence_packet,check_geometry)
from horizon import CUT,generators
from design import stable
from newton_phase import FLOOR
from rescan_fields import load_bank

DIST=(('micro',2.e-7),('tick',np.pi/18000.))
TOL=1.e-5
CHANGE=1.e-6
COLUMNS=('tried','valid','crossed','lost','up','down','best','worst','axis')
FIELDS=('id','source',*MEASURES,'cosine','branch','slack',
        *(f'{s}_{k}'for s,_ in DIST for k in COLUMNS))


def selected(root):
    p=np.loadtxt(root/'selection.csv',delimiter=',',skiprows=1,dtype=int)
    need(p.shape==(390,101)and np.array_equal(p[:,0],np.arange(390))
         and p[:,1:].min()>=0 and p[:,1:].max()<390,'winning labels')
    return p[:,1:]


def complex_bank(paths):
    out={}
    for i,row in load_bank(paths).items():
        j=i-2000
        need(0<=j<390 and row['id']==5000+j,'local source')
        p=layout()[0][j]
        need(np.array_equal(row['config'],p.vector())and
             np.array_equal(row['records'][:,0],np.arange(1,101)),'local order')
        out[j]=[tuple(row[k][n]for k in ('w','phase','angle'))for n in range(100)]
    return out


def witnesses(root):
    configs=layout()[0]
    bank={}
    for j in range(390):
        e=json.loads((root/'results'/f'run-{j:03d}.json').read_bytes())['example']
        need(e['id']==j and e['seed']==1,'seed one')
        bank[j]=[decode(e['solution'],configs[j].m)]
    return bank


def recover(i,bank,ids):
    ps=layout()[0]
    p=ps[i]
    states=[]
    for q,j in enumerate(ids):
        origin=ps[j]
        need(p.contains(origin),'eligibility')
        w,t,a=bank[j][q]
        states.append((w*np.sqrt(p.power/origin.power),t,a))
    x=p.active(np.arange(1,len(ids)+1))
    return x,tuple(np.stack(v)for v in zip(*states,strict=True))


def mask(cache):
    return np.concatenate([z[2][:,0]for z in cache[3][2:]if z is not None],axis=1)


def probe(x,state,incumbent,signs,delta,steps=False):
    """Count only distinct nonzero permitted moves. Keep the incumbent."""
    w,t,r=state
    a={k:np.zeros(x.size,int if k not in ('best','worst')else float)for k in COLUMNS}
    best=r.copy()
    for loc in np.flatnonzero(x.limits):
        for sign in (1,-1):
            new=r.copy()
            new[:,loc]=np.clip(r[:,loc]+sign*delta,-x.limits[loc],x.limits[loc])
            moved=new[:,loc]!=r[:,loc]
            if not moved.any():continue
            cache=x.channels(new)
            d=x.metrics(w,x.field(cache,t))
            change=d['utility']-incumbent
            physical=(d['overlap']>FLOOR)&(d['inv']>0.)
            clear=stable(x,cache)
            valid=moved&physical&clear
            need(np.isfinite(change).all(),'finite utility')
            other=((mask(cache)>0.)!=signs).any(axis=1)
            a['tried']+=moved
            a['valid']+=valid
            a['crossed']+=valid&other
            a['lost']+=moved&~physical
            a['up']+=valid&(change>CHANGE)
            a['down']+=valid&(change< -CHANGE)
            choose=valid&(change>a['best'])
            a['axis'][choose]=sign*(loc+1)
            a['best'][choose]=change[choose]
            best[choose]=new[choose]
            a['worst']=np.minimum(a['worst'],np.where(valid,change,0.))
    return (a,best)if steps else a


def boundary(x,state,d,c):
    """Residual on the nearby visibility branch, recomputed at the destination."""
    w,t,r=state
    near=c<=CUT
    branch=d['rotation_residual'].copy()
    slack=np.zeros(x.size)
    if near.any()and x.limits.any():
        g=x.evaluate(w,t,r)['rotation']
        for i in np.flatnonzero(near):
            e=0.
            for j,arr in ((0,x.bs),(3,x.ris)):
                if not x.limits[j]:continue
                k=slice(j,j+3)
                a=generators(arr.u[i],r[i,k],x.limits[k],g[i,k])[-1]
                e+=a['residual']**2
                slack[i]+=a['slack']
            branch[i]=np.sqrt(e)
    return branch,slack


def audit(i,bank,ids):
    x,state=recover(i,bank,ids)
    d=core_metrics(x.seed,x.diagnostics(*state))
    check_geometry(d)
    cache=x.channels(state[2])
    need(stable(x,cache).all(),'physical input')
    rays=mask(cache)
    c=np.min(abs(rays),axis=1)
    b,s=boundary(x,state,d,c)
    out=dict(id=np.full(x.size,i,int),source=ids,**d,cosine=c,branch=b,slack=s)
    for name,radius in DIST:
        q=probe(x,state,d['utility'],rays>0.,radius)
        out.update({name+'_'+k:v for k,v in q.items()})
    packet=evidence_packet(6000+i,layout()[0][i],state,d)
    return out,packet


def serialize(d):
    buf=io.StringIO()
    f=csv.writer(buf,lineterminator='\n')
    f.writerow(FIELDS)
    for row in zip(*(d[k] for k in FIELDS),strict=True):f.writerow(row)
    return buf.getvalue()


def run(folder,inputs,output,start=0,stop=390):
    ids=selected(folder)
    bank=complex_bank(inputs)
    output.mkdir(exist_ok=False,parents=True)
    for i in range(start,stop):
        d,packet=audit(i,bank,ids[i])
        with (output/f'draws-{i:03d}.csv').open('x',encoding='utf8',newline='')as f:
            f.write(serialize(d))
        exchange(output/f'selected-{i:03d}.mat',[packet])


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('local',type=Path,help='angular-*.mat generated by rolling.py')
    cli.add_argument('output',type=Path)
    cli.add_argument('--selection',type=Path,default=ROOT,
                     help='directory with selection.csv from the same calculation')
    cli.add_argument('--first',type=int,default=0)
    cli.add_argument('--stop',type=int,default=390)
    opt=cli.parse_args()
    need(0<=opt.first<opt.stop<=390,'selection limits')
    run(opt.selection,sorted(opt.local.glob('angular-*.mat')),opt.output,opt.first,opt.stop)
