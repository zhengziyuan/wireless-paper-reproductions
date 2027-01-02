"""Trace the two directional slopes at the very edge of a visible face.

The incoming ray and stored Euler angles determine each side, without
reference to the utility, gradient or pass/fail result.
"""
import argparse
import csv
import io
from pathlib import Path
import sys
from decimal import Decimal as D, localcontext
from functools import lru_cache

import numpy as np
from scipy.io import loadmat
HERE = Path(__file__).resolve().parent
STUDY = HERE.parent.parent/'isac'
sys.path.insert(0,str(STUDY))
from plan import layout
from channels import need,rotation

PI=D('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628')
CUTOFF=1.e-14
NAMES=('id','seed','panel','column','numpy','decimal','a','b','c')
DRAWS=STUDY/'draws'


def sc(v):
    """Taylor series for sin and cos, |v|<=pi, far inside 80-digit truncation."""
    need(abs(v)<4, 'angle range')
    a = s = v
    b = c = D(1)
    m = -(v*v)
    for j in range(1,60):
        a=a*m/((2*j)*(2*j+1))
        b=b*m/((2*j)*(2*j-1))
        s+=a
        c+=b
    return s,c


@lru_cache(None)
def source(m,k):
    return np.loadtxt(DRAWS/f'm{m}k{k}.csv',delimiter=',')


def check_ray(point,seed,panel,idx,angles,precision):
    """One direction cosine at the stored binary inputs and ideal pi."""
    k=point.k
    with localcontext() as ctx:
        ctx.prec=precision
        if 2*k<=idx<2*k+66:
            i,j=divmod(idx-2*k,6)
            az=(36*i-180)*PI/180
            el=(18*j-45)*PI/180
        else:
            row=source(point.m,k)[seed-1]
            need(row[0]==seed,'sample id')
            if idx<2*k:
                a=1+2*point.m*k+8*((panel-1)*k+idx//2)+2*(idx%2)
            else:
                a=len(row)-12+2*(panel-1)+4*(idx-2*k-66)
            u,v=map(D.from_float,row[a:a+2].tolist())
            az=2*PI*(u-D('.5'))
            el=2*PI/3*(v-D('.5'))
        sa,ca=sc(az)
        se,ce=sc(el)
        sx,cx=sc(D.from_float(float(angles[0])))
        sy,cy=sc(D.from_float(float(angles[1])))
        return ce*ca*sy-ce*sa*sx*cy+se*cx*cy


def entries(case):
    label=int(case['id'])
    i=label%1000
    point=layout()[0][i]
    need(0<=i<390 and label//1000 in (5,6) and
         np.array_equal(point.vector(),case['config']),'configuration')
    if not point.b:
        return
    ids=np.asarray(case['records'][:,0],int)
    need(np.array_equal(ids,np.arange(1,101)), 'complete case')
    x=point.active(ids)
    r=case['angle']
    for j,A in enumerate((x.bs,x.ris)):
        if j and not x.enabled:
            continue
        a=r[:,3*j:3*j+3]
        cosine=(A.u@rotation(a))[:,:,2]
        for q,u in zip(*np.nonzero(abs(cosine)<=CUTOFF),strict=True):
            seed,idx=int(ids[q]),int(u)
            z=float(cosine[q,u])
            d=check_ray(point,seed,j+1,idx,a[q],68)
            e=check_ray(point,seed,j+1,idx,a[q],46)
            need(abs(d-e)<D('1e-43') and abs(z-float(d))<=3.e-15,'independent sign check')
            yield (label,seed,j+1,idx+1,z,float(d),*a[q].tolist())


def make(files):
    buf=io.StringIO()
    w=csv.writer(buf,lineterminator='\n')
    w.writerow(NAMES)
    seen=set()
    for f in files:
        jobs=loadmat(f,simplify_cells=True)['jobs']
        for case in jobs if isinstance(jobs,list)else [jobs]:
            i=int(case['id'])
            need(i not in seen,'duplicate input')
            seen.add(i)
            w.writerows(entries(case))
    return buf.getvalue()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('files',type=Path,nargs='+')
    args=p.parse_args()
    with args.output.open('x',encoding='utf8',newline='')as f:
        f.write(make(args.files))
