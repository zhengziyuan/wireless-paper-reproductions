"""Read just the numerical fields of a weighted-NMSE archive.

The private file is optional. The exported summaries and numerical check
work without it. No executable MATLAB function or saved object is called.
"""
from pathlib import Path
import io
import json
import math
import numpy as np
from scipy.io import loadmat,whosmat

HERE = Path(__file__).resolve().parent
COLUMNS = ('F_mat','sumRate_mat','nmse_mat')


def check(condition,what):
    if not condition:
        raise ValueError(what)


def numeric(raw,names):
    info = {k:(shape,kind) for k,shape,kind in whosmat(io.BytesIO(raw))}
    for k in names:
        check(info[k][1] in ('double','logical','single'),'numeric input')
    rows = loadmat(io.BytesIO(raw),variable_names=names)
    return {k:rows[k] for k in names}


def summary(raw):
    rows = numeric(raw,['Seeds','ok_mat',*COLUMNS])
    combos = loadmat(io.BytesIO(raw),variable_names=['COMBOS'],simplify_cells=True)['COMBOS']
    for x,m in zip(combos,range(4,9),strict=True):
        check(x==dict(Mx=1,My=m,Nx=6,Ny=6,pB=0,pR=0,PB_dBm=30,K=3,
                      rotB_deg=0,rotR_deg=0,rho=10),'fixed array grid')
    check(np.array_equal(rows['Seeds'].ravel(),np.arange(1,201)),'seed indices')
    flags = rows['ok_mat']
    check(flags.shape==(200,5) and np.all((flags==0)|(flags==1)),'return mask')
    data = np.array([rows[k] for k in COLUMNS])
    check(data.shape==(3,200,5),'metric dimensions')
    mask = np.isfinite(data).all(0)
    check(np.array_equal(mask,flags==1),'return flag and finite field agreement')
    f,r,e = data
    err = float(np.max(np.abs((r-10*e-f)[mask])))
    check(err < 1.e-10 and r[mask].min()>=0 and e[mask].min()>=0,'common utility')
    report = dict(angles=[0,0],b=0,K=3,rho=10,power_dbm=30,shape_mx=1,
                  shape_my=list(range(4,9)),seeds=200,complete=mask.sum(0).tolist(),
                  identity_error=err,groups=[])
    for a,z in [(0,100),(100,200),(0,200)]:
        if not mask[a:z].all():
            report['groups'].append(dict(first=a+1,last=z,complete=False))
            continue
        actual = data[:,a:z,:]
        means = np.mean(actual,axis=1)
        ses = np.std(actual,axis=1,ddof=1)/math.sqrt(z-a)
        report['groups'].append(dict(first=a+1,last=z,complete=True,means=means.tolist(),
                     se=ses.tolist(),max_nmse=float(actual[2].max()),zeros=(actual[1]==0).sum(0).tolist()))
    return report


def compare(stats,panel_data):
    out = []
    for row in stats['groups']:
        if not row['complete']:
            continue
        for i,num in enumerate((8,9,10)):
            panel = panel_data['figures'][str(num)]
            ref = panel['series']['Fix+Fix']
            check(ref['x']==stats['shape_my'],'axis alignment')
            diff = np.asarray(row['means'][i])-ref['y']
            tol = np.ptp(panel['ticks'])*.00002
            out.append(dict(first=row['first'],last=row['last'],figure=num,
                         reference=ref['y'],difference=diff.tolist(),tolerance=float(tol),
                         inside=int(np.sum(np.abs(diff)<=tol))))
    return out


if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mat',type=Path)
    args = parser.parse_args()
    details = json.loads((HERE/'historical.json').read_bytes())
    stats = details['array']
    if args.mat:
        check(summary(args.mat.read_bytes())==stats,'archived numerical summary')
    for z in details['difference']:
        print(z['figure'],z['first'],z['last'],z['inside'],z['difference'])
