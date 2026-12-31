"""Panel associations, paired effects and control statistics."""
from pathlib import Path
import csv
import io
import json
import math
import numpy as np

from channels import need
from plan import GROUPS,SWEEP,STANDARD,axes,layout
from records import tables,reuse,validate,assert_nested

HERE = Path(__file__).resolve().parent
REFERENCE = HERE/'reference-v2.json'
METRICS = ('utility','rate','nmse')


def average(a):
    return float(np.mean(a))


def paired(z):
    delta = average(z)
    se = float(np.std(z,ddof=1)/math.sqrt(len(z)))
    return [delta,se,int((z>1.e-8).sum()),int((z< -1.e-8).sum())]


def scores(row,rho,mode):
    if mode=='block':
        rate,nmse = row['block_rate'],row['block_nmse']
    else:
        rate,nmse = row['rate'],row['nmse']
    return np.stack((rate-rho*nmse,rate,nmse))


def summary(data,chosen):
    items,keys = layout()
    modes = ('block','joint','reuse')
    y = {}
    for mode in modes:
        rows = chosen if mode=='reuse'else data
        y[mode] = np.array([scores(rows[i],point.rho,mode)for i,point in enumerate(items)])
    changed = np.array([chosen[i]['source']!=i for i in range(len(items))])
    same_power = np.array([items[i].dbm for i in range(len(items))])
    moved = np.array([chosen[i]['source']for i in range(len(items))])
    restored = (same_power[moved]!=same_power[:,None])
    means = {key:val.mean(2).tolist()for key,val in y.items()}
    se = {key:(val.std(2,ddof=1)/np.sqrt(val.shape[2])).tolist()for key,val in y.items()}
    stops = {}
    for name,a,b in [('main',0,390),('rear',390,450),('all',0,450)]:
        def join(key):
            return np.concatenate([data[i][key]for i in range(a,b)])
        n = join('joint_stop')
        loss = join('iterations')
        w,p,g = [join(x+'_residual')for x in ['w','phase','rotation']]
        t = join('restricted')
        row = dict(n=len(n),block_stop=int(join('block_stop').sum()),joint_stop=int(n.sum()),
                   joint_cap=int(((n==0)&(loss==360)).sum()),
                   joint_stall=int(((n==0)&(loss<360)).sum()),
                   misses=int((join('misses')>0).sum()),
                   restricted=int((t>0).sum()),rotation_miss=int((join('angle_misses')>0).sum()),
                   phase_miss=int((join('phase_misses')>0).sum()),
                   power=float(join('power_error').max()),modulus=float(join('modulus').max()),
                   box=float(join('box').max()),overlap=float(join('overlap').min()),
                   median_upper=[np.quantile(j,[.5,.9,1.]).tolist()for j in (w,p,g)],
                   replaced=int(changed[a:b].sum()),rescaled=int(restored[a:b].sum()),
                   block_gain=average(y['block'][a:b,0]-join('seeded').reshape(b-a,100)),
                   joint_gain=average(y['joint'][a:b,0]-y['block'][a:b,0]),
                   reuse_gain=average(y['reuse'][a:b,0]-y['joint'][a:b,0]))
        stops[name] = row
    pair_rows = []
    for group,(figures,grid) in GROUPS.items():
        if group=='range':
            continue
        for coordinate in grid:
            primary = keys[group,coordinate,'Rot+Rot']
            for scheme in tuple(STANDARD)[1:]:
                control = keys[group,coordinate,scheme]
                val = dict(group=group,x=coordinate,baseline=scheme)
                for mode in ('joint','reuse'):
                    value = y[mode][primary]-y[mode][control]
                    val[mode] = [paired(delta)for delta in value]
                pair_rows.append(val)
    return dict(keys=list(METRICS),means=means,se=se,stops=stops,
           replacements=changed.sum(1).tolist(),rescaled=restored.sum(1).tolist()),pair_rows


def rows_csv(header,values):
    out = io.StringIO()
    dest = csv.writer(out,lineterminator='\n')
    dest.writerow(header)
    for entry in values:
        dest.writerow([format(t,'.11g')if isinstance(t,float)else t for t in entry])
    return out.getvalue()


def deltas_csv(pairs):
    columns = ['axis','x','baseline','mode']
    for k in METRICS:
        columns.extend([k+'_gain',k+'_se',k+'_higher',k+'_lower'])
    rows = []
    for z in pairs:
        for m in ('joint','reuse'):
            rows.append([z['group'],z['x'],z['baseline'],m]+[v for pair in z[m]for v in pair])
    return rows_csv(columns,rows)


def panels(info,reference):
    _,keys = layout()
    output,summary = [],[]
    for group,(figures,grid) in GROUPS.items():
        if not figures or group=='weights':
            continue
        schemes = SWEEP if group=='range'else STANDARD
        for j,fig in enumerate(figures):
            raw = reference['figures'][str(fig)]
            need(list(grid)==raw['domain'] and tuple(raw['order'])==tuple(schemes),'panel identity')
            diffs = []
            for label in schemes:
                src = raw['series'][label]
                need(src['x']==list(grid),'published sweep points')
                for x,value in zip(grid,src['y'],strict=True):
                    i = keys[group,x,label]
                    v = [info['means'][name][i][j]for name in ('block','joint','reuse')]
                    se = [info['se'][name][i][j] for name in ('joint','reuse')]
                    output.append([fig,METRICS[j],group,x,label,i,value,*v,*se,v[1]-value,v[2]-value])
                    diffs.append(np.subtract(v,value))
            e = np.asarray(diffs)
            tolerance = float(np.ptp(raw['ticks'])*.00002)
            summary.append(dict(figure=fig,n=len(e),mae=np.mean(abs(e),0).tolist(),
                         tolerance=tolerance,in_reading_band=(abs(e)<=tolerance).sum(0).tolist()))
    need(len(output)==558,'Figs 2-16 paired readings')
    columns = ['figure','quantity','axis','x','scheme','id','paper','block','joint','reuse',
               'joint_se','reuse_se','joint_minus_paper','reuse_minus_paper']
    return rows_csv(columns,output),summary


def weights(info):
    points,keys = layout()
    out = []
    for x in GROUPS['weights'][1]:
        for scheme in STANDARD:
            idx = keys['weights',x,scheme]
            out.append([x,scheme,idx]+[v for m in ('block','joint','reuse')for v in info['means'][m][idx]])
    return rows_csv(['rho','scheme','id']+[mode+'_'+n for mode in ('block','joint','reuse')for n in METRICS],out)


def verify():
    data = tables()
    validate(data)
    chosen = reuse(data)
    assert_nested(data,chosen)
    info,pairs = summary(data,chosen)
    panels_csv,match = panels(info,json.loads(REFERENCE.read_bytes()))
    for file,test in [('panels.csv',panels_csv),('weights.csv',weights(info)),('paired.csv',deltas_csv(pairs))]:
        rows = csv.reader((HERE/file).read_text('utf8').splitlines())
        fresh = csv.reader(test.splitlines())
        for row,new in zip(rows,fresh,strict=True):
            for x,y in zip(row,new,strict=True):
                if x!=y:
                    need(abs(float(x)-float(y))<=1.e-8*max(1.,abs(float(y))),file)
    return info


if __name__=='__main__':
    print(json.dumps(verify()['stops'],indent=2))
