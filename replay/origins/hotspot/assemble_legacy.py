"""Pool saved values by their actual physical parameters. Never fill in a missing trial."""
import hashlib
import json
import math
import collections
import numpy as np
from read_legacy import series, need, basic, peak
from scipy.io import loadmat


def key(q):
    # Keep LoS geometry separate even if two runs have the same user count.
    return {k:q[k].tolist() for k in ('pos_array','pos_user','pos_RIS','pos_unit','bore_sight')}


def cell(r):
    p=r['parameters']
    return dict(layout=r['layout'],U=int(p['U']),M=int(p['M']),satellite=p['satellite'],
                cascade=p['cas_PL'],power=p['P_T'],protected=p['protected'],ground=p['ground'])


def moments(x):
    a=list(map(float,x))
    return dict(n=len(a),total=math.fsum(a),square=math.fsum(y*y for y in a))


def data_packets(files):
    for file in files:
        z=loadmat(file)
        for k in range(sum(not j.startswith('__')for j in z)):
            item=z['case'+str(k+1)][0,0]
            yield {name:item[name]for name in item.dtype.names}


def aggregate(packets,rows,other):
    tables=[];layouts=[];seen=collections.defaultdict(set)
    for q,base,a in zip(packets,rows,other,strict=True):
        values=basic(q)
        need(all(values[k]==base[k]for k in values),'input unchanged')
        v=key(q)
        if v not in layouts:layouts.append(v)
        r=dict(base,layout=layouts.index(v))
        p=r['parameters']
        need(max(r['geometry'])<=1.e-7 and r['ground_error']<1.e-10 and
             r['satellite_error']<1.e-10 and r['attenuation_error']<1.e-10,'channel reconstruction')
        need(p['ground']==p['k_r'] and p['k']==p['K'],'ground coefficient and overwritten index')
        s=cell(r)
        ident=json.dumps(s,sort_keys=True)
        r['samples']={}
        mat=np.zeros(4)
        counts=[0]*3;widths=[0]*3
        for scheme,y in series(q):
            need(np.isfinite(y).all(),'finite histories')
            j=['AO','NoRIS','RandRIS'].index(scheme)
            counts[j],widths[j]=y.shape
            if j==0:
                need(y.shape[1] in (40,200),'two entries per iteration')
                stops=[(0,40,'AO20')]
                if y.shape[1]==200:stops.append((1,200,'AO100'))
            else:
                need(y.shape[1] in (1,20),'baseline entry count')
                stops=[(1+j,y.shape[1],scheme+str(y.shape[1]))]
            for idx,t,label in stops:
                raw=y[:,t-1]
                mat[idx]=math.fsum(map(float,raw))
                pool=seen[ident,label]
                take=[]
                for i,line in enumerate(y[:,:t]):
                    code=hashlib.sha256(np.ascontiguousarray(line,dtype='<f8').tobytes()).digest()
                    if code not in pool:
                        take.append(i)
                        pool.add(code)
                chosen=raw[take]
                z=dict(total=mat[idx],size=len(raw),**moments_tag(chosen))
                if not j:
                    yy=y[take,:t]
                    # A fixed prefix may have small downward steps, including after SDR rounding.
                    z['declining_steps']=int(np.sum(np.diff(yy,axis=1)<-1.e-6))
                    z['largest_decline']=float(max(0.,-np.diff(yy,axis=1).min())) if len(take) else 0.
                    z['last_pairs']=int(np.sum(abs(yy[:,-1]-yy[:,-3])<1.e-4*np.maximum(1.,abs(yy[:,-3]))))
                r['samples'][label]=z
        need(a['counts']==counts and a['widths']==widths,'history dimensions')
        b=r['beam']
        expected=[b[k]for k in ('power','margin','rate','gap')] if 'rate' in b else []
        need(len(expected)==len(a['beam']),'numerical beam available')
        observed=[abs(a['sat']-p['satellite']),abs(a['ground']-p['ground']),peak(np.asarray(a['errors'])[:2]),
                  abs(a['errors'][2]-b['channel_error']),abs(a['errors'][3]-b['phase_error']),
                  peak(mat-np.array(a['totals'])),peak(np.array(expected)-a['beam'])if expected else 0.]
        need(max(observed)<1.e-8,'native replay')
        r['native_gaps']=observed
        r['loop']=int(q['channel_realizaitons'].item())
        r['in_progress']=r['loop']>counts[0]
        r['at']=int(q['iteration_time'].item())if 'iteration_time'in q else None
        tables.append(r)
    return dict(layouts=layouts,records=tables)


def moments_tag(chosen):
    return dict(unique=moments(chosen))
