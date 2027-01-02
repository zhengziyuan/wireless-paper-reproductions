"""Restore the electronic stops on the two radius-limited corrections.

Use a shift in the Newton system instead of uniformly shortening its
solution. Compute exactly one such direction at the original angle probe.
"""
import argparse
from pathlib import Path
import numpy as np

from angle_inputs import HERE,controls,csv_rows,require,read
from angle_review import table,encode
from correction import diagnose,geometry,split_complex,restore,length
from direction_probe import AXES,high_precision
from field_check import receiver
from linear_check import RADIUS


def shifted(home,initial):
    r = initial['angles']
    cfg = initial['cfg']
    require(cfg[7]>0 and cfg[6]>0,'the two panels have free spins')
    m = int(cfg[0]*cfg[1])
    w = home['w']
    g0 = geometry(home)
    v = np.vstack((w.real,w.imag)).ravel(order='F')/np.linalg.norm(w)
    n = len(v)
    power = np.sqrt(10.**((cfg[4]-30)/10))
    phi = np.angle(home['phase'])
    def evaluate(u):
        x = v+u[:n]
        L = np.linalg.norm(x)
        x /= L
        z = x.reshape(2*m,-1,order='F')
        y = power*(z[:m]+1j*z[m:])
        t = np.exp(1j*(phi+u[n:n+36]/6.))
        a = r.copy()
        a[2::3] += u[-2:]
        p = dict(home,w=y,phase=t,angles=a)
        q = receiver(p,g0,a,{})
        g = q['gradient']
        d = g[:n]
        return p,q,np.r_[(d-x*(x@d))/L,g[n:n+36],g[-4],g[-1]]

    u = np.zeros(n+38)
    _,base,g = evaluate(u)
    h = 2.e-6
    J = np.empty((len(u),len(u)))
    for k in range(len(u)):
        e = np.zeros_like(u)
        e[k] = h
        J[:,k] = (evaluate(-e)[2]-evaluate(e)[2])/(2*h)
    values,U = np.linalg.eigh(.5*(J+J.T))
    D = np.maximum(values,1.e-3)
    coeff = U.T@g
    R = .95*(RADIUS-length(home,initial))
    require(R>0.,'remaining radius')
    low = 0.
    high = np.linalg.norm(g)/R
    if np.linalg.norm(coeff/D)<=R:
        high = 0.
    else:
        for _ in range(64):
            mid = (low+high)/2
            if np.linalg.norm(coeff/(D+mid))<=R:
                high = mid
            else:
                low = mid
    step = U@(coeff/(D+high))
    p,q,newg = evaluate(step)
    require(q['utility']>=base['utility'] and np.linalg.norm(step)<=R*(1.+1.e-10),'one bounded move')
    return p,dict(shift=high,radius=R,step=np.linalg.norm(step),
                  before=np.linalg.norm(g),after=np.linalg.norm(newg))


def process(folder=HERE,generate=False):
    controls0 = list(controls())
    stage = [v for v in csv_rows(HERE/'correction.csv') if v['stage']=='corrected']
    pending = {int(q['number']) for q in stage if q['clear']=='0'}
    require(len(pending)==2,'two failed first corrections')
    choices = [v for v in csv_rows(HERE/'directions.csv') if int(v['number']) in pending]
    saved = [None,None] if generate else read(folder/'bounded.json')
    outputs,rows = [],[]
    for a,b in zip(choices,saved,strict=True):
        k = int(a['number'])
        home = controls0[k-1][0]
        initial = dict(home,angles=np.array([float(a[key]) for key in AXES]))
        if generate:
            p,info = shifted(home,initial)
            outputs.append(dict(number=k,w=split_complex(p['w']),phase=split_complex(p['phase']),
                                angles=p['angles'],system=info))
        else:
            require(k==b['number'],'recovered key')
            p = dict(initial,w=restore(b['w']),phase=restore(b['phase']),angles=np.array(b['angles']))
        z = diagnose(home,initial,p,'bounded')
        z['decimal_gain'] = float(high_precision(p,p['angles'],60)-high_precision(home,home['angles'],60))
        require(abs(z['decimal_gain']-z['gain'])<1.e-8,'forward arithmetic')
        rows.append(z)
    combined = {int(r['number']):r for r in stage}
    for q in rows:
        if q['clear'] and q['decimal_gain']>0.:
            combined[q['number']] = q
    stats = dict(controls=len(combined),clear=sum(int(t['clear']) for t in combined.values()),
                 ordinary=sum(float(t['ordinary'])<=1.e-5 for t in combined.values()),
                 above_1e_6=sum(float(t['decimal_gain'])>1.e-6 for t in combined.values()))
    for key in ('step','side','ordinary','micro','tick','decimal_gain'):
        stats['max_'+key] = max(float(t[key]) for t in combined.values())
    stats['min_decimal_gain'] = min(float(t['decimal_gain']) for t in combined.values())
    if generate:
        folder.mkdir(parents=True,exist_ok=False)
        for name,b in [('bounded.json',encode(outputs)),('bounded.csv',table(rows)),
                       ('combined.json',encode(stats))]:
            with (folder/name).open('xb') as f:
                f.write(b)
    else:
        for r,t in zip(rows,csv_rows(folder/'bounded.csv'),strict=True):
            for k,v in r.items():
                tol = 1.e-12 if k in ('step','min_cos','decimal_gain') else 1.e-7
                same = v==t[k] if k=='stage' else abs(v-float(t[k]))<tol
                require(same,'bounded '+k)
        for k,x in read(folder/'combined.json').items():
            require(abs(stats[k]-x)<1.e-7,'combined '+k)
    return stats


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--new',type=Path)
    cli.add_argument('--check',type=Path,default=HERE)
    args = cli.parse_args()
    print(process(args.new or args.check,args.new is not None))
