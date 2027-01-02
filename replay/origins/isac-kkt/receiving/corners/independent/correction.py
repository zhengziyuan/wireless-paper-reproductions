"""Can the electronic controls be made consistent with the seven angle probes?

For each probe, fix both panel normals. Retract the digital beam to its
power sphere, move unit phases and allow the two in-plane spins to adjust.
Use a bounded local correction, leaving the archive and figures untouched.
"""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np

from angle_inputs import HERE,controls,csv_rows,read,require
from angle_review import table,encode
from field_check import panel,receiver
from direction_probe import high_precision,AXES
from linear_check import RADIUS


def geometry(p):
    return [panel(p,j) for j in range(1+int(p['cfg'][7]>=0))]


def limits(p):
    return np.repeat(np.maximum(p['cfg'][6:8],0.),3)*(np.pi/180.)


def length(home,p):
    power = 10.**((p['cfg'][4]-30)/10)
    dw = np.linalg.norm(p['w']-home['w'])/np.sqrt(power)
    dp = np.linalg.norm(np.angle(p['phase']*home['phase'].conj()))*6.
    da = np.linalg.norm(p['angles']-home['angles'])
    return np.sqrt(dw**2+dp**2+da**2)


def polish(home,initial):
    """At most four accepted Newton corrections. All evaluations use the receiver."""
    cfg = initial['cfg']
    geom = geometry(initial)
    m = int(cfg[0]*cfg[1])
    root = np.sqrt(10.**((cfg[4]-30)/10))
    W = initial['w']
    v = np.vstack((W.real,W.imag)).ravel(order='F')/np.linalg.norm(W)
    phase = initial['phase']
    d = len(v)
    n = d+(36 if cfg[7]>=0 else 0)
    spins = np.flatnonzero(limits(initial)>0)
    spins = spins[spins%3==2]
    u = np.zeros(n+len(spins))
    bounds = limits(initial)
    require(np.all(bounds[spins]-abs(initial['angles'][spins])>.001),'free spin neighborhood')

    def score(step):
        a = v+step[:d]
        a_norm = np.linalg.norm(a)
        a = a/a_norm
        z = a.reshape(2*m,-1,order='F')
        w = (z[:m]+1j*z[m:])*root
        p = np.exp(1j*(np.angle(phase)+step[d:n]/6.)) if n>d else phase
        r = initial['angles'].copy()
        r[spins] += step[n:]
        control = dict(initial,w=w,phase=p,angles=r)
        q = receiver(control,geom,r,{})
        g = q['gradient']
        raw = g[:d]
        reduced = np.r_[(raw-(a@raw)*a)/a_norm,g[d:n],g[-6+spins]]
        return control,q,reduced

    z,state,g = score(u)
    path = []
    for iteration in range(4):
        if np.linalg.norm(g)<=2.e-7:
            break
        # Symmetric differences of the reduced gradient. The eigenvalue
        # floor regularizes flat beam and phase symmetries.
        h = 2.e-6
        H = np.empty((len(g),len(g)))
        for j in range(len(g)):
            e = np.zeros_like(g)
            e[j] = h
            H[:,j] = (score(u-e)[2]-score(u+e)[2])/(2*h)
        H = .5*(H+H.T)
        values,vectors = np.linalg.eigh(H)
        direction = vectors@((vectors.T@g)/np.maximum(values,1.e-3))
        require(g@direction>0.,'ascent direction')
        radius = max(0.,RADIUS-length(home,z))
        direction *= min(1.,.95*radius/np.linalg.norm(direction))
        found = False
        for j in range(16):
            proposal = u+direction*2.**(-j)
            a,b,newg = score(proposal)
            if (length(home,a)>RADIUS or b['overlap']<=1.e-14 or b['square']<=1.e-20 or
                b['cosine']<=1.e-9 or b['utility']<state['utility'] or
                abs(a['angles']).max()>np.pi/2):
                continue
            if np.linalg.norm(newg)>=np.linalg.norm(g):
                continue
            path.append([iteration+1,j,float(np.linalg.norm(newg)),float(b['utility'])])
            z,state,g,u = a,b,newg,proposal
            found = True
            break
        if not found:
            break
    return z,path


def cone(M,g,b):
    """Enumerate at most two independent ray normals per moving panel.

    None of the seven checks is on a mechanical limit. Ray normals have
    zero third component, so a minimum has a support of size at most two.
    """
    best = []
    for j in range(3):
        for idx in combinations(range(len(M)),j):
            B = M[list(idx)].T
            if j==0:
                x = np.empty(0)
            else:
                x,_,rank,_ = np.linalg.lstsq(B,g,rcond=2.e-13)
                if rank<j or min(x)<0.:
                    continue
            r = g-B@x
            if np.max(M@r,initial=0.)>1.e-8*max(1.,np.linalg.norm(g)):
                continue
            best.append((np.linalg.norm(r),b[list(idx)]@x))
    require(best,'angular projection')
    low = min(a for a,_ in best)
    return min((v for v in best if v[0]<=low+1.e-12),key=lambda v:v[1])


def diagnose(home,initial,p,stage):
    geom = geometry(p)
    r = p['angles']
    cfg = p['cfg']
    bound = limits(p)
    q = receiver(p,geom,r,{})
    origin = receiver(home,geom,home['angles'])
    require(cfg[3]==0 and np.all(abs(r)<=bound) and q['overlap']>1.e-14 and q['square']>1.e-20
            and q['cosine']>1.e-9 and np.array_equal(q['signs'],origin['signs']),'same signed branch')
    require(np.array_equal(r[[0,1,3,4]],initial['angles'][[0,1,3,4]] if stage!='home'
                           else home['angles'][[0,1,3,4]]),'panel normals held fixed')
    power = 10.**((cfg[4]-30)/10)
    power_error = abs(np.linalg.norm(p['w'])**2-power)
    modulus = np.max(abs(abs(p['phase'])-1))
    distance = length(home,p)
    require(distance<=RADIUS and power_error<1.e-10 and modulus<1.e-10,'control feasibility')
    g = q['gradient'][-6:]
    branch = 0.
    charge = 0.
    for j in range(len(geom)):
        sl = slice(3*j,3*j+3)
        if bound[sl.start]==0:
            continue
        require(np.all(abs(r[sl])<bound[sl]),'interior mechanical angles')
        e = q['edges']
        cut = e[e[:,0]==j+1]
        M = (1.-2.*cut[:,3:4])*cut[:,4:]
        residual,slack = cone(M,g[sl],abs(cut[:,2]))
        branch += residual**2
        charge += slack
    branch = np.sqrt(branch)
    floor = max(q['w_residual'],q['phase_residual'])
    ordinary = max(floor,np.linalg.norm(g[bound>0.]))
    side = max(floor,branch,charge)
    probes = []
    valid = 0
    for length0 in (2.e-7,np.pi/18000.):
        best = 0.
        for i in np.flatnonzero(bound):
            for sign in (1,-1):
                new = r.copy()
                new[i] = np.clip(new[i]+sign*length0,-bound[i],bound[i])
                f = receiver(p,geom,new)
                if (new[i]!=r[i] and f['cosine']>1.e-9 and f['overlap']>1.e-14 and f['square']>1.e-20):
                    valid += 1
                    best = max(best,f['utility']-q['utility'])
        probes.append(best)
    return dict(number=p['number'],id=p['setting'],seed=p['seed'],stage=stage,step=distance,
                power_error=power_error,modulus=modulus,min_cos=q['cosine'],eligible_probes=valid,
                rate=q['rate'],nmse=q['nmse'],utility=q['utility'],gain=q['utility']-origin['utility'],
                w_residual=q['w_residual'],phase_residual=q['phase_residual'],ordinary=ordinary,branch=branch,
                slack=charge,side=side,micro=probes[0],tick=probes[1],
                clear=int(side<=1.e-5 and max(probes)<=1.e-6))


def split_complex(z):
    return [z.real.tolist(),z.imag.tolist()]


def restore(a):
    return np.asarray(a[0])+1j*np.asarray(a[1])


def process(folder=HERE,generate=False):
    packets = list(controls())
    rows = csv_rows(HERE/'directions.csv')
    saved = [None]*len(rows) if generate else read(folder/'corrected.json')
    checks,outputs = [],[]
    for row,old in zip(rows,saved,strict=True):
        home,_,_ = packets[int(row['number'])-1]
        q = dict(home,angles=np.array([float(row[j]) for j in AXES]))
        if generate:
            z,path = polish(home,q)
            outputs.append(dict(number=q['number'],w=split_complex(z['w']),phase=split_complex(z['phase']),
                                angles=z['angles'],trace=path))
        else:
            require(old['number']==q['number'] and len(old['trace'])<=4,'authoritative starting control')
            z = dict(q,w=restore(old['w']),phase=restore(old['phase']),angles=np.array(old['angles']))
        start = high_precision(home,home['angles'],60)
        for tag,p in [('home',home),('probe',q),('corrected',z)]:
            a = diagnose(home,q,p,tag)
            g = float(high_precision(p,p['angles'],60)-start)
            require(abs(g-a['gain'])<1.e-8,'direct scalar propagation')
            a['decimal_gain'] = g
            checks.append(a)
    picked = checks[2::3]
    stats = dict(controls=len(picked),min_gain=min(r['decimal_gain'] for r in picked),
                 max_gain=max(r['decimal_gain'] for r in picked),
                 above_1e_6=sum(r['decimal_gain']>1.e-6 for r in picked),
                 max_step=max(r['step'] for r in picked),
                 max_side=max(r['side'] for r in picked),
                 max_ordinary=max(r['ordinary'] for r in picked),
                 max_probe=max(max(r['micro'],r['tick']) for r in picked),
                 absolute_gap=max(abs(r['gain']-r['decimal_gain']) for r in checks),
                 side=sum(r['side']<=1.e-5 for r in picked),
                 ordinary=sum(r['ordinary']<=1.e-5 for r in picked),
                 clear=sum(r['clear'] for r in picked),
                 no_loss=sum(r['decimal_gain']>=q['decimal_gain'] for r,q in zip(picked,checks[1::3],strict=True)))
    if generate:
        folder.mkdir(parents=True,exist_ok=False)
        for name,b in [('corrected.json',encode(outputs)),('correction.csv',table(checks)),
                       ('correction.json',encode(stats))]:
            with (folder/name).open('xb') as f:
                f.write(b)
    else:
        for a,b in zip(checks,csv_rows(folder/'correction.csv'),strict=True):
            for k,v in a.items():
                tol = 1.e-12 if k in ('min_cos','decimal_gain','step') else 1.e-7
                same = v==b[k] if k=='stage' else abs(v-float(b[k]))<tol
                require(same,'corrected '+k)
        for k,x in read(folder/'correction.json').items():
            require(abs(x-stats[k])<1.e-7,'summary '+k)
    return stats


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--check',type=Path,default=HERE)
    cli.add_argument('--new',type=Path)
    args = cli.parse_args()
    print(process(args.new or args.check,args.new is not None))
