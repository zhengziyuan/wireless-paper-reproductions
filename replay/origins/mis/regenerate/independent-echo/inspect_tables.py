"""Recompute the physical and trajectory coordinates used in all nine tables."""
import csv
import hashlib
import io

import numpy as np

import batch_inputs as direct
from batch_inputs import require
from inspect_run import CHARTS,DB,LAWS


def text(p):
    return p.read_text(encoding='utf8')


def hash_text(path):
    return hashlib.sha256(text(path).encode('utf8')).hexdigest()


def rows(root,stem,count):
    data = list(csv.DictReader(io.StringIO(text(root/'figures'/('echo-'+stem+'.csv')))))
    require(len(data)==count,stem+' table length')
    return data


def difference(a,b):
    a,b = np.asarray(a,float),np.asarray(b,float)
    require(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all(),'numeric inputs')
    return float(np.max(abs(a-b)))


def curve(root,law,tag,label,z):
    """Compare population means separately from the paths of the screening winners."""
    idx = z['short']['winner']
    names = ['minimum','epigraph','violation','best','penalty','multiplier_change','gradient','slack']
    high = 0.
    for figure in (5,6):
        short = rows(root,f'{figure:02d}',120)
        linear = rows(root,f'{figure:02d}-replayed',120)
        for pop in (False,True):
            h = z['average'] if pop else z['selected']
            require(h.shape==(30,8),'log-history shape')
            group = 'mean' if pop else 'history'
            q = [r for r in short if r['scale']==tag and r['group']==group]
            w = [r for r in linear if r['series']==label and r['group']==('mean' if pop else 'selected')]
            expected = '' if pop else str(idx)
            step = '' if pop else str(z['short']['raw'][idx%32][4])
            require(len(q)==len(w)==30 and all(
                int(r['outer'])==int(t['outer'])==i and r['selected_trial']==t['trial']==expected and
                r['peak_step']==step and int(t['count'])==(6000 if pop else 1)
                for i,(r,t) in enumerate(zip(q,w),1)),law+' trajectory order')
            high = max(high,difference([[r[k] for k in names] for r in q],h),
                       difference([[r[k+'_dB'] for k in names[:2]+['best']] for r in q],DB*h[:,[0,1,3]]))
            if pop:
                # The block sums store each start's linear quantity before averaging.
                u = z['linear'][:,figure-5]
            else:
                u = np.exp(h[:,1])
                if figure==6:
                    u = np.maximum(0.,u-np.exp(h[:,0]))
            v = np.log10(np.maximum(u,1.e-12)) if figure==6 else u
            raw = np.array([float(t['value']) for t in w])
            # A cancellation near zero in the direct subtraction can be large
            # on a log scale. Check the display transform of the actual CSV.
            display = np.log10(np.maximum(raw,1.e-12)) if figure==6 else raw
            high = max(high,difference(raw,u),difference([t['display'] for t in w],display))
            if pop or figure==5:
                high = max(high,difference([t['display'] for t in w],v))
    require(high<1.e-7,law+' curve coordinates')
    return high


def quadratic():
    def phi(n):
        i,j = np.indices((n,n))
        return (np.pi/12.) * (i*i+j*j).ravel()
    az = np.deg2rad(np.tile([0.,45.,90.],3))
    polar = np.deg2rad(np.repeat([30.,50.,70.],3))
    v = 4.*np.sin(polar)[:,None] * np.column_stack((np.cos(az),np.sin(az)))
    u = np.floor(v+0.5+1.e-13).astype(int)
    return np.r_[-phi(20),phi(16)],5*u[:,0]+u[:,1]


def grid(panels):
    """One-degree field maximum with both seam samples, by direct summation."""
    r,c = np.indices((20,20)).reshape(2,-1)
    az = np.deg2rad(np.arange(-180,181))
    base = np.cos(az[:,None])*r + np.sin(az[:,None])*c
    out = []
    for first in range(0,91,4):
        polar = np.deg2rad(np.arange(first,min(first+4,91)))
        arg = (2j*np.pi/3.) * np.sin(polar)[:,None,None] * base
        out.append(abs(panels @ np.exp(arg.reshape(-1,400)).T)**2)
    return np.hstack(out).reshape(9,91,361)


def maps(root,law,tag,z):
    champion = z['champion']
    screen = z['short']
    setups = [('02',None,*quadratic()),
              ('03-screen',screen['winner'],screen['phases'],screen['best_certificate']['schedule']),
              ('03',champion['trial'],champion['x'],champion['slots'])]
    peak_error = 0.
    minimum = {}
    for stem,trial,x,slots in setups:
        slots = np.asarray(slots)
        F,V,_ = direct.fields(np.asarray([x]),retain=True)
        field = F[0][:,slots]
        one = abs(np.diag(field))**2
        power = direct.COEFFICIENT[law]*abs(field)**4
        interference = np.sum((1.-np.eye(9))*power,axis=0)
        snr = DB*np.log(np.diag(power))
        sinr = snr - DB*np.log1p(interference)
        minimum[stem] = float(np.min(sinr))
        q = [r for r in rows(root,stem,18) if r['scale']==tag]
        require(len(q)==9 and all(int(r['target'])==i and int(r['slot'])==slots[i] and
                int(r['row'])*5+int(r['column'])==slots[i] and int(float(r['azimuth']))==(i%3)*45 and
                int(float(r['polar']))==30+(i//3)*20 and r['trial']==('' if trial is None else str(trial))
                for i,r in enumerate(q)),stem+' map order')
        for key,value in [('snr_dB',snr),('sinr_dB',sinr),('interference_over_noise',interference)]:
            peak_error = max(peak_error,difference([r[key] for r in q],value))
        if stem=='03-screen':
            continue
        samples = grid(V[0,slots])
        peak = np.max(samples,axis=(1,2))
        g = [r for r in rows(root,stem+'-gain',18) if r['scale']==tag]
        require(len(g)==9 and all(int(r['target'])==i and int(r['slot'])==slots[i] and
                int(r['grid_samples'])==361*91 and r['trial']==q[i]['trial']
                for i,r in enumerate(g)),'gain map order')
        loc = [(int(r['peak_polar']),180+int(r['peak_azimuth'])) for r in g]
        require(all(0<=i<=90 and 0<=j<=360 and samples[k,i,j]>=peak[k]*(1.-2.e-12)
                    for k,(i,j) in enumerate(loc)),stem+' sampled peak positions')
        for key,value in [('peak_power',peak),('target_power',one),('sinr_dB',sinr),
                          ('relative_gain_dB',DB*np.log(one/peak))]:
            peak_error = max(peak_error,difference([r[key] for r in g],value))
    require(peak_error<1.e-7,law+' map coordinates')
    return peak_error,minimum


def inspect_tables(root,z):
    checks = {}
    for law,tag,label in zip(LAWS,('single_PRI','archive'),('Single PRI','Recovered'),strict=True):
        q = z['data'][law]
        error,values = maps(root,law,tag,q)
        checks[law] = dict(map_max_abs=error,minimum_sinr_db=values,
                           trajectory_max_abs=curve(root,law,tag,label,q))
    charts = {name:hash_text(root/'figures'/name) for name in CHARTS}
    require(len(charts)==23,'all 23 chart files')
    return checks,charts
