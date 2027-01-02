"""A common phase and nine fixed stops for both noise laws and all test powers."""
from fractions import Fraction as Fr
from math import log10, log, isclose
import echo_step

from sense import METHODS, BOUNDS, _need, _curve, _reduce, _eta, _REF, _compare, _replay

SMOOTH = (.05, .0125, .003125, .00078125, .0001953125, .000048828125)
STEPS = 160
_SUM_TOL = 3.e-6


def knots(pool):
    """Exact breakpoints with respect to the stored binary64 powers."""
    probes = []
    for law in METHODS:
        a,b = (Fr(1./_eta(x,law)) for x in reversed(BOUNDS))
        pieces = _reduce(_curve(c['echo'],i,a,b) for i,c in enumerate(pool))
        grid = [(p,u) for p,q,u in pieces]+[(b,pieces[-1][2])]
        for z,line in grid:
            y = line[0]*z+line[1]
            probes.append((law,z,y))
    return probes


def _dbm(law,z):
    return 30.-10.*log10(float(z)*_REF[law])


def fixed(echo,probes,stops=None):
    """Exact maximization of a fixed control's relative loss on each cell."""
    signal = [[Fr(v) for v in row] for row in echo]
    total = list(map(sum,zip(*signal,strict=True)))
    choices = []
    worst = {}
    for k,line in enumerate(signal):
        at = []
        for j,s in enumerate(line):
            if not s or stops is not None and j!=stops[k]:
                continue
            other = total[j]-s
            # At this stop, the other eight targets contribute in the same slot.
            by_law = {name:max(((z+other)/(s*y),z) for law,z,y in probes if law==name)
                      for name in METHODS}
            at.append((max(t[0] for t in by_law.values()),j,by_law))
        _need(at,'a usable fixed stop')
        _,position,parts = min(at,key=lambda t:(t[0],t[1]))
        choices.append(position)
        for name,(ratio,z) in parts.items():
            point = (ratio,k,z)
            if name not in worst or point>worst[name]:
                worst[name] = point
    records = {}
    for name,(ratio,k,z) in worst.items():
        records[name] = dict(gap_db=10.*log10(float(ratio)),target=k,
                             stop=choices[k],power_dbm=_dbm(name,z))
    return dict(stops=choices,by_law=records,
                worst_db=max(t['gap_db'] for t in records.values()))


def _search(law,probes,pool,temperatures=SMOOTH):
    import numpy as np
    from scipy.optimize import minimize
    z = np.array([float(p) for _,p,_ in probes])
    y = np.array([float(t) for _,_,t in probes])
    cols = np.arange(9)

    def measure(x):
        v,t = law.angles(x)
        echo = abs(law.response(v,t))**4
        I = law.opponents@echo
        scores = (z[None,None,:]+I[:,:,None])/(echo[:,:,None]*y)
        stops = np.argmin(scores.max(axis=-1),axis=-1)
        return float(np.log(scores[cols,stops,:].max())),stops,echo

    def fun(x,stops,tau):
        v,t = law.angles(x)
        W = np.broadcast_to(v,(9,400)).copy()
        cells = law.idx[stops]
        W[cols[:,None],cells] *= t
        F = W@law.A.T
        power = abs(F)**2
        wanted = power.diagonal()
        I = (power**2*law.opponents).sum(axis=1)
        denominator = z+I[:,None]
        gap = np.log(denominator)-2.*np.log(wanted[:,None])-np.log(y)
        peak = gap.max()
        weights = np.exp((gap-peak)/tau)
        mass = weights.sum()
        weights /= mass
        # In a slot, a desired echo and the other eight have opposite signs.
        coef = power*(weights/denominator).sum(axis=1)[:,None]
        coef[cols,cols] = -weights.sum(axis=1)/wanted
        grad = -4.*np.imag(W*((coef*F.conj())@law.A))
        joined = np.r_[grad.sum(axis=0),grad[cols[:,None],cells].sum(axis=0)]
        return float(peak+tau*np.log(mass)),joined

    def directional(x,stops):
        test = np.random.default_rng(314159)
        tau = .05
        _,g = fun(x,stops,tau)
        errors = []
        for _ in range(3):
            d = test.standard_normal(len(x))
            d /= np.linalg.norm(d)
            h = 1.e-5
            fd = (fun(x+h*d,stops,tau)[0]-fun(x-h*d,stops,tau)[0])/(2*h)
            errors.append(float(abs(fd-g@d)/max(1.,abs(g@d),abs(fd))))
        _need(max(errors)<_SUM_TOL,'smoothed derivative')
        return max(errors)

    records = []
    for start,cmd in enumerate(pool):
        x = np.asarray(cmd['phase'])
        old,idx,_ = measure(x)
        initial = old
        error = directional(x,idx)
        trail = []
        for tau in temperatures:
            r = minimize(fun,x,args=(idx,tau),jac=True,method='L-BFGS-B',
                         options=dict(ftol=1.e-14,gtol=1.e-8,maxls=35,maxiter=STEPS))
            _need(np.isfinite(r.x).all() and np.isfinite(r.jac).all(),'finite solver return')
            value,stops,_ = measure(r.x)
            change = int(np.sum(stops!=idx))
            take = value < old
            if take:
                x,old,idx = r.x,value,stops
            trail.append(dict(tau=tau,iterations=int(r.nit),code=int(r.status),calls=int(r.nfev),
                     grad_inf=float(np.abs(r.jac).max()),swaps=change,retained=take,
                     trial_db=10.*value/log(10.),after_db=10.*old/log(10.)))
        _,_,echo = measure(x)
        proof = fixed(echo.tolist(),probes)
        _need(abs(proof['worst_db']-10.*old/log(10.))<1.e-7,'rescore fixed design')
        records.append(dict(start=start,initial_db=10.*initial/log(10.),
                            difference_check=error,trail=trail,phase=x.tolist(),
                            echo=echo.tolist(),proof=proof))
    return records


def train(pool,scene):
    from sensing import Echo
    probes = knots(pool)
    benchmarks = [fixed(w['echo'],probes) for w in pool]
    reference = min(range(len(pool)),key=lambda i:benchmarks[i]['worst_db'])
    runs = _search(Echo(scene),probes,pool)
    chosen = min(range(len(runs)),key=lambda i:runs[i]['proof']['worst_db'])
    chord = echo_step.endpoints(probes)
    final = dict(start=chosen,stage='smooth',proof=runs[chosen]['proof'])
    if chord['used']:
        for i,source in enumerate(runs):
            correction,echo = echo_step.refine(Echo(scene),source,chord)
            proof = fixed(echo,probes,source['proof']['stops'])
            echo_step.assess(correction,proof['worst_db'],source['proof']['worst_db'])
            source['correction'] = dict(record=correction,echo=echo,proof=proof)
            if proof['worst_db']<final['proof']['worst_db']:
                final = dict(start=i,stage='newton',proof=proof)
            if not correction['positive_tangent']:
                retry = echo_step.continue_search(Echo(scene),source,chord)
                source['continuation'] = retry
                if retry['status']=='computed':
                    second = fixed(retry['echo'],probes,source['proof']['stops'])
                    retry['proof'] = second
                    echo_step.assess(retry['record'],second['worst_db'],
                                     min(source['proof']['worst_db'],proof['worst_db']))
                    if second['worst_db']<final['proof']['worst_db']:
                        final = dict(start=i,stage='continuation',proof=second)
    return dict(knot_count=len(probes),fixed_reference=benchmarks,reference_index=reference,
                trials=runs,selected=chosen,chord=chord,final=final)


def validate(pool,record):
    probes = knots(pool)
    _need(record['knot_count']==len(probes),'envelope vertices')
    baseline = [fixed(w['echo'],probes) for w in pool]
    _compare(record['fixed_reference'],baseline)
    index = min(range(len(baseline)),key=lambda i:baseline[i]['worst_db'])
    _need(index==record['reference_index'],'best unchanged phase')
    trials = record['trials']
    _need(len(pool)==len(trials),'one trial per design')
    for i,r in enumerate(trials):
        _need(i==r['start'] and 0<=r['difference_check']<_SUM_TOL,'gradient')
        _need(isclose(r['initial_db'],baseline[i]['worst_db'],abs_tol=1.e-7),'initial state')
        _need(len(r['trail'])==len(SMOOTH),'stage count')
        prev = r['initial_db']
        for tau,t in zip(SMOOTH,r['trail'],strict=True):
            _need(t['tau']==tau and 0<=t['iterations']<=STEPS and
                  t['code'] in (0,1,2) and t['calls']>=1 and
                  0<=t['swaps']<=9 and t['grad_inf']>=0.,'stage')
            if t['retained']:
                _need(t['trial_db']<=prev and t['trial_db']==t['after_db'],'retained')
            else:
                _need(t['trial_db']>=prev and t['after_db']==prev,'discarded')
            prev = t['after_db']
        actual = _replay(r['phase'])
        for F,G in zip(r['echo'],actual,strict=True):
            for a,b in zip(F,G,strict=True):
                _need(a>0. and isclose(a,b,abs_tol=2.e-9,rel_tol=3.e-8),'dense rescore')
        proof = fixed(r['echo'],probes)
        _compare(r['proof'],proof)
        _need(abs(proof['worst_db']-prev)<1.e-7,'final score')
    j = min(range(len(trials)),key=lambda i:trials[i]['proof']['worst_db'])
    _need(j==record['selected'] and trials[j]['proof']['worst_db']<=
          baseline[index]['worst_db']+1.e-7,'true loss improvement')
    info = echo_step.endpoints(probes)
    _compare(record['chord'],info)
    final = dict(start=j,stage='smooth',proof=trials[j]['proof'])
    for i,r in enumerate(trials):
        _need(('correction' in r)==info['used'],'chord applicability')
        if not info['used']:
            continue
        z = r['correction']
        actual = _replay(z['record']['phase'])
        for F,G in zip(z['echo'],actual,strict=True):
            for a,b in zip(F,G,strict=True):
                _need(a>0. and isclose(a,b,abs_tol=2.e-9,rel_tol=3.e-8),'corrected field')
        proof = fixed(z['echo'],probes,r['proof']['stops'])
        _compare(z['proof'],proof)
        echo_step.verify(z['record'],r,info,proof['worst_db'])
        if proof['worst_db']<final['proof']['worst_db']:
            final = dict(start=i,stage='newton',proof=proof)
        _need(('continuation' in r)==(not z['record']['positive_tangent']),'continuation')
        if 'continuation' in r:
            q = r['continuation']
            _need(q['status'] in ('computed','rank','projection'),'secondary status')
            if q['status']=='computed':
                actual = _replay(q['record']['phase'])
                for F,G in zip(q['echo'],actual,strict=True):
                    for a,b in zip(F,G,strict=True):
                        _need(a>0. and isclose(a,b,abs_tol=2.e-9,rel_tol=3.e-8),'continued field')
                second = fixed(q['echo'],probes,r['proof']['stops'])
                _compare(q['proof'],second)
                echo_step.verify_continuation(q['record'],r,info,second['worst_db'])
                if second['worst_db']<final['proof']['worst_db']:
                    final = dict(start=i,stage='continuation',proof=second)
    _compare(record['final'],final)
