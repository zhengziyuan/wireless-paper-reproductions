"""Pair each bound with nonnegative measured margins or the original beam."""
from pathlib import Path
import argparse
import csv
import io
import json
import numpy as np

from support import entries, recompute, finish, Support
from solid import HERE, Moments, NOISE, need, pack
from covariance import recover, slack, lower_bound
from redesign import extract, read


def decode(x):
    return (np.asarray(x[0])+1j*np.asarray(x[1])).reshape(4,6)


def correction(A, rhs):
    """Project zero onto up to four tangent half spaces."""
    best = None
    length = np.inf
    n = len(A)
    for mask in range(1,1<<n):
        ii = [j for j in range(n) if mask >> j & 1]
        x = np.linalg.lstsq(A[ii],rhs[ii],rcond=1.e-14)[0]
        norm = np.linalg.norm(x)
        if norm < length and np.all(A@x-rhs >= -1.e-15-1.e-10*abs(rhs)):
            best = x
            length = norm
    return best


def project(obj, w, cushion, relative=False):
    """Restore the received powers on the unit Frobenius sphere."""
    ref = np.array(obj.entry['sinr'] + obj.entry['marks'])
    positive = ref>0.
    scale = np.maximum(1.,ref)
    # A near-zero service threshold can be many orders of magnitude
    # below an absolute cushion. Keep the nominal threshold itself intact.
    guard = np.minimum(scale,1000.*ref) if relative else scale
    target = np.where(positive,ref+cushion*guard,0.)
    A = np.vstack((obj.link,obj.spots))
    x = w/np.linalg.norm(w)
    for _ in range(15):
        delta = slack(obj,x)
        if np.all(delta[positive]>=cushion*.25*(guard/scale)[positive]) and np.all(delta>=0.):
            return x
        y = A.conj() @ x
        val = (abs(y)**2).sum(axis=1)
        J = A[:,:,None]*y[:,None,:]
        for i in range(2):
            g = target[i] / (1.+target[i])
            J[i] *= -g
            J[i,:,i] += A[i]*y[i,i]
            val[i] = abs(y[i,i])**2-g*(val[i]+NOISE)
        val[2:] -= target[2:]
        J *= 2.
        J -= (J.conj()*x).real.sum(axis=(1,2))[:,None,None] * x
        J = J.reshape(4,-1)
        G = np.hstack((J.real,J.imag))
        size = np.maximum(np.linalg.norm(G,axis=1),1.e-16)
        d = correction(G[positive]/size[positive,None],-val[positive]/size[positive])
        if d is None or np.linalg.norm(d)>1.e-3:
            break
        x += (d[:w.size]+1j*d[w.size:]).reshape(w.shape)
        x /= np.linalg.norm(x)
    return None


def choose(obj, rule, item, relax):
    base = obj.original
    W = decode(item['design'])
    floors = np.array(obj.entry['sinr']+obj.entry['marks'])
    best = rule.evaluate(base)['error']
    keep = 'reference' if np.array_equal(W,base) else 'kept_reference'
    answer = base,keep
    candidates = [(W,False)]
    if relax.alternate is not None:
        X = recover(obj,relax.alternate)
        candidates.append((X,True))
    for beam,other in candidates:
        if np.array_equal(beam,base):
            continue
        def try_beam(x,reason):
            nonlocal best,answer
            if x is None:
                return
            score = rule.evaluate(x)['error']
            if score<=best and min(slack(obj,x))>=0.:
                answer = x,'dual_recovery' if other else reason
                best = score
        margins = slack(obj,beam)
        if np.all(margins>=0.) and np.all(margins[floors>0.]>=3.e-13):
            try_beam(beam,'already_safe')
        else:
            for relative in (False,True):
                for allowance in (2.e-11,3.e-12,5.e-13):
                    try_beam(project(obj,beam,allowance,relative),
                             'scaled_correction' if relative else 'corrected')
    return answer


def match(obj, rule, starting):
    """Search directly on the normalized complex beam for a narrow bracket.

    This is optional. Only the checked physical beam or a new support
    certificate survives. The optimizer's status has no bearing on the bound.
    """
    from scipy.optimize import minimize
    from solid import vector, hermitian, SUPPORT
    n=starting.size
    initial=starting.copy()
    def split(x):
        return (x[:n]+1j*x[n:]).reshape(4,6)

    def join(w):
        return np.concatenate([w.real,w.imag],axis=-1)

    def flatten(w):
        return join(w.reshape(w.shape[:-2]+(n,)))

    def objective(x):
        W=split(x)
        z=vector(W@W.conj().T)
        c=rule.focus@z
        den=rule.gram@z
        h=z@den
        scale=-100./np.sqrt(SUPPORT*h)
        g=hermitian(rule.focus-c*den/h)
        return (c*scale,flatten((2.*scale*g)@W))

    A=np.vstack((obj.link,obj.spots))
    floors=np.array(obj.entry['sinr']+obj.entry['marks'])
    active=floors>0
    target=floors*(1.+5.e-13)
    target[:2]=target[:2]/(1.+target[:2])
    rows=np.sum(abs(A)**2,axis=1)
    size=np.maximum(np.maximum(rows,target*np.array([NOISE,NOISE,1.,1.])),1.e-20)

    def constraints(x):
        W=split(x)
        p=np.vdot(W,W).real
        a=A.conj()@W
        b=A[:,:,None]*a[:,None,:]
        v=(abs(a)**2).sum(axis=1)
        for j in range(2):
            v[j]=abs(a[j,j])**2-target[j]*(v[j]+NOISE*p)
            b[j]*=-target[j]
            b[j,:,j]+=A[j]*a[j,j]
            b[j]-=target[j]*NOISE*W
        v[2:]-=target[2:]*p
        b[2:]-=target[2:,None,None]*W
        return 1000.*(v/size)[active],2000.*(flatten(b)/size[:,None])[active]

    r=minimize(objective,flatten(initial),jac=True,method='SLSQP',
               constraints=[dict(type='eq',fun=lambda x:x@x-1.,jac=lambda x:2.*x),
                            dict(type='ineq',fun=lambda x:constraints(x)[0],
                                 jac=lambda x:constraints(x)[1])],
               options={'maxiter':300,'ftol':1.e-13})
    W=split(r.x)
    if np.isfinite(W).all() and .95<np.linalg.norm(W)<1.05:
        return W/np.linalg.norm(W)
    return None


def polish_interval(obj,rule,relax,W,action):
    from solid import vector
    score=rule.evaluate(W)['error']
    for seed in (W,obj.original):
        x=match(obj,rule,seed)
        if x is None:
            continue
        for w in (x,project(obj,x,1.e-12,True),project(obj,x,2.e-13,True)):
            if w is None or min(slack(obj,w))<0.:
                continue
            val=rule.evaluate(w)['error']
            if val<score:
                W,action,score=w,'direct_beam',val
        relax.along('physical-ray',vector(x@x.conj().T))
        if np.array_equal(seed,obj.original):
            break
    return W,action


def make(row,state):
    obj = extract(state)
    rule = Moments(**row['moments'])
    relax = recompute(row,state)
    result = finish(row,relax)
    W,action = choose(obj,rule,row,relax)
    if rule.evaluate(W)['error']-result['combined']>7.e-7:
        W,action=polish_interval(obj,rule,relax,W,action)
        result=finish(row,relax)
    actual = obj.evaluate(W)
    score = rule.evaluate(W)
    margin = float(min(slack(obj,W)))
    upper = score['error']
    gap = upper-result['combined']
    need(margin>=0. and gap>=-1.e-8,'bracket with nonnegative margins')
    result['dual_margin'] = result.pop('margin')
    result.update(action=action,beam=pack(W),margin=margin,upper=upper,strict_gap=gap,
                  score=score,actual=actual)
    return result


def generate(count=600):
    return [make(row,state) for row,state in entries(count)]


def verify(data, count=600, original=None):
    peak = change = 0.
    worst = np.inf
    misses = 0
    records=entries(count) if original is None else original
    for p,(r,state) in zip(data,records,strict=True):
        need((p['id'],p['seed'])==(r['id'],r['seed']),'channel key')
        obj = extract(state)
        rule = Moments(**r['moments'])
        solver = Support(obj,rule)
        solver.measure(p['method'],p['proxy'],p['weights'])
        old = max(lower_bound(obj,rule,d['proxy'],d['multipliers'])['lower'] for d in r['trials'])
        need(abs(old-r['lower'])<1.e-7,'tangent witness')
        test = finish(r,solver)
        W = decode(p['beam'])
        measured = obj.evaluate(W)
        x = rule.evaluate(W)
        for key in ('lower','norm','correction','combined','prior','residual'):
            need(abs(test[key]-p[key])<1.e-8,'bound '+key)
        need(abs(test['margin']-p['dual_margin'])<1.e-6,'support eigenvalue')
        for name in measured:
            need(np.max(abs(np.asarray(measured[name])-p['actual'][name]))<1.e-8,'downlink '+name)
        for name in x:
            need(abs(x[name]-p['score'][name])<1.e-8,'estimate '+name)
        if p['action'] in ('reference','kept_reference'):
            need(np.array_equal(W,obj.original),'incumbent')
        elif p['action']=='already_safe':
            need(np.array_equal(W,decode(r['design'])),'unmodified solution')
        else:
            need(p['action'] in ('corrected','scaled_correction','dual_recovery','direct_beam'),'action')
        s = float(min(slack(obj,W)))
        gap = x['error']-test['combined']
        need(s>=-1.e-10 and p['margin']>=0 and abs(s-p['margin'])<=1.e-10,'service constraints')
        need(abs(x['error']-p['upper'])<=1.e-9 and abs(gap-p['strict_gap'])<=1.e-8
             and x['error']<=r['start']['error']+1.e-10 and gap>=-1.e-8,'final interval')
        peak = max(peak,gap)
        change = max(change,abs(x['error']-r['result']['error']))
        worst = min(worst,s)
        misses += gap>1.e-5
    return dict(count=count,largest_gap=peak,over_threshold=misses,minimum_margin=worst,
                largest_change=change)


def table(data):
    keys = ('id','seed','action','margin','upper','method','lower','combined',
            'strict_gap','prior','residual','norm','correction','dual_margin')
    out = io.StringIO()
    writer = csv.DictWriter(out,keys,extrasaction='ignore',lineterminator='\n')
    writer.writeheader()
    writer.writerows(data)
    return out.getvalue()


def export(data, where):
    where.mkdir()
    for j in range(0,len(data),10):
        name = where/f'interval-{j:03d}.json'
        with name.open('x',encoding='utf8') as f:
            json.dump(data[j:j+10],f,allow_nan=False,separators=(',',':'))
    (where/'bounds.csv').write_text(table(data),encoding='utf8',newline='')


def load(folder):
    files = [folder/f'interval-{i:03d}.json' for i in range(0,600,10)]
    data = []
    for p in files:
        group=read(p)
        need(len(group)==10,'group size')
        data.extend(group)
    need(table(data)==(folder/'bounds.csv').read_text('utf8'),'interval table')
    return data


def native(data):
    results = sorted((HERE/'support-native').glob('check-*.json'))
    values = []
    for path in results:
        v = read(path)
        n = v['stop']-v['first']
        need(v['first']==len(values) and v['designs']==n and v['integrated']==n
             and len(v['rows'])==n,'direct angular sums')
        need(max(v['errors'][:8])<1.e-8 and v['errors'][8]<1.e-5,'native residuals')
        need(v['weakest']>=-1.e-10 and abs(v['weakest']-min(z[5] for z in v['rows']))<=1.e-12
             and abs(v['gap']-max(z[4] for z in v['rows']))<=1.e-12,'native extrema')
        values.extend(v['rows'])
    for row,p in zip(values,data,strict=True):
        m,i,loss,lo,gap,slack_min,dev=row
        need((m,i)==(p['id'],p['seed']) and abs(loss-p['upper'])<=1.e-8 and
             abs(lo-p['combined'])<=1.e-5 and 0<=dev<1.e-5,'native support')
        need(slack_min>=-1.e-10 and abs(slack_min-p['margin'])<=1.e-9 and
             abs(loss-lo-gap)<=1.e-12 and abs(gap-p['strict_gap'])<=1.e-5,'native margins')
    return dict(checked=len(values),maximum_gap=max(w[4]for w in values),
                weakest=min(w[5]for w in values),largest_difference=max(w[6]for w in values))


if __name__ == '__main__':
    cmd = argparse.ArgumentParser(description=__doc__)
    group = cmd.add_mutually_exclusive_group()
    group.add_argument('--solve', type=Path, help='generate new supports in a new folder')
    group.add_argument('--check', type=Path, help='check an existing alternate set')
    arg = cmd.parse_args()
    if arg.solve:
        output = generate()
        print(verify(output))
        export(output,arg.solve)
    else:
        output = load(arg.check or HERE/'certificates')
        print(verify(output))
        if not arg.check:
            print(native(output))

