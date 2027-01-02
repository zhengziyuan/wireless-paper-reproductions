"""Case 13. Vary total power and independently bound the power for a target."""
from math import isclose, log10, sqrt

PARAMETER = 'Satellite power'
UNIT = 'W'
DEFAULTS = (50., 77.5, 100.)
BOUNDS = (10., 500.)
METRIC = 'Weakest protected link'
SCORE_UNIT = 'dB'
METHODS = ('Statistical',)
K = 15
M = 16


def _guard(ok, reason):
    if not ok:
        raise ValueError(reason)


def _db(x):
    return 10.*log10(x)


def _inverse(C, solve, target_db):
    """Price lower bound and fixed-direction power upper bound, separately."""
    import numpy as np
    target = 10.**(target_db/10.)
    endpoint = solve(None)
    if endpoint['upper'] < target:
        return dict(target_db=target_db, feasible=False)
    _guard(target < endpoint['lower'], 'ambiguous interference limit')
    floor, ceiling = 0., float('inf')
    trial = 100.
    trace = []
    for _ in range(24):
        z = solve(trial)
        price = np.asarray(z['prices'])
        V = np.array(z['V']['real']) + 1j*np.array(z['V']['imag'])
        D = (1.+1./target)*price[:,None,None]*C - np.einsum('k,kij->ij',price,C)
        radius = float(np.linalg.eigvalsh(D).max())
        scale = float(np.max(np.linalg.norm(D,axis=(1,2))))
        _guard(radius > 0., 'no positive price bound')
        low = 1./(radius + max(1.,scale)*2.e-12)
        if low > floor:
            floor = low
            lower_price = z['prices']
        G = np.einsum('ij,kij->kj',V.conj(),C@V).real
        A = (1.+1./target)*np.diag(G.diagonal())-G
        try:
            q = np.linalg.solve(A,np.ones(K))
        except np.linalg.LinAlgError:
            q = None
        if q is not None and np.all(q > 0.) and np.all(A@q > 0.):
            q *= (1.+1.e-10)/min(A@q)
            high = float(q.sum())
            if high < ceiling:
                ceiling = high
                upper_vector = z['V']
                upper_watts = q.tolist()
        _guard(floor < ceiling, 'inverse endpoints crossed')
        trace.append(dict(trial_W=trial,lower_W=floor,
                          upper_W=None if ceiling == float('inf') else ceiling))
        if ceiling-floor <= 1.e-6:
            return dict(target_db=target_db,feasible=True,lower_W=floor,upper_W=ceiling,
                        prices=lower_price,V=upper_vector,watts=upper_watts,search=trace)
        trial = (floor+ceiling)/2. if ceiling < float('inf') else 2.*trial
    raise ValueError('inverse bracket not resolved')


def compute(values):
    import numpy as np
    from solve_one import path_to
    path_to('hotspot')
    from shared_model import config, model, fields
    from protected_frontier import bracket, audit
    z = model(config(20,1))
    C = fields(z,np.ones(25,complex))[:K]
    cache = {}

    def solve(power):
        if power not in cache:
            point = bracket(C,power)
            audit(C,point)
            cache[power] = point
        return cache[power]

    witnesses = [solve(x) for x in values]
    gains = []
    for item in witnesses:
        V = np.asarray(item['V']['real']) + 1j*np.asarray(item['V']['imag'])
        W = V*np.sqrt(item['shares'])
        G = np.einsum('ij,kij->kj',W.conj(),C@W).real
        useful = G.diagonal().copy()
        np.fill_diagonal(G,0.)
        gains.append((useful,G.sum(axis=1)))
    rows = []
    for i,x in enumerate(values):
        candidates = []
        for origin,(signal,other) in zip(values,gains,strict=True):
            scores = signal/(1./x+other)
            candidates.append(dict(origin=origin,per_user=scores.tolist(),
                                   value=_db(float(scores.min()))))
        best = max(candidates,key=lambda w: (w['value'], w['origin']==x))
        rows.append(dict(x=x,method=METHODS[0],direct=candidates[i]['value'],
                         best=best['value'],origins=[best['origin']],
                         details=dict(candidates=candidates,
                           lower=_db(witnesses[i]['lower']),upper=_db(witnesses[i]['upper']))))
    h = z['nhu_mean']
    evidence = dict(mean=np.stack((h.real,h.imag),axis=-1).tolist(),
                    variance=z['nhu_variance'].tolist(), witnesses=witnesses,
                    noiseless=solve(None),inverse=[_inverse(C,solve,t) for t in (1.,3.)])
    return dict(rows=rows,evidence=evidence)


def _same(a,b):
    _guard(isclose(a,b,abs_tol=1.e-10,rel_tol=2.e-10),'field mismatch')


def _simplex(v):
    _guard(len(v)==K and min(v)>0. and abs(sum(v)-1.)<1.e-12,'weights')


def _positive(A):
    # Complex Cholesky. Verify strictly positive pivots without solver imports.
    L = [[0j]*M for _ in range(M)]
    for i in range(M):
        for j in range(i+1):
            r = A[i][j]-sum(L[i][s]*L[j][s].conjugate() for s in range(j))
            if i==j:
                _guard(r.real>0. and abs(r.imag)<1.e-10,'price witness')
                L[i][j] = sqrt(r.real)
            else:
                L[i][j] = r/L[j][j]


def _dual(C,prices,beta,nu):
    """Check sum(p_i C_i) + nu I - (1+1/beta) p_j C_j for each stream j."""
    _simplex(prices)
    S = [[sum(p*A[a][b] for p,A in zip(prices,C,strict=True))+(nu if a==b else 0.)
          for b in range(M)] for a in range(M)]
    for price,A in zip(prices,C,strict=True):
        _positive([[S[a][b]-(1.+1./beta)*price*A[a][b] for b in range(M)] for a in range(M)])


def _receive(h,d,item,q):
    raw = item['V']
    _guard(len(raw['real'])==len(raw['imag'])==M and len(q)==K and min(q)>0.,'power')
    columns = list(zip(*[[complex(a,b) for a,b in zip(real,imag,strict=True)]
                        for real,imag in zip(raw['real'],raw['imag'],strict=True)],strict=True))
    _guard(len(columns)==K and all(abs(sum(abs(a)**2 for a in u)-1.)<1.e-12
                                  for u in columns),'unit beams')
    def gain(mean,var,u):
        t = sum(a*b for a,b in zip(mean,u,strict=True))
        return abs(t)**2+sum(v*abs(b)**2 for v,b in zip(var,u,strict=True))
    out = []
    for i,(mean,var) in enumerate(zip(h,d,strict=True)):
        G = [p*gain(mean,var,u) for p,u in zip(q,columns,strict=True)]
        out.append((G[i],sum(G[:i]+G[i+1:])))
    return out


def validate(values,payload):
    e = payload['evidence']
    h = [[complex(r,i) for r,i in row] for row in e['mean']]
    d = e['variance']
    _guard(len(h)==len(d)==K and all(len(row)==M for row in h+d),'case size')
    _guard(all(t>0. for row in d for t in row),'diffuse power')
    for row,var in zip(h,d,strict=True):
        for a,s in zip(row,var,strict=True):
            _guard(isclose(abs(a)**2,100.*s,rel_tol=1.e-12),'20 dB channel law')
    C = [[[row[a].conjugate()*row[b]+(var[a] if a==b else 0.)
          for b in range(M)]for a in range(M)] for row,var in zip(h,d,strict=True)]
    witnesses = e['witnesses']
    ceiling = e['noiseless']
    gains = {}
    for x,w in zip([*values,None],[*witnesses,ceiling],strict=True):
        _guard(x==w['watts'] and 0<w['upper']-w['lower']<1.e-7,'interval')
        _same(w['upper']-w['lower'],w['width'])
        _guard(w['minimum_slack']>0. and 0<=w['steps']<100,'price solve')
        _simplex(w['shares'])
        g = _receive(h,d,w,w['shares'])
        nu = 0. if x is None else 1./x
        _guard(all(w['lower']<s/(nu+i)<w['upper'] for s,i in g),'power bound')
        _dual(C,w['prices'],w['upper'],nu)
        gains[x] = g

    for i,(x,row,w) in enumerate(zip(values,payload['rows'],witnesses,strict=True)):
        r = row['details']
        _guard(row['x']==x and row['method']==METHODS[0],'row')
        _same(r['lower'],_db(w['lower']))
        _same(r['upper'],_db(w['upper']))
        items = r['candidates']
        for y,u in zip(values,items,strict=True):
            _guard(u['origin']==y,'parameter transfer')
            for a,(s,t) in zip(u['per_user'],gains[y],strict=True):
                _same(a,s/(1./x+t))
            _same(u['value'],_db(min(u['per_user'])))
        top = max(items,key=lambda a:(a['value'],a['origin']==x))
        _same(row['direct'],items[i]['value'])
        _same(row['best'],top['value'])
        _guard(row['origins']==[top['origin']] and
               r['lower']<row['direct']<=row['best']<r['upper'],'choice')
    one,three = e['inverse']
    _guard(one['target_db']==1. and one['feasible'] is True and
           three==dict(target_db=3.,feasible=False) and ceiling['upper']<10.**.3,
           'limits at 1 and 3 dB')
    target = 10.**.1
    low,hi = one['lower_W'],one['upper_W']
    _guard(low>0. and 0<hi-low<=1.e-6,'power interval')
    _dual(C,one['prices'],target,1./low)
    _same(sum(one['watts']),hi)
    _guard(all(s/(1.+t)>target for s,t in _receive(h,d,one,one['watts'])),'feasible powers')
    a,b = 0.,float('inf')
    _guard(1<=len(one['search'])<=24,'iteration count')
    for u in one['search']:
        lo,up = u['lower_W'],u['upper_W'] if u['upper_W'] is not None else float('inf')
        _guard(u['trial_W']>0. and a<=lo<up<=b,'nested search')
        a,b = lo,up
    _same(a,low)
    _same(b,hi)
