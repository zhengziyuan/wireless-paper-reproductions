"""Four-user communication with a configurable sector and independent bounds."""
from cmath import exp
from itertools import combinations, product
from math import atan2, cos, isclose, pi, radians, sin, sqrt

PARAMETER = 'Azimuth half-span'
UNIT = 'degrees'
DEFAULTS = (42.5, 60., 72.5)
BOUNDS = (20., 85.)
METRIC = 'Minimum user SNR'
SCORE_UNIT = 'linear'
METHODS = ('Stationary', 'Sliding')
_PAIRS = tuple(combinations(range(4),2))
_CELLS = range(4)
_SNR = .01


def _need(test,why):
    if not test:
        raise ValueError(why)


def _same(a,b):
    _need(isclose(a,b,rel_tol=2.e-9,abs_tol=2.e-10),'numerical inconsistency')


def _az(x):
    return [-x,-x/3.,x/3.,x]


def _phase(u):
    c,b = (pi/sqrt(2.)*f(radians(u)) for f in (cos,sin))
    return 0.,c,b,c+b


def _projection(d,j,k):
    """Two rows. First eliminate the output phases, then the movable phase."""
    if j==k:
        return max(abs(sum(t*exp(.5j*a) for t,a in zip(sign,d,strict=True)))
                   for sign in product((-1.,1.),repeat=4))
    center = exp(.25j*(d[j]+d[k]))
    first,second = [exp(.5j*d[t]) for t in _CELLS if t!=j and t!=k]
    return max(abs(first+s*second+v*center) for s in (-1.,1.)
               for v in (-2.,2.,-2j,2j))


def _upper(x,mobile):
    # A different phase can be used in each pair relaxation. The schedule
    # still has to be the same across the six two-user tests.
    rows = [_phase(a) for a in _az(x)]
    idx = range(4) if mobile else range(1)
    table = {}
    for a,b in _PAIRS:
        d = [q-p for p,q in zip(rows[a],rows[b],strict=True)]
        for j,k in product(idx,repeat=2):
            table[a,b,j,k] = _SNR*_projection(d,j,k)**2
    def limit(s):
        return min(table[a,b,s[a],s[b]] for a,b in _PAIRS)
    scores = [limit(s) for s in product(idx,repeat=4)]
    return min(16.*_SNR,max(scores)),scores


def _controls(q):
    return [atan2(b,a) for a,b in q['phi']+q['theta']]


def _symmetric(x,mobile):
    # Two geometric candidates. Limit the crossing to the angular interval.
    _,c1,b1,_ = _phase(x/3.)
    _,c2,b2,_ = _phase(x)
    if not mobile:
        return [0.,-c2,0.,-c2]
    d = (c1-c2)/2.
    v = sqrt((1.+sin(b1))/(1.+sin(b2)))
    t = c1-2.*atan2(v-cos(d),sin(d))
    t = max(c2,min(c1,t))
    return [0.,-t,-pi/2.,pi/2.-t,pi]


def _replay(x,phase):
    """Direct four-term sums, one response at each actual stop."""
    rows = [_phase(a) for a in _az(x)]
    mobile = len(phase)==5
    stops = range(4) if mobile else range(1)
    matrix = [[_SNR*abs(sum(exp(1j*(row[n]+phase[n]+
               (phase[4] if mobile and n==j else 0.))) for n in _CELLS))**2
               for j in stops] for row in rows]
    user = [max(line) for line in matrix]
    return user,[line.index(v) for line,v in zip(matrix,user,strict=True)]


def _options(pool,x,mobile):
    choices = []
    for item in pool:
        phase = item['phase']
        if len(phase)==5 and not mobile:
            continue
        user,chosen = _replay(x,phase if len(phase)==5 or not mobile else phase+[0.])
        choices.append(dict(id=item['id'],origin=item['x'],user=user,stops=chosen,
                            value=min(user)))
    return choices


def _choose(choices,own):
    return max(choices,key=lambda t:(t['value'],t['id']==own))


def _trace(q):
    cert = q['certificate']
    return dict(passed=bool(cert['passed']),stops=cert['schedule'],selected=q['selected'],
                best_screened=q['screening']['best'],value=q['score'],user=q['per_user'],
                trials=[{k:v[k] for k in ('start','score','smooth','stop','iterations','passes',
                                           'gradient','slack')} for v in q['refinement']])


def compute(values):
    import numpy as np
    from solve_one import path_to
    path_to('mis')
    from aperture import Array, steering, rays, unpack
    from communication import Downlink, optimize, SNR
    from comm_grid import TOTAL, STEPS, TOP, CAP
    _need((TOTAL,STEPS,TOP,CAP,SNR)==(6000,32,6,500,_SNR),'reference settings')
    pool = []
    for i,x in enumerate(values):
        uv = rays(np.linspace(-x,x,4),45.)
        A = steering([2,2],uv,.5,True)
        # Rebuild both the steering matrix and its shifted products.
        class Sector(Downlink):
            def __init__(self,second):
                Array.__init__(self,[2,2],second,A)
                self.scale = self.k/(self.m*self.m)
        base = None
        for mobile in (False,True):
            obj = Sector([int(mobile)]*2)
            q,_ = optimize(obj,count=TOTAL,steps=STEPS,top=TOP,cap=CAP,baseline=base)
            if not mobile:
                base = unpack(q['phi'])
            for kind,phase in [('direct',_controls(q)),('symmetric',_symmetric(x,mobile))]:
                key = f'{i}-{int(mobile)}-{kind}'
                item = dict(id=key,x=x,phase=phase)
                if kind=='direct':
                    item['solver'] = _trace(q)
                pool.append(item)
    rows = []
    for i,x in enumerate(values):
        for j,label in enumerate(METHODS):
            mobile = j==1
            own = f'{i}-{j}-direct'
            choices = _options(pool,x,mobile)
            direct, = [c for c in choices if c['id']==own]
            top = _choose(choices,own)
            upper,scores = _upper(x,mobile)
            rows.append(dict(x=x,method=label,direct=direct['value'],best=top['value'],
                        origins=[top['origin']],details=dict(
                        own=own,winner=top['id'],candidates=choices,pair_upper=upper,
                        viable=sum(t>=top['value']-1.e-12 for t in scores))))
    return dict(rows=rows,evidence=dict(starts=TOTAL,steps=STEPS,cap=CAP,top=TOP,
                                        pool=pool))


def _check_solver(x,point):
    t = point['solver']
    mobile = len(point['phase'])==5
    user,_ = _replay(x,point['phase'])
    _need(len(t['trials'])==6+int(mobile),'refined starts')
    _need(len({r['start'] for r in t['trials']})==len(t['trials']),'distinct starts')
    for r in t['trials']:
        _need(isinstance(r['start'],int) and -int(mobile)<=r['start']<6000,'start')
        _need(r['stop'] in ('budget','tolerance','unresolved_direction','line_search') and
              1<=r['iterations']<=500 and 0<=r['score']<=.16+1.e-10,'solver status')
        for stage,mu in zip(r['smooth'],(.16,.032,.0064,.00128,.000256),strict=True):
            _need(stage['mu']==mu and type(stage['steps'])==int and 0<=stage['steps']<=45 and
                  type(stage['status'])==int and stage['status'] in (0,1,2) and stage['calls']>=1 and
                  stage['gradient']>=0. and stage['value']>=0.,'smoothing log')
        _need(r['gradient']>=0. and r['slack']>=0. and
              r['passes']==(r['gradient']<=1.e-5 and r['slack']<=1.e-6),'stationarity')
    if mobile:
        _need(t['trials'][-1]['start']==-1,'stationary extra start')
    best=max(t['trials'],key=lambda r:r['score'])
    _same(best['score'],t['value'])
    _need(t['passed']==best['passes'] and t['selected']==best['start'] and
          0.<=t['best_screened']<=t['value']+1.e-9,'winner')
    a = point['phase']
    for v,y,u,p in zip(t['user'],user,_az(x),t['stops'],strict=True):
        _same(v,y)
        _need(p in range(4 if mobile else 1),'stop')
        vec = _phase(u)
        F = sum(exp(1j*(vec[n]+a[n]+(a[4] if mobile and n==p else 0.))) for n in _CELLS)
        _same(_SNR*abs(F)**2,v)
    _same(min(user),t['value'])


def validate(values,payload):
    e = payload['evidence']
    _need((e['starts'],e['steps'],e['top'],e['cap'])==(6000,32,6,500),'budget')
    pool = e['pool']
    _need(len(pool)==4*len(values),'training controls')
    for i,x in enumerate(values):
        for j in (0,1):
            for k,kind in enumerate(('direct','symmetric')):
                item = pool[4*i+2*j+k]
                _need(item['id']==f'{i}-{j}-{kind}' and item['x']==x and
                      len(item['phase'])==4+j,'training identity')
                if k:
                    for a,b in zip(item['phase'],_symmetric(x,j),strict=True):
                        _same(a,b)
                else:
                    _check_solver(x,item)
    lookup = {(row['x'],row['method']):row for row in payload['rows']}
    for i,x in enumerate(values):
        for j,label in enumerate(METHODS):
            own = f'{i}-{j}-direct'
            row = lookup[x,label]
            d = row['details']
            expected = _options(pool,x,j)
            for u,v in zip(d['candidates'],expected,strict=True):
                _need(u['id']==v['id'] and u['stops']==v['stops'] and
                      u['origin']==v['origin'],'rescore')
                for a,b in zip(u['user'],v['user'],strict=True):
                    _same(a,b)
                _same(u['value'],v['value'])
            top = _choose(d['candidates'],own)
            _same(row['direct'],pool[4*i+2*j]['solver']['value'])
            _same(row['best'],top['value'])
            _need(d['own']==own and d['winner']==top['id'] and
                  row['origins']==[top['origin']],'selection')
            upper,scores = _upper(x,j)
            _same(upper,d['pair_upper'])
            _need(0<d['viable']==sum(t>=top['value']-1.e-12 for t in scores),
                  'surviving schedules')
            for u in expected:
                pos = sum(v*4**(3-k) for k,v in enumerate(u['stops']))
                _need(u['value']<=scores[pos]+1.e-10,'pair upper bound')
        _need(lookup[x,'Sliding']['best']>=lookup[x,'Stationary']['best']-1.e-10,
              'embedded first layer')
