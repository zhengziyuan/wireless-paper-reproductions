"""Power transfer and exact envelopes of a finite set of nine-target designs."""
from cmath import exp
from fractions import Fraction
from math import atan2, cos, fsum, isclose, log, log10, pi, radians, sin

PARAMETER = 'Transmit power'
UNIT = 'dBm'
DEFAULTS = (25., 27.5, 30.)
BOUNDS = (15., 35.)
METRIC = 'Weakest of nine echoes'
SCORE_UNIT = 'dB'
METHODS = ('single_PRI','archive')
_REF = {'single_PRI':10.**(-73.88/10.), 'archive':(.04*.0016)**2/.001}
_SCENE = dict(ms1=[20,20],ms2=[16,16],Kphi=3,Ktheta=3)


def _need(ok,why):
    if not ok:
        raise ValueError(why)


def _eta(x,law):
    return _REF[law]*10.**((x-30.)/10.)


def _check(a,b):
    _need(isclose(a,b,rel_tol=1.e-10,abs_tol=2.e-7),'echo replay')


def _replay(phase):
    """Dense field sums in array coordinates, independent of the FFT-free solver."""
    _need(len(phase)==656,'two arrays')
    u = [exp(1j*x) for x in phase[:400]]
    v = [exp(1j*x) for x in phase[400:]]
    steering = []
    for theta in (30.,50.,70.):
        for phi in (0.,45.,90.):
            a = 2.*pi/3.*sin(radians(theta))
            j,k = a*cos(radians(phi)),a*sin(radians(phi))
            steering.append([exp(1j*(j*r+k*c)) for r in range(20) for c in range(20)])
    result = [[] for _ in steering]
    for top in range(5):
        for left in range(5):
            w = u.copy()
            for i,z in enumerate(v):
                w[20*(top+i//16)+left+i%16] *= z
            for row,out in zip(steering,result,strict=True):
                amp = sum(a*b for a,b in zip(w,row,strict=True))
                out.append(abs(amp)**4)
    return result


def _score(echo,z):
    all_scores = []
    stops = []
    for i,line in enumerate(echo):
        ratios = [p/(z+fsum(row[j] for k,row in enumerate(echo) if k!=i))
                  for j,p in enumerate(line)]
        best = max(ratios)
        all_scores.append(10.*log10(best))
        stops.append(ratios.index(best))
    return dict(value=min(all_scores),per_target=all_scores,stops=stops)


def _line(v,z):
    return v[0]*z+v[1]


def _overlaps(A,B):
    i = j = 0
    while i<len(A) and j<len(B):
        a,b,L = A[i]
        c,d,R = B[j]
        if max(a,c)<min(b,d):
            yield max(a,c),min(b,d),L,R
        i += int(b<=d)
        j += int(d<=b)


def _merge(A,B,maximum):
    """On two overlapping affine pieces there can be at most one crossing."""
    out = []
    for a,b,L,R in _overlaps(A,B):
        cuts = [a,b]
        if L[0]!=R[0]:
            z = (R[1]-L[1])/(L[0]-R[0])
            if a<z<b:
                cuts.insert(1,z)
        for lo,hi in zip(cuts,cuts[1:]):
            t = (lo+hi)/2
            left,right = _line(L,t),_line(R,t)
            chosen = L if (left>=right if maximum else left<=right) else R
            if out and out[-1][2]==chosen:
                _need(out[-1][1]==lo,'partition')
                out[-1] = (out[-1][0],hi,chosen)
            else:
                out.append((lo,hi,chosen))
    _need(out and out[0][0]==A[0][0]==B[0][0] and
          out[-1][1]==A[-1][1]==B[-1][1],'bounds')
    return out


def _reduce(series,maximum=False):
    it = iter(series)
    out = next(it)
    for nxt in it:
        out = _merge(out,nxt,maximum)
    return out


def _curve(echo,index,lo,hi):
    f = [[Fraction(v) for v in row] for row in echo]
    energy = list(map(sum,zip(*f,strict=True)))
    worst = []
    for k,target in enumerate(f):
        stops = []
        for j,s in enumerate(target):
            if s>0:
                # Reciprocal SINR = z/s + (total-s)/s, where z=1/eta.
                stops.append([(lo,hi,(1/s,(energy[j]-s)/s,index,k,j))])
        _need(stops,'all desired echoes vanish')
        worst.append(_reduce(stops))
    return _reduce(worst,maximum=True)


def _band(pool):
    """No solver is called here. Use the published binary64 field powers as rationals."""
    report = {}
    regrets = [[] for _ in pool]
    for law in METHODS:
        lo,hi = (Fraction(1./_eta(x,law)) for x in reversed(BOUNDS))
        paths = [_curve(q['echo'],i,lo,hi) for i,q in enumerate(pool)]
        joint = _reduce(paths)
        def dbm(z):
            return 30.-10.*log10(float(z)*_REF[law])
        pieces = []
        for a,b,w in reversed(joint):
            first,last = dbm(b),dbm(a)
            pieces.append(dict(start_dbm=first,end_dbm=last,word=w[2],
                               target=w[3],stop=w[4],slope=float(w[0]),offset=float(w[1])))
        losses = []
        for i,path in enumerate(paths):
            # The ratio of two positive affine functions is monotonic or constant.
            ratio,z = max((_line(q,t)/_line(w,t),t)
                          for a,b,q,w in _overlaps(path,joint) for t in (a,b))
            _need(ratio>=1,'finite optimum')
            losses.append(dict(max_loss_db=10.*log10(float(ratio)),power_dbm=dbm(z)))
            regrets[i].append(ratio)
        report[law] = dict(pieces=pieces,regret=losses)
    value,index = min((max(v),i) for i,v in enumerate(regrets))
    return dict(laws=report,fixed_word=index,worst_loss_db=10.*log10(float(value)))


def _rows(values,pool):
    rows = []
    for n,x in enumerate(values):
        for j,law in enumerate(METHODS):
            own = 2*n+j
            metrics = [_score(d['echo'],1./_eta(x,law)) for d in pool]
            scores = [r['value'] for r in metrics]
            trained = max(t for t,d in zip(scores,pool,strict=True) if d['law']==law)
            idx = max(range(len(pool)),key=lambda k:(scores[k],k==own))
            details = dict(own=own,winner=idx,winner_law=pool[idx]['law'],all_db=scores,
                           within_law=trained,stops=metrics[idx]['stops'],
                           direct_targets=metrics[own]['per_target'],
                           selected_targets=metrics[idx]['per_target'])
            rows.append(dict(x=x,method=law,direct=scores[own],best=scores[idx],
                             origins=[pool[idx]['x']],details=details))
    return rows


def compute(values):
    import robust_echo
    from solve_one import path_to
    path_to('mis')
    from sense_grid import cases, experiment, COUNT, TOP, OUTER, INNER, REFINE
    from sensing import Echo, unpack
    _need((COUNT,TOP,OUTER,INNER,REFINE)==(6000,3,20,100,600),'solver budgets')
    scene = cases()[0]
    _need(scene==dict(_SCENE,power_dbm=30),'reference geometry')
    pool = []
    for x in values:
        config = dict(scene,power_dbm=x)
        result = experiment(config)
        for law in METHODS:
            q = result['designs'][law]
            _need(q['level']==_eta(x,law),'normalization')
            m = Echo(config,_REF[law])
            F = m.response(unpack(q['phi']),unpack(q['theta']))
            control = [atan2(b,a) for a,b in q['phi']+q['theta']]
            trial = [{key:r[key] for key in ('start','stop','steps','inner_caps',
                      'inner_other','outer','outer_pass','gradient','gap','last')}
                     for r in q['trials']]
            t = q['certificate']
            solve = dict(selected=q['selected'],schedule=q['solution']['schedule'],
                         worst_db=q['solution']['worst'],passed=t['passed'],trials=trial,
                         screening=q['initial_db'],analytic=q['controls']['analytic']['worst'],
                         reassigned=q['controls']['assigned']['worst'])
            pool.append(dict(x=x,law=law,phase=control,echo=(abs(F)**4).tolist(),solver=solve))
    return dict(rows=_rows(values,pool),evidence=dict(scene=_SCENE.copy(),starts=COUNT,
                pool=pool,band=_band(pool),robust=robust_echo.train(pool,scene)))


def _confirm(w):
    s = w['solver']
    _need(len(s['trials'])==4 and len(s['screening'])==5 and
          s['screening']==sorted(s['screening']),'screening')
    _need(s['trials'][-1]['start']=='analytic','closed phase start')
    for j,r in enumerate(s['trials']):
        _need((j==3 or r['start'] in range(6000)) and
              r['stop'] in ('tolerance','line_search','budget','unresolved_direction')
              and 1<=r['steps']<=600 and 0<=r['inner_caps']+r['inner_other']<=r['outer']<=20
              and type(r['outer_pass'])==bool and r['gradient']>=0. and r['gap']>=0.,
              'return reasons')
    _need(len(set(r['start'] for r in s['trials']))==4,'distinct starts')
    selected = max(s['trials'],key=lambda t:t['last'])
    _need(s['selected']==selected['start'] and
          s['passed']==(selected['gradient']<=1.e-5 and selected['gap']<=1.e-6),
          'winner')
    _check(s['worst_db'],10./log(10.)*selected['last'])
    _need(s['worst_db']+1.e-6>=max(s['screening'][-1],s['reassigned']) and
          s['reassigned']>=s['analytic']-1.e-7,'retention')
    z = 1./_eta(w['x'],w['law'])
    score = _score(w['echo'],z)
    _check(score['value'],s['worst_db'])
    for i,(j,value) in enumerate(zip(s['schedule'],score['per_target'],strict=True)):
        _need(j in range(25),'placement')
        d = w['echo'][i][j]/(z+sum(v[j] for k,v in enumerate(w['echo']) if k!=i))
        _check(10.*log10(d),value)


def _compare(a,b):
    if type(b)==float:
        _check(a,b)
    elif type(b)==dict:
        _need(type(a)==dict and a.keys()==b.keys(),'evidence fields')
        for key in b:
            if key in ('slope','offset'):
                _need(type(a[key]) in (float,int) and
                      isclose(a[key],b[key],rel_tol=1.e-12,abs_tol=0.),'inverse SINR line')
            else:
                _compare(a[key],b[key])
    elif type(b)==list:
        for left,right in zip(a,b,strict=True):
            _compare(left,right)
    else:
        _need(type(a)==type(b) and a==b,'discrete choice')


def validate(values,payload):
    e = payload['evidence']
    _need(e['scene']==_SCENE and e['starts']==6000,'reference geometry')
    pool = e['pool']
    _need(len(pool)==2*len(values),'pool size')
    for i,entry in enumerate(pool):
        _need(entry['x']==values[i//2] and entry['law']==METHODS[i%2],'command source')
        rebuilt = _replay(entry['phase'])
        for row,truth in zip(entry['echo'],rebuilt,strict=True):
            for stored,v in zip(row,truth,strict=True):
                _need(stored>0. and isclose(stored,v,abs_tol=2.e-9,rel_tol=3.e-8),
                      'field mismatch')
        _confirm(entry)
    _compare(payload['rows'],_rows(values,pool))
    _compare(e['band'],_band(pool))
    import robust_echo
    robust_echo.validate(pool,e['robust'])
    for law in METHODS:
        pieces = e['band']['laws'][law]['pieces']
        prev = None
        for row in payload['rows']:
            if row['method']!=law:
                continue
            x = row['x']
            active = next(t for t in pieces if t['start_dbm']-1.e-10<=x<=t['end_dbm']+1.e-10)
            _check(row['best'],-10.*log10(active['slope']/_eta(x,law)+active['offset']))
            if prev:
                _need(-1.e-9<=row['best']-prev['best']<=x-prev['x']+1.e-9,'power monotonicity')
            prev = row
