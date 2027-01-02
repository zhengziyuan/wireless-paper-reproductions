"""Prove separations for the mobile communications designs in Figures 9-11.

This is a verifier of commands and prices. The nonlinear search is not
rerun. Use --independent to avoid reading any existing result tables.
"""
import argparse
import csv
from decimal import Decimal
from io import StringIO
import json
from math import isqrt
from pathlib import Path

from evidence_chart import render
from first_gain import first_gain, aggregate
import phase_margin
import relaxation

from static_bound import HERE, MIS, T, EPS, S, decimal, need, display, certify
from strict_motion import angle, pairs, table, test_route

JOINT = HERE.parent
TRAVEL = JOINT.parent
LEVELS = (1,2,4)
VARIANTS = ('free','locked_1','locked_2','locked_4','joint_1','joint_2','joint_4')
OUTCOMES = ('separated', 'weaker_command', 'equal_optima', 'open')
PILOT = ('6x6-1x1-8', '8x8-1x1-32', '8x12-6x8-8', '12x8-8x6-16',
         '1x64-1x36-2', '1x64-1x36-4', '8x8-6x6-2', '8x8-6x6-8',
         '10x10-1x1-32', '12x7-10x6-32', '10x10-9x9-32')


def unique(items):
    out = {}
    for k,v in items:
        need(k not in out, 'duplicate key '+str(k))
        out[k] = v
    return out


def invalid(x):
    raise ValueError('non-finite input '+x)


def read(path):
    return json.loads(path.read_bytes(), parse_float=Decimal, parse_constant=invalid,
                      object_pairs_hook=unique)


def text(rows):
    f = StringIO(newline='')
    w = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return f.getvalue()


def code(m,n,k):
    return f'{m[0]}x{m[1]}-{n[0]}x{n[1]}-{k}'


def geometry():
    """Original integer axes. Omit single-stop and absent second layers."""
    j = 0
    for d in (6,8,10):
        for k in (8,16,32):
            for h in range(1,d+1):
                for w in range(1,d+1):
                    if (h,w) != (d,d):
                        yield 9,j,(d,d),(h,w),k
                    j += 1
    j = 0
    for d in (8,10,12):
        for k in (8,16,32):
            for r in range(d//2+1):
                a,b = (d,d-r), (2*r,d//2)
                for m,n in ((a,b),(a[::-1],b[::-1])):
                    if r and m != n:
                        yield 10,j,m,n,k
                    j += 1
    j = 0
    for k in range(2,17,2):
        for line in (True,False):
            for d in (6,4,2):
                if line:
                    yield 11,j,(1,64),(1,d*d),k
                else:
                    yield 11,j,(8,8),(d,d),k
                j += 1


def reference(f,m,n,k):
    # Figure 10 charges both physical layers to the stationary alternative.
    if f == 10:
        total = m[0]*m[1]+n[0]*n[1]
        d = isqrt(total)
        need(d*d == total and d in (8,10,12), 'equal total-cell budget')
        m = (d,d)
    return m,k


def load():
    labels, geometries = {}, {}
    inputs = (r for group in ('map','splits','users')
              for path in sorted((TRAVEL/'cases').glob(group+'-*.json')) for r in read(path))
    for (f,j,m,n,k),r in zip(geometry(),inputs,strict=True):
        name = code(m,n,k)
        need((f,j,list(m),list(n),k,name) ==
             (r['figure'],r['point'],r['m'],r['n'],r['K'],r['code']), 'physical axes')
        labels[f,j] = name,reference(f,m,n,k)
        if name in geometries:
            z = geometries[name][-1]
            need(all(z[q] == r[q] for q in ('phi','theta','direct','trip','routes','costs')),
                 'same controls at shared points')
        else:
            geometries[name] = m,n,k,r
    actions = unique((row['code'],row)
                     for f in sorted((JOINT/'states').glob('block-*.json')) for row in read(f))
    patch = unique(((z['code'],z['times']),z) for z in read(JOINT/'expanded.json'))
    need(len(labels)==711 and len(geometries)==705 and list(actions)==list(geometries),
         'unique controls and figure coverage')
    need(len(patch)==15 and all(a in actions and b in LEVELS for a,b in patch), 'updated commands')
    for (name,t),r in patch.items():
        q = actions[name]['levels']
        j = LEVELS.index(t)
        need(q[j]['times']==t and r['previous']==q[j]['value'], 'revision binding')
        q[j] = r
    return labels,geometries,actions


def stationary(refs):
    prices = read(MIS/'diagonal-prices.json')
    # The equal-total 12 by 12 comparator never occurs as a movable first layer.
    first = read(JOINT/'first.json')
    for p in sorted((MIS/'independent/states').glob('fixed-*.json')):
        for name,info in read(p).items():
            if name.startswith('12x12-0x0-'):
                need(name not in first, 'one stationary comparator')
                first[name] = info['phi']
    records, bounds = [],{}
    for m,k in sorted(refs):
        name = code(m,(0,0),k)
        need(prices[name]['code']==name, 'price shape')
        left,right,high,kind = certify(m,k,prices[name]['dual'])
        responses = table(m,(0,0),k,pairs(first[name]),())
        low = max(0,min(row[0] for row in responses)-1)
        need(0 < low <= high, 'stationary bounds')
        if m==(1,64) and k==2:
            need(kind=='coherent' and high-low < EPS, 'coherent steering')
            low = high
        control_hi = min(high,min(row[0] for row in responses)+2)
        need(low <= control_hi <= high, 'stationary command enclosure')
        opt_lo,opt_hi,ppb = relaxation.bracket(m,k,prices[name]['primal'],low,right)
        records.append(dict(comparator=name,rows=m[0],cols=m[1],users=k,
                            sdp_lo=display(opt_lo),sdp_hi=display(opt_hi),sdp_gap_ppb=ppb,
                            control_hi=display(control_hi),
                            weighted_lo=display(left),weighted_hi=display(right),
                            proof=kind,static_lo=display(low),static_hi=display(high)))
        bounds[m,k] = name,low,high
    return records,bounds,first


def commands(geom,act):
    m,n,k,r = geom
    trip = 2*(sum(m)-sum(n))
    need(r['trip']==act['trip']==trip and r['points'][:4]==[0,*LEVELS], 'budget units')
    x,y = pairs(r['phi']),pairs(r['theta'])
    a = table(m,n,k,x,y)
    bank = phase_margin.words(x),phase_margin.words(y)
    yield 'free',a,r['direct'],r['naive'],None,bank
    for j,t in enumerate(LEVELS,1):
        yield f'locked_{t}',a,r['routes'][j],r['costs'][j],t*trip,bank
    for t,z in zip(LEVELS,act['levels'],strict=True):
        need(z['times']==t and z['budget']==t*trip, 'joint budget')
        w = tuple(map(angle,z['x']))
        stop = m[0]*m[1]
        x,y = w[:stop],w[stop:]
        bank = phase_margin.words(x),phase_margin.words(y)
        yield f'joint_{t}',table(m,n,k,x,y),z['branch']['schedule'],z['moves'],t*trip,bank


def audit(geom,act,base,static,stationary_shape):
    m,n,k,r = geom
    out,retained = {},{}
    for name,q,path,moves,budget,bank in commands(geom,act):
        lo,hi,end = test_route(q,m,n,path,moves,budget)
        extra = phase_margin.evidence(m,n,k,bank,path,lo,static[2],stationary_shape)
        out[name] = lo,hi,end,path,moves,budget,extra
        if name=='free':
            retained['main'] = q
        elif name.startswith('joint_'):
            retained['B'+name[-1]] = q
    return out,first_gain(geom,base,retained,static)


def report(group,name,variant,details,static):
    f,j = group
    lo,hi,end,path,moves,budget,extra = details
    key,low,high = static
    gap = lo-high
    if key=='1x64-0x0-2':
        outcome = 'equal_optima'
    elif gap > EPS:
        outcome = 'separated'
    elif low > end+EPS:
        outcome = 'weaker_command'
    else:
        outcome = 'open'
    return dict(figure=f,point=j,code=name,mode=variant,comparator=key,
                budget='' if budget is None else budget,moves=moves,
                route_lo=display(lo),route_hi=display(hi),best_route_hi=display(end),
                static_lo=display(low),static_hi=display(high),margin_floor=display(gap),
                verdict=outcome,stops=' '.join(map(str,path)),**extra)


def counts(rows):
    evidence = []
    for f in (9,10,11):
        for v in VARIANTS:
            group = [r for r in rows if r['figure']==f and r['mode']==v]
            if not group:
                continue
            won = [r for r in group if r['verdict']=='separated']
            closest = min(won,key=lambda r:Decimal(r['margin_floor'])) if won else None
            cert = dict(figure=f,mode=v,entries=len(group))
            for state in OUTCOMES:
                cert[state] = sum(r['verdict']==state for r in group)
            need(sum(cert[x] for x in OUTCOMES)==len(group),'complete verdicts')
            cert['smallest_margin'] = closest['margin_floor'] if won else ''
            cert['closest_point'] = closest['point'] if won else ''
            evidence.append(cert)
    return evidence


def compare(rows,second,static):
    """One row per comparator and method.

    A win against a supplied stationary command requires exceeding its
    verified upper endpoint. Keep this distinct from beating all commands.
    """
    targets = {r['comparator']:ticks(r['control_hi']) for r in static}
    floors = {r['comparator']:ticks(r['sdp_lo']) for r in static}
    report = []
    for f,kind,data in ((9,'first',rows),(10,'first',second),
                        (10,'total',rows),(11,'first',rows)):
        for v in VARIANTS:
            group = [r for r in data if r['figure']==f and r['mode']==v]
            if not group:
                continue
            certified = [r for r in group if r['verdict']=='separated']
            wins = sum(ticks(r['route_lo']) > targets[r['comparator']]+EPS for r in group)
            need(wins >= len(certified),'nested gains')
            held = [r for r in group if r['verdict']=='open']
            limited = sum(ticks(r['best_route_hi'])<=floors[r['comparator']]+EPS for r in held)
            report.append(dict(figure=f,reference=kind,mode=v,entries=len(group),
                               above_control=wins,above_optimum=len(certified),
                               weaker_command=sum(r['verdict']=='weaker_command' for r in group),
                               equal_optima=sum(r['verdict']=='equal_optima' for r in group),
                               open=len(held),open_below_sdp=limited))
    return report


def prove(pilot=False):
    labels,geometries,actions = load()
    if pilot:
        need(all(name in geometries for name in PILOT), 'pilot controls')
        labels = {k:v for k,v in labels.items() if v[0] in PILOT}
    refs = {ref for _,ref in labels.values()}
    for (f,j),(name,ref) in labels.items():
        if f==10:
            m,n,k,_ = geometries[name]
            refs.add((m,k))
    static,bounds,first = stationary(refs)
    cache,rows,early,second = {},[],[],[]
    for group,(name,ref) in labels.items():
        if name not in cache:
            m,n,k,_ = geometries[name]
            base = first[code(m,(0,0),k)]
            cache[name] = audit(geometries[name],actions[name],base,bounds[ref],ref[0])
        scores,dist = cache[name]
        need(dist['comparator']==bounds[ref][0], 'shared stationary comparison')
        early.append(dict(figure=group[0],point=group[1],code=name,**dist))
        for variant in VARIANTS:
            details = scores[variant]
            rows.append(report(group,name,variant,details,bounds[ref]))
            if group[0]==10:
                # Same controls and stops, with the first rectangle alone
                # replacing the equal-total square as comparator.
                m,n,k,_ = geometries[name]
                alt = bounds[m,k]
                lo,hi,end,path,moves,budget,extra = details
                safe,bits = phase_margin.sufficient(m,n,lo,alt[2])
                radius = phase_margin.azimuth(m,m,k,lo,alt[2])
                change = dict(extra,safe_nrad=safe,sufficient_bits=bits,azimuth_nrad=radius)
                second.append(report(group,name,variant,details[:-1]+(change,),alt))
    if not pilot:
        need(len(cache)==705 and len(static)==98 and len(rows)==4977 and len(second)==504,
             'full proof population')
    return static,rows,counts(rows),early,second


def ticks(x):
    value = Decimal(x)
    a,b = value.as_integer_ratio()
    return a*T//b


def column(path):
    with path.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def crosscheck(rows,counts_table,early,second,full):
    """Only after verification, bind the commands to the displayed numbers."""
    travel = unique(((int(z['figure']),int(z['point'])),z) for z in column(JOINT/'points.csv'))
    main = unique(((f,int(r['point'])),r)
                  for f in (9,10,11) for r in column(MIS/f'figures/comm-{f:02}.csv')
                  if int(r['positions']) > 1)
    need(travel.keys()==main.keys() and len(main)==711, 'published keys')
    prior = unique(((int(r['figure']),int(r['point'])),r) for r in column(JOINT/'distances.csv'))
    need(prior.keys()==main.keys(), 'travel table keys')
    for r in early:
        x = prior[r['figure'],r['point']]
        need(r['code']==x['code'] and all(r[s]==int(x[s+'_exceeds_static']) for s in ('main','menu')),
             'earliest crossing')
    tol = T//10**8
    for r in rows:
        f,j,v = r['figure'],r['point'],r['mode']
        g,u = main[f,j],travel[f,j]
        need(g['case']==r['code']==u['code'], 'figure labels')
        field = 'original_free' if v=='free' else v
        z = ticks(u[field])
        need(ticks(r['route_lo'])-tol <= z <= ticks(r['route_hi'])+tol, 'route value')
        need(abs(ticks(u['comparator_upper'])-ticks(r['static_hi'])) <= tol and
             abs(ticks(u['comparator'])-ticks(r['static_lo'])) <= tol, 'stationary target')
        need((z > ticks(u['comparator_upper'])+EPS)==(r['verdict']=='separated'),
             'decision under published tolerance')
        if v=='free':
            a,b = ('square_control','square_ceiling') if f==10 else ('stationary','stationary_ceiling')
            need(abs(ticks(g['linear_snr'])-z) <= tol and
                 abs(ticks(g[a])-ticks(r['static_lo'])) <= tol and
                 abs(ticks(g[b])-ticks(r['static_hi'])) <= tol, 'main table comparison')
        elif v.startswith('joint_'):
            need(r['moves']==int(u['moves_'+v[-1]]), 'reported movement')
    for r in second:
        g = main[10,r['point']]
        u = travel[10,r['point']]
        need(r['figure']==10 and r['code']==g['case']
             and abs(ticks(g['stationary'])-ticks(r['static_lo'])) <= tol
             and abs(ticks(u['first_only'])-ticks(r['static_lo'])) <= tol
             and abs(ticks(g['stationary_ceiling'])-ticks(r['static_hi'])) <= tol,
             'additional first-layer comparison')
    if full:
        comparison = unique(((int(x['figure']),int(x['times'])),x) for x in column(JOINT/'summary.csv'))
        need(len(comparison)==9, 'number of summary rows')
        for r in counts_table:
            if r['mode']!='free':
                stage,n = r['mode'].split('_')
                z = comparison[r['figure'],int(n)]
                need(r['entries']==int(z['entries']) and
                     r['separated']==int(z[stage+'_above_bound']), 'summary consistency')


def products(static,rows,summary,early,second):
    out = {'stationary.csv':text(static),'summary.csv':text(summary),
           'same-first.csv':text(second),'comparison.csv':text(compare(rows,second,static))}
    for label in ('free','locked','joint'):
        out[label+'.csv'] = text([r for r in rows if r['mode'].startswith(label)])
    out['precision.csv'] = text(phase_margin.stats(rows,summary))
    out['first-gain.csv'] = text(early)
    out['travel-counts.csv'] = text(aggregate(early))
    import two_directions as rays
    full = len(rows)==4977
    opt,steps = rays.comparison(not full)
    for z in opt:
        # An independent global maximum is also available in these nine cases.
        # Neither the optimization output nor its travel table enters that bound.
        matched = [r for r in rows if r['figure']==11 and r['code']==z['code']]
        need(len(matched)==7, 'free and three restricted budgets')
        for r in matched:
            need(ticks(r['route_lo']) <= ticks(z['mobile_hi']) and
                 abs(ticks(r['static_hi'])-ticks(z['static_hi'])) <= 3,
                 'global two-direction cap or stationary interval')
            if r['mode']=='free':
                need(ticks(z['mobile_hi'])-ticks(r['route_lo']) <= T//10**8,
                     'two-direction control reaches the independent bound')
    out['two-directions.csv'],out['two-travel.csv'] = text(opt),text(steps)
    if full:
        out['separation.svg'] = render(summary)
        out['two-travel.svg'] = rays.plot(opt,steps)
    return out


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument('--pilot',action='store_true',help='eleven distinct geometries')
    cmd.add_argument('--independent',action='store_true',help='do not open existing result tables')
    cmd.add_argument('--write',type=Path,help='export certificates into an unused directory')
    args = cmd.parse_args()
    static,rows,summary,early,second = prove(args.pilot)
    result = products(static,rows,summary,early,second)
    if not args.independent:
        crosscheck(rows,summary,early,second,not args.pilot)
    if args.write:
        args.write.mkdir(parents=True)
        for f,data in result.items():
            (args.write/f).write_bytes(data.encode('utf8'))
    elif not args.independent and not args.pilot:
        for f,data in result.items():
            need((HERE/f).read_bytes()==data.encode('utf8'), 'certificate mismatch '+f)
    print(result['summary.csv'],end='')
    print(len(static),'stationary arrays,',len(rows),'routes and',len(second),'additional comparisons')


if __name__=='__main__':
    main()
