"""Verify 96 strict AP comparisons with integer arithmetic, from geometry.

No third-party dependencies. The only files read by the checker are
integer controls/prices and, in regression mode, the table being checked.
No earlier objective values are an input to the physical calculation.
"""
import argparse
import csv
from functools import lru_cache
import io
import json
from pathlib import Path

from dyadic import (I,S,ZERO,ONE,number,require,Column,energy,sub,
                    scale,linear,conjugate_product)
from physical import TERMINALS,M,RV,spacecraft
from grid import Q,pairs

HERE = Path(__file__).resolve().parent


def vec(values,n):
    require(isinstance(values,list) and len(values)==n,'integer array length')
    return values


def command(pair):
    sign,u = vec(pair,2)
    require(type(sign) is int and sign in (-1,1) and type(u) is int and
            abs(u) <= Q, 'phase coordinate')
    # This parametrization has exactly unit modulus before interval evaluation.
    den = Q**2 + u**2
    return number(sign*(Q**2-u**2),den),number(2*sign*u*Q,den)


def beam(row,n):
    return Column(tuple(number(q,Q) for q in vec(z,2)) for z in vec(row,n))


def feasible(setting,record):
    """A single physical design at each setting. All margins must be positive."""
    users = vec(record['commands'],6)
    x = [[(ONE,ZERO)]+[command(z) for z in vec(row,M)] for row in users]
    eta = [t[5]+energy(linear(t[4],q)) for t,q in zip(TERMINALS,x,strict=True)]
    signal = [ZERO]*6
    denominator = list(eta)
    transmit = []
    protected = ZERO
    sats = setting.links()
    for sat,streams in zip(sats,vec(record['beams'],len(sats)),strict=True):
        watts = ZERO
        for k,row in enumerate(vec(streams,6)):
            w = beam(row,sat.count)
            p = w.norm2()
            watts += p
            protected += energy(sat.protected.inner(w)) + sat.diffuse*p
            for i,path in enumerate(sat.users):
                # w^H(d+Jz). Only the k=i stream contributes to signal.
                mean = linear([w.inner(v) for v in path.cols],x[i])
                scatter = path.white*p+RV*sum(energy(w.inner(v)) for v in path.incoming)
                denominator[i] += scatter
                if i == k:
                    signal[i] += energy(mean)
                else:
                    denominator[i] += energy(mean)
        transmit.append(number(setting.power()) - watts)
    guard = setting.limit() - protected
    require(min(r.lo for r in transmit)>0 and guard.lo>0,
            (setting.name(),'power or protected terminal'))
    sinr = [s/d for s,d in zip(signal,denominator,strict=True)]
    low = min(r.lo for r in sinr)
    require(low > 0, (setting.name(),'positive lower bound'))
    return low, min(r.lo for r in transmit), guard.lo, max(r.hi-r.lo for r in sinr)


def weights(raw,n,strict):
    values = vec(raw,n)
    require(all(type(z) is int and z>=int(strict) for z in values)
            and sum(values)>0, 'integer weights')
    return [number(a,sum(values)) for a in values]


def triangle(size):
    for i in range(size):
        for j in range(i+1):
            yield i,j


@lru_cache(maxsize=96)
def products(db,latitude,rows,cols,k):
    """Lower-triangle data, independent of price and protection budget."""
    sat = spacecraft(db,latitude,rows,cols)
    v = sat.users[k].cols
    z = [sat.protected.inner(a) for a in v]
    g = TERMINALS[k][4]
    return [(i==j,v[i].inner(v[j]),conjugate_product(z[i],z[j]),
             conjugate_product(g[i],g[j])) for i,j in triangle(M+1)]


def majorant(table, beta):
    """Upper endpoint of P(A-beta G), keeping signed diagonal terms."""
    total = 0
    for diag,a,g in table:
        if diag:
            total += (a[0]-beta*g[0]).hi
        else:
            total += 2*energy(sub(a,scale(g,beta))).root().hi
    return I(total,total)


def stream_bound(table,user):
    """A valid bound after zero or more fractional updates, with outward rounding."""
    n,lo,hi = TERMINALS[user][5:]
    require(lo.lo>0 and hi.hi>=lo.lo, 'external range')
    beta = (majorant(table,ZERO)/lo).upper()
    for _ in range(5):
        e = (majorant(table,beta)-beta*n).upper()
        if e.hi >= 0:
            break
        beta = (beta + e/hi).upper()
    require(beta.lo>0, 'positive price bound')
    return beta


def limit(setting,record):
    """Ignore all other mean interference and the colored part of V.

    With user prices t_i/eta_i, each remaining cost matrix is
    a I + b h h^H for a single protected-terminal channel h.
    """
    sats = setting.links()
    t = weights(record['lambda'],6,True)
    rho = weights(record['rho'],len(sats)+1,False)
    scores = []
    for j,sat in enumerate(sats):
        b = rho[0]/setting.limit()
        a = (rho[j+1]/setting.power() + b*sat.diffuse
             + sum(t[i]*path.white/TERMINALS[i][7] for i,path in enumerate(sat.users)))
        require(a.lo>0 and b.lo>=0, 'positive rank-one inverse')
        h2 = sat.protected.norm2()
        factor = b/(a*(a+b*h2))
        rows = setting.rows or 4
        for k in range(6):
            cache = products(setting.db,sat.latitude,rows,sat.count//rows,k)
            table = [(diag,sub(scale(l,ONE/a),scale(r,factor)),g)
                     for diag,l,r,g in cache]
            scores.append((t[k]*stream_bound(table,k)).hi)
    return max(scores),len(scores)


def read(root):
    out = {}
    for stem in ('M0','M1','S0','S1'):
        raw = json.loads((root/(stem+'.json')).read_bytes())
        require(not out.keys() & raw.keys(),'distinct case names')
        out.update(raw)
    require(len(out)==120,'setting count')
    return out


def decimal(x,up=False,digits=10):
    """An exact decimal outside the dyadic bound, always positive here."""
    d = 10**digits
    n = (x*d + (S-1 if up else 0))//S
    require(n>0,'print precision')
    return f'{n//d}.{n%d:0{digits}d}'


def check(records,pilot=False):
    lows,highs = {},{}
    results = []
    for multi,single in pairs():
        if pilot and (multi.cents!=11 or multi.db!=20):
            continue
        win,lose = (multi,single) if single.latitude==1250 else (single,multi)
        w,l = win.name(),lose.name()
        if w not in lows:
            lows[w] = feasible(win,records[w]['achievable'])
        if l not in highs:
            highs[l] = limit(lose,records[l]['upper'])
        low,p,g,width = lows[w]
        high,n = highs[l]
        require(low>high,(w,l,'no strict separation'))
        gap = low-high
        results.append(dict(multi=multi.name(),single=single.name(),
                    leo_db=multi.db,limit_cents=multi.cents,rows=single.rows,
                    latitude_mdeg=single.latitude,winner=w,loser=l,
                    achieved_floor=decimal(low),opponent_ceiling=decimal(high,True),
                    gap_floor=decimal(gap),watts_margin=decimal(p,False,12),
                    gt_margin=decimal(g,False,12),streams=n))
    count = (3,3,4,30) if pilot else (72,72,96,720)
    checked = sum(x[1] for x in highs.values())
    require((len(lows),len(highs),len(results),checked)==count,'verification scope')
    if not pilot:
        require(set(lows)|set(highs)==set(records) and
                sum(len(r) for r in records.values())==144,'all roles')
    body = io.StringIO()
    writer = csv.DictWriter(body,fieldnames=list(results[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(results)
    return body.getvalue(),dict(rows=len(results),low=len(lows),high=len(highs),
                               streams=checked,largest_width_units=max(t[3] for t in lows.values()))


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--witnesses',type=Path,default=HERE/'witnesses')
    cli.add_argument('--pilot',action='store_true',help='four settings at 20 dB and 0.11')
    cli.add_argument('--write',type=Path,help='write results to a new file')
    opt = cli.parse_args()
    table,info = check(read(opt.witnesses),opt.pilot)
    if opt.write:
        with opt.write.open('x',encoding='utf8',newline='\n') as f:
            f.write(table)
    elif opt.pilot:
        print(table.rstrip())
    else:
        require((HERE/'separation.csv').read_text('utf8')==table,'regression table')
    print(info)
