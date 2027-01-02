"""Test coupled angle displacements indicated by the guarded linear proof.

Keep W, the phase and the third angle of each panel fixed. No joint
optimization, design transfer or replacement of any archived winner.
"""
import argparse
from decimal import Decimal as D,localcontext
from itertools import combinations
import math
from pathlib import Path

import numpy as np

from angle_inputs import HERE,controls,csv_rows,read,require
from angle_review import table,encode
import decimal_check as dec
from field_check import basis,panel,receiver
from guard_check import GAMMA,AT,LABEL
from linear_check import RADIUS,LEVEL

PAD = 1.e-12
FRACTIONS = (1.,.875,.75,.5,.25,.125,.0625)
AXES = ('x_bs','y_bs','z_bs','x_ris','y_ris','z_ris')


def project(M,b,u):
    """Nearest point of a 2-D intersection Mv>=b, via line projections and vertices."""
    def acceptable(v):
        return np.all(M@v-b>=-2.e-16)
    if acceptable(u):
        return u
    proposals = []
    for m,a in zip(M,b,strict=True):
        if m@m>1.e-24:
            proposals.append(u+m*((a-m@u)/(m@m)))
    for i,j in combinations(range(len(b)),2):
        A = M[[i,j]]
        if abs(np.linalg.det(A))>1.e-12:
            proposals.append(np.linalg.solve(A,b[[i,j]]))
    return min((v for v in proposals if acceptable(v)),key=lambda v:np.linalg.norm(v-u))


def lift(r,h,rays):
    """Move in the tangent plane of the unit normal, then renormalize it."""
    _,_,n,dn = basis(r)
    J = np.column_stack((dn[0][2],dn[1][2]))
    c = rays@n
    mask = abs(c)<=2*RADIUS
    M = np.sign(c[mask,None])*(rays[mask]@J)
    b = GAMMA+PAD-abs(c[mask])
    v = project(M,b,h)
    require(np.linalg.norm(v)<=RADIUS,'tangent length')
    x,y,z = n+J@v
    # atan2 recovers the two angles independently of the common length.
    return np.array([math.atan2(-y,z),math.atan2(x,math.hypot(y,z))])


def target_cases():
    model = {r['number']:r for k in range(1,5) for r in read(HERE/f'proof-{k}.json')}
    prices = {r['number']:r for k in range(1,5) for r in read(HERE/f'guard-{k}.json')}
    people = list(controls())
    keys = {int(p['number']):p for p in csv_rows(HERE/'controls.csv')}
    last = {(p['setting'],p['seed']):p for p,_,_ in people if p['part']>=3}
    local = {(t['id'],t['seed']):t for t in csv_rows(HERE/'guard.csv') if t['stage']!='start'}
    require(len(local)==63,'all corresponding home cases')
    for t in local.values():
        if float(t['refined_lower'])<LEVEL:
            continue
        i = int(t['number'])
        p = people[i-1][0]
        z = last[p['setting'],p['seed']]
        require(p['number']==i and p['cfg'][3]==0 and keys[i]['clear']=='1' and
                all(np.array_equal(p[k],z[k]) for k in ('cfg','angles','phase','w','sample')),
                'same control as latest merged update')
        u = model[i]['directions'][LABEL]
        for name in AT:
            pair = prices[i]['witness'][name]
            if pair:
                u = pair[1]
        limits = np.asarray(model[i]['limits'])
        active = np.flatnonzero(limits>0)
        d = np.zeros(6)
        d[active] = u[-len(active):]
        d[2::3] = 0.
        yield p,z['number'],limits,d,float(t['refined_lower'])


def one_control(packet,last,limits,step,predicted):
    cfg,r = packet['cfg'],packet['angles']
    raw = [panel(packet,j) for j in range(1+int(cfg[7]>=0))]
    center = receiver(packet,raw,r)
    trials = []
    for scale in FRACTIONS:
        for method in ('straight','normal'):
            a = r.copy()
            for j,geom in enumerate(raw):
                sl = slice(3*j,3*j+2)
                if limits[3*j]:
                    a[sl] = (r[sl]+scale*step[sl] if method=='straight'
                             else lift(r[3*j:3*j+3],scale*step[sl],geom[0]))
            q = receiver(packet,raw,a,{})
            movement = float(np.linalg.norm(a-r))
            margin = np.min(np.sign(center['rays'])*q['rays'])-GAMMA
            box = max(np.max(abs(a)-limits),0.)
            valid = box==0. and 0.<movement<=RADIUS and q['overlap']>1.e-14 and q['square']>1.e-20
            eligible = valid and margin>PAD*.5
            free = q['gradient'][-6:].copy()
            free[((a>=limits)&(free>0.))|((a<=-limits)&(free<0.))] = 0.
            other = max(q['w_residual'],q['phase_residual'])
            item = dict(number=packet['number'],latest=last,id=packet['setting'],seed=packet['seed'],
                        method=method,scale=scale,radians=movement,margin=margin,
                        box=box,same_side=int(valid and margin>0.),eligible=int(eligible),
                        model_gain=predicted,old_utility=center['utility'],utility=q['utility'],
                        gain=q['utility']-center['utility'],rate=q['rate'],nmse=q['nmse'],
                        overlap=q['overlap'],square=q['square'],w_residual=q['w_residual'],
                        phase_residual=q['phase_residual'],residual_floor=other,
                        ordinary=max(other,np.linalg.norm(free)),**dict(zip(AXES,a,strict=True)))
            trials.append(item)
    return trials


def high_precision(packet,r,digits):
    """Direct scalar propagation, recomputing the entire 66-direction loss."""
    with localcontext() as ctx:
        ctx.prec = digits
        n = int(packet['cfg'][2])
        raw = packet['sample']
        def paths(j):
            fields = dec.panel(packet,r,j,range(2*n+68))
            taps = raw[8*n*j:8*n*(j+1)].reshape(n,8)
            block = []
            for h in range(n):
                gains = [(dec.val(taps[h,u+4])/(200 if j else 20),
                          dec.val(taps[h,u+6])/(200 if j else 20)) for u in (0,1)]
                block.append([dec.add(dec.mul(gains[0],x),dec.mul(gains[1],y))
                              for x,y in zip(fields[2*h],fields[2*h+1],strict=True)])
            return block+fields[2*n:-2],fields[-2:]
        direct,send = paths(0)
        if packet['cfg'][7]>=0:
            ris,reply = paths(1)
            phase = [dec.pair(z) for z in packet['phase']]
            for i,wave in enumerate(ris):
                f = [dec.mul(x,y) for x,y in zip(phase,wave,strict=True)]
                for k in (0,1):
                    gain = dec.val(raw[k-4])/20,dec.val(raw[k-2])/20
                    z = dec.mul(gain,dec.dot(reply[k],f))
                    direct[i] = [dec.add(x,dec.mul(z,y)) for x,y in zip(direct[i],send[k],strict=True)]
        beams = [[dec.pair(z) for z in col] for col in packet['w'].T]
        rates = D(0)
        targets = []
        for j,wave in enumerate(direct):
            amplitudes = [dec.dot(wave,v) for v in beams]
            scores = [x*x+y*y for x,y in amplitudes]
            total = sum(scores)
            if j<n:
                power = total+D('.001')
                rates += (power/(power-scores[j])).ln()/D(2).ln()
            else:
                targets.append(total)
        scale = (targets[40]+targets[57])/sum(t*t for t in targets)
        err = sum((scale*t-int(i in (40,57)))**2 for i,t in enumerate(targets))/2
        return rates-err*dec.val(packet['cfg'][5])


def evaluate():
    attempts,winners = [],[]
    for packet,last,lim,step,pred in target_cases():
        trials = one_control(packet,last,lim,step,pred)
        attempts.extend(trials)
        # Only compare trials carrying an additional sign margin. The zero
        # change remains available if all such directions lose utility.
        moves = [t for t in trials if t['eligible'] and t['gain']>0.]
        if not moves:
            continue
        best = max(moves,key=lambda r:r['gain']).copy()
        a = np.array([best[z] for z in AXES])
        def difference(digits):
            with localcontext() as ctx:
                ctx.prec = digits
                return high_precision(packet,a,digits)-high_precision(packet,packet['angles'],digits)
        x,y = difference(42),difference(62)
        require(abs(x-y)<D('1.e-31') and abs(float(y)-best['gain'])<1.e-8,'two-precision utility')
        best['decimal_gain'] = float(y)
        winners.append(best)
    require(len(attempts)==7*len(FRACTIONS)*2,'all seven linear flags')
    meta = dict(cases=7,trials=len(attempts),eligible=sum(t['eligible'] for t in attempts),
                straight=sum(t['same_side'] for t in attempts if t['method']=='straight'),
                normal=sum(t['same_side'] for t in attempts if t['method']=='normal'),
                improvements=len(winners),above_1e_6=sum(r['decimal_gain']>1.e-6 for r in winners),
                max_gain=max(r['decimal_gain'] for r in winners),
                min_gain=min(r['decimal_gain'] for r in winners),
                residual_floor_over_1e_5=sum(r['residual_floor']>1.e-5 for r in winners),
                smallest_margin=min(r['margin'] for r in winners),
                max_discrepancy=max(abs(r['decimal_gain']-r['gain']) for r in winners))
    return meta,attempts,winners


def run(folder=HERE,generate=False):
    stats,attempts,winners = evaluate()
    if generate:
        folder.mkdir(parents=True,exist_ok=False)
        for k,b in [('coupled.csv',table(attempts)),('directions.csv',table(winners)),('steps.json',encode(stats))]:
            with (folder/k).open('xb') as f:
                f.write(b)
    else:
        for series,name in ((attempts,'coupled.csv'),(winners,'directions.csv')):
            for a,b in zip(series,csv_rows(folder/name),strict=True):
                for k in ('number','method','scale','latest','id','seed','eligible'):
                    require(a[k]==(b[k] if k=='method' else float(b[k])),'trial identity and margin')
                for k in ('utility','gain','rate','nmse','overlap','square','ordinary','residual_floor',*AXES):
                    require(abs(a[k]-float(b[k]))<1.e-8*max(1.,abs(a[k])),'step '+k)
                if 'decimal_gain' in a:
                    require(abs(a['decimal_gain']-float(b['decimal_gain']))<1.e-12,'decimal gain')
        for k,y in read(folder/'steps.json').items():
            require(abs(stats[k]-y)<1.e-9,k)
    return stats


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--new',type=Path,help='emit available steps in a new directory')
    cli.add_argument('--check',type=Path,default=HERE)
    args = cli.parse_args()
    print(run(args.new or args.check,args.new is not None))
