"""Sensitivity of guarded linear decisions and exact-threshold probe validity."""
import argparse
from decimal import Decimal,localcontext
from pathlib import Path
from math import nextafter,inf
import numpy as np

from records import packet,N,SIZE,key,require,HERE,write_new
from actual import Channel,check_cosine,legal,A_MIN,B_MIN,PROBE,PAD
from comparison import joint_data,bank
from report import sensitivity
from linear_check import (LEVEL,RADIUS,lower,upper,proposals,heuristics,exact_arrays,
                          rational,inside,power_gap)
from second_pass import inward
from test_step import program
from decimal_check import check
from angle_review import table,encode


def radial(c,lo,hi):
    """Bound the effect of measured power roundoff on the chosen linear model."""
    m = program(c)
    arr = exact_arrays(m)
    q = heuristics(m)
    h,candidates = proposals(m,q)
    signed,slack = power_gap(c.p)
    up = rational(max(slack,0.))
    cap = min(upper(arr,v,power=up) for v in (h,q['prices']))
    require(cap>=hi-1.e-14 and abs(signed)<5.e-14,'power slack scale')
    # A deliberately stricter plane than either the nominal or measured
    # plane. Its slack is much larger in magnitude than conversion error.
    if lo>=LEVEL:
        low,u = inside(m,arr,candidates)
        if low<LEVEL:
            low,_,u = inward(m,arr)
        g,D,b = arr
        move = (1.-1.e-7)*u-2.e-13*m['M'][:,0]
        x = lower((g,D,[rational(-1.e-13),*b[1:]]),move)
        valid = x is not None and x>=LEVEL
    else:
        valid = cap<LEVEL
    return signed,slack,cap,valid


def exact_probes(c):
    p,cfg = c.p,c.p['cfg']
    a,lim = p['angles'],c.limits
    x = c.base
    samples = checked_signs = checked_power = changed = flips = 0
    old = best = 0.
    for amp in (2.e-7,np.pi/18000.):
        for j in np.flatnonzero(lim):
            for sign in (1,-1):
                r = a.copy()
                r[j] = np.clip(r[j]+sign*amp,-lim[j],lim[j])
                if r[j]==a[j]:
                    continue
                samples += 1
                test = c.field(p,r)
                require(test['square']>1.e-16,'squared profile far from tiny threshold')
                A = test['overlap']
                initial = bool(legal(test) and (not c.band or test['cosine']>c.band))
                eligible = initial
                if c.band and abs(test['cosine']-c.band)<=1.e-13:
                    clear = True
                    for col in np.flatnonzero(abs(test['rays'])<=c.band+1.e-13):
                        pos = divmod(int(col),c.n)
                        u,v = pos
                        if (j//3!=u or j%3==2) and pos in c.centers:
                            good = c.centers[pos]>0.
                        else:
                            d = check_cosine(dict(p,angles=r),u,v)
                            good = abs(d)>Decimal('1.e-9')
                        checked_signs += 1
                        clear &= good
                    eligible = bool(legal(test) and clear)
                if abs(A/A_MIN-1.)<=1.e-5:
                    ratio,_ = check(p,r,A)
                    checked_power += 1
                    require(not c.band,'separate weak-signal and discontinuous probes')
                    eligible = ratio>1.
                change = test['utility']-x['utility']
                changed += int(initial!=eligible)
                flips += int(initial!=eligible and change>PROBE)
                if initial:
                    old = max(old,change)
                if eligible:
                    best = max(best,change)
    return dict(samples=samples,precision_cosines=checked_signs,precision_overlaps=checked_power,
                validity_changes=changed,material_changes=flips,original=old,refined=best)


def run(first,stop,after=False):
    rows,_,_,trials,values,controls = joint_data()
    if after:
        rows,values = sensitivity(rows,trials,values)
        controls.update(bank(HERE/'small'))
    totals = dict(states=0,positive_slack=0,model_agreement=0,max_radial_error=0.,
                  max_positive_slack=0.,max_increase=0.,max_corrected_below=0.,
                  samples=0,precision_cosines=0,precision_overlaps=0,validity_changes=0,
                  material_changes=0,old_peak=0.,new_peak=0.,probe_violations=0)
    detail = []
    for i in range(first,stop):
        t = rows[i]
        ij = key(t)
        if after and ij not in controls:
            continue
        p = packet(i)
        lo,hi = t['updated_lo'],t['updated_hi']
        if after:
            z = values[ij]
            w,phase,a = controls[ij]
            ref = dict(z,w_residual=z['beam'],phase_residual=z['phase'],rotation_residual=z['ordinary'])
            p = dict(p,w=w,phase=phase,angles=a,ref=ref)
            lo,hi = t['out_lo'],t['out_hi']
        c = Channel(p)
        error,gap,cap,ok = radial(c,lo,hi)
        q = exact_probes(c)
        totals['states'] += 1
        totals['positive_slack'] += int(gap>0.)
        totals['model_agreement'] += int(ok)
        totals['max_radial_error'] = max(totals['max_radial_error'],abs(error))
        totals['max_positive_slack'] = max(totals['max_positive_slack'],gap)
        totals['max_increase'] = max(totals['max_increase'],cap-hi)
        if hi<LEVEL:
            totals['max_corrected_below'] = max(totals['max_corrected_below'],cap)
        for item in ('samples','precision_cosines','precision_overlaps','validity_changes','material_changes'):
            totals[item] += q[item]
        totals['old_peak'] = max(totals['old_peak'],q['original'])
        totals['new_peak'] = max(totals['new_peak'],q['refined'])
        totals['probe_violations'] += int(q['refined']>PROBE)
        if q['validity_changes'] or not ok or q['refined']>PROBE:
            detail.append(dict(index=i,id=ij[0],seed=ij[1],after=int(after),low=lo,high=hi,
                               gap=gap,cap=cap,consistent=int(ok),**q))
    return totals,detail


def calculate(first,stop,after=False):
    totals,detail = run(first,stop,after)
    stem = 'after' if after else 'before'
    stem = f'{stem}-{first}-{stop}'
    blobs = {stem+'.json':encode(totals)}
    if detail:
        blobs[stem+'.csv'] = table(detail)
    return totals,blobs


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--first',type=int,default=0)
    cli.add_argument('--stop',type=int,default=N)
    cli.add_argument('--after',action='store_true')
    z = cli.parse_args()
    require(0<=z.first<z.stop<=N,'contiguous interval')
    totals,blobs = calculate(z.first,z.stop,z.after)
    write_new(z.output,blobs)
    print(encode(totals).decode(),end='')
