"""Post-solve diagnostics and paired bridge comparisons.

Only public channel inputs and the fresh commands in this directory are
read. The companion plots are generated from the resulting numeric rows.
"""
import argparse
import csv
from io import StringIO
from pathlib import Path
from types import SimpleNamespace
import json
import numpy as np

from bridge_model import (Case, CASES, HERE, DRAWS, NAMES, need, scene, closest, vector,
                          turn_pose)
from field_replay import (arrays, bank, metrics, verify_endpoint, score, reflected,
                          field_floor, discrepancy)
from design import stable
from beam import update
from solve_bridge import TOL, local
from horizon import CUT, orientation

EPS = 1.e-6
BEAM = 32
KEYS = ('utility','rate','nmse')


def table(rows):
    f = StringIO(newline='')
    out = csv.DictWriter(f,list(rows[0]),lineterminator='\n')
    out.writeheader()
    for entry in rows:
        need(entry.keys()==rows[0].keys(),'table columns')
        row = {}
        for k,v in entry.items():
            if isinstance(v,(float,np.floating)):
                need(np.isfinite(v),'finite row '+k)
                v = format(v,'.13g')
            row[k] = v
        out.writerow(row)
    return f.getvalue()


def se(x):
    return np.std(x,ddof=1)/np.sqrt(len(x))


def reduced(v):
    return {k:v[k] for k in KEYS}


def minus(left,right):
    return {k:left[k]-right[k] for k in KEYS}


def average(left,right):
    return {k:(left[k]+right[k])*.5 for k in KEYS}


def stats(b,name,contrast,method,delta,ok=None):
    if ok is None:
        ok = np.ones(100,bool)
    n = int(sum(ok))
    need(n>1 and len(ok)==100,'paired estimates')
    u = delta['utility'][ok]
    r,e = delta['rate'][ok],delta['nmse'][ok]
    need(np.max(abs(u-(r-10*e)))<2.e-9,'utility decomposition')
    return dict(b=b,scheme=name,contrast=contrast,method=method,n=n,
                mean=u.mean(),se=se(u),up=sum(u>EPS),down=sum(u< -EPS),
                rate=r.mean(),rate_se=se(r),nmse=e.mean(),nmse_se=se(e))


def probes(x,w,p,r,base):
    """One-coordinate probes with actual visibility and hardware limits."""
    report = {}
    for label,amount in (('small',2.e-7),('large',np.deg2rad(.01))):
        best = np.zeros(len(w))
        for j in np.flatnonzero(x.limits):
            for d in (-amount,amount):
                trial = r.copy()
                trial[:,j] = np.clip(r[:,j]+d,-x.limits[j],x.limits[j])
                cache = x.channels(trial)
                q = x.metrics(w,x.field(cache,p))
                good = stable(x,cache)&(q['overlap']>1.e-14)&(q['inv']>0.)
                best = np.maximum(best,np.where(good,q['utility']-base,0.))
        report[label] = best
    return report


def replay_side(x,state,scored,saved):
    """Rebuild branch normals from the terminal controls where needed."""
    w,p,r = state
    near = np.minimum.reduce([abs(side[2]).min(axis=(1,2)) for side in
                         x.channels(r)[3][2:] if side is not None])
    horizon = np.array(scored['rotation'],copy=True)
    slack = np.zeros(len(r))
    if x.limits.any():
        for j in np.flatnonzero(near<=CUT):
            y = x.subset(np.array([j]))
            angles = r[j]
            z = local(y,0,w[j],p[j],angles)
            note = orientation(y,z,angles)[-1]
            horizon[j],slack[j] = note['horizon'],note['slack']
    for values,key in ((horizon,'horizon'),(slack,'slack')):
        need(np.max(abs(values-saved[key])/(1.+abs(values)))<1.e-7,'side status '+key)
    return np.maximum.reduce([scored['precoder'],scored['phases'],horizon,slack])


def audit(root):
    solved = {}
    cases,details = [],[]
    for c in CASES:
        z = json.loads((root/'states'/c.file).read_bytes())
        key,(w,p,r),a,m,errors = verify_endpoint(z)
        need(key==c,'state index')
        e,t = z['end'],z['trust']
        x = scene(c)
        cache = x.channels(r)
        need(stable(x,cache).all(),'admissible terminal masks')
        native = x.diagnostics(w,p,r)
        for k,v in e.items():
            need(np.max(abs(native[k]-v)/(1.+abs(native[k])))<1.e-7,'state readback '+k)
        ordinary = np.maximum.reduce([e['precoder'],e['phases'],e['rotation']])
        side = replay_side(x,(w,p,r),native,t)
        check = probes(x,w,p,r,np.array(e['utility']))
        best = np.maximum(check['small'],check['large'])
        active = a.visible().sum(1) if x.enabled else np.zeros(len(w),int)
        modes = np.array(t['reason'])
        solve_ok = (side<=TOL)&(best<=EPS)
        for j in range(100):
            details.append(dict(case=c.number,draw=j+1,active=active[j],
                                ordinary=ordinary[j],side=side[j],small=check['small'][j],
                                large=check['large'][j],outcome=modes[j]))
        row = dict(case=c.number,b=c.b,scheme=c.scheme,sign=c.sign,mirror=int(c.mirror),
                   n=len(w),utility=m['utility'].mean(),utility_se=se(m['utility']),
                   rate=m['rate'].mean(),rate_se=se(m['rate']),nmse=m['nmse'].mean(),
                   nmse_se=se(m['nmse']),zero=sum(active==0),one=sum(active==1),two=sum(active==2),
                   ao=sum(z['ao']['outer']),joint=sum(z['joint']['steps']),
                   trust=sum(t['steps']),trials=sum(t['trials']),residual=sum(ordinary<=TOL),
                   budget=sum(modes=='budget'),no_progress=sum(modes=='no_progress'),
                   roundoff=sum(modes=='roundoff'),side=sum(side<=TOL),probe=sum(best>EPS),
                   max_gain=best.max(),side_and_probe=sum(solve_ok),
                   max_feasibility=max(errors[k] for k in ('power','modulus','angle')),
                   max_metric=max(errors[k] for k in KEYS))
        need(row['residual']+row['budget']+row['no_progress']+row['roundoff']==100,'stops')
        cases.append(row)
        solved[c]=SimpleNamespace(c=c,w=w,p=p,r=r,a=a,m=m,active=active,ok=solve_ok)
    return solved,cases,details


def beam_only(target,source,field,raw):
    # Fix the original surface and both mechanical poses. Only the six
    # digital streams are updated. The source W is an allowed incumbent.
    ok = raw['guard']
    where = np.flatnonzero(ok)
    x = scene(target,tuple(where+1))
    w = source.w[where].copy()
    f = field[where]
    last = None
    trials = np.zeros(len(source.w),int)
    for _ in range(BEAM):
        w,last,n = update(x,f,w,last)
        trials[where] += n
    W = source.w.copy()
    W[where] = w
    after = score(W,field)
    need(abs((abs(W)**2).sum((1,2))-1.).max()<1.e-9 and
         np.all(after['guard'][where]) and
         np.min(after['utility']-raw['utility'])>=-1.e-8,'digital step')
    return after,trials,W


def hardware(A,B):
    """Switch the bridge while retaining the source command and sample."""
    c,t = A.c,B.c
    need(c.point==t.point and not (c.mirror or t.mirror),'same physical sample')
    a,w,p = A.a,A.w,A.p
    left,right = a.bridge(c.sign),a.bridge(t.sign)
    q = closest(left,right,p)
    need(abs(abs(q)-1.).max()<1.e-9,'unit correction')
    new_field = a.field(t.sign,p)
    raw = score(w,new_field)
    fit = metrics(a,t.sign,w,q)
    beam,trials,W = beam_only(t,A,new_field,raw)
    # Verify the one-ray identity on each actual path separately, with
    # the unused path removed and no power rescaling.
    single = np.zeros(100)
    tap1,tap2 = a.parts(c.sign),a.parts(t.sign)
    for j in (0,1):
        u,v = tap1[:,:,j],tap2[:,:,j]
        z = closest(u,v,p)
        err = (u*p[:,None,:]-v*z[:,None,:])@a.g
        single = np.maximum(single,np.linalg.norm(err,axis=(1,2)))
    ref = reflected(a,c.sign,p)
    norm = np.linalg.norm(ref,axis=(1,2))
    unchanged = np.linalg.norm(ref-reflected(a,t.sign,p),axis=(1,2))
    restored = np.linalg.norm(ref-reflected(a,t.sign,q),axis=(1,2))
    before = discrepancy(left,right,p,p)
    after = discrepancy(left,right,p,q)
    need(np.max(after-before)<1.e-10 and np.max(single)<1.e-9,'single ray and fit')
    lower = np.zeros(100)
    for i in np.flatnonzero(A.active==2):
        val,s = field_floor(left[i],right[i],a.g[i],p[i])
        need(abs(s-norm[i])<1.e-8 and val<=min(unchanged[i],restored[i])+1.e-8,
             'dual inequality for both commands')
        lower[i] = val
    scale = np.maximum(1.,norm)
    need(np.all(restored[A.active<=1]<1.e-9),'matched response with at most one active ray')
    need(np.all(abs(A.m['utility']-raw['utility'])[A.active==0]<1.e-8),'blocked bridge')
    gap = lower/scale
    # Never use the hardware tests to seed the matched optimization.
    contrast = c.sign+'-'+t.sign
    rows = []
    method = (('source',A.m),('fixed',raw),('digital',beam),('align',fit),('cold',B.m))
    for i in range(100):
        row = dict(b=c.b,scheme=c.scheme,draw=i+1,source=c.number,other=t.number,
                   active=A.active[i],active_new=B.active[i],trials=trials[i],
                   field_norm=norm[i],unchanged=unchanged[i],aligned=restored[i],
                   floor=lower[i],bridge_before=before[i],bridge_after=after[i],
                   single=single[i])
        for key,m in method:
            for r in KEYS:
                row[key+'_'+r] = m[r][i]
            row[key+'_ok'] = int(m['guard'][i])
        rows.append(row)
    summary = []
    for label,m in method[1:]:
        summary.append(stats(c.b,c.scheme,contrast,label,minus(m,A.m),m['guard']))
    both = A.ok&B.ok
    if both.sum()>1:
        summary.append(stats(c.b,c.scheme,contrast,'cold_both_pass',minus(B.m,A.m),both))
    activity = dict(b=c.b,scheme=c.scheme,contrast=contrast,
                    zero=sum(A.active==0),one=sum(A.active==1),two=sum(A.active==2),
                    floor_count=sum(gap>EPS),max_single=single.max(),
                    max_aligned_single=max(restored[A.active<=1],default=0.),
                    min_two_floor=min(gap[A.active==2],default=''),
                    blocked_becomes_visible=sum((A.active==0)&(B.active>0)),
                    visible_becomes_blocked=sum((A.active>0)&(B.active==0)),
                    digital_calls=sum(trials))
    return rows,summary,activity,dict(source=c.number,other=t.number,w=vector(W))


def control(data,b,name,sign,mirror=False):
    # With no RIS tilt the sign/mirror symmetry is exact, so the command
    # on the partner problem is already available without another solve.
    case = Case(b,name,sign,mirror)
    if mirror and case.point.ris==0:
        need(sign in 'HT','symmetry domain')
        case = Case(b,name,'T' if sign=='H' else 'H')
    return data[case]


def best(rows):
    """Select the largest utility, then take R and E from the same row."""
    u = np.stack([z['utility']for z in rows])
    index = np.argmax(u,axis=0)
    return {k:np.stack([z[k] for z in rows])[index,np.arange(len(index))] for k in KEYS}


def nested(data,b,name,sign,mirror=False):
    # Feasible lower bounds using only controls trained at the same or
    # narrower limits, without changing b, the bridge sign or the channel.
    cfg = Case(b,name,sign,mirror)
    choices = [name]+[t for t in NAMES[:4] if t!=name and
                      cfg.point.contains(Case(b,t,sign).point)]
    return best([control(data,b,v,sign,mirror).m for v in choices])


def rotated(data,b,name):
    """Mirror both RIS-facing bridge azimuths and compensate the RIS tilt."""
    ref = control(data,b,name,'H')
    alt = control(data,b,name,'T')
    raw = bank()
    outside = arrays(raw,ref.r,b,True)
    aligned = arrays(raw,turn_pose(ref.r),b,True)
    difference = np.linalg.norm(ref.a.bridge('H')-aligned.bridge('T'),axis=(1,2))
    need(difference.max()<1.e-9,'bridge symmetry')
    need(np.array_equal(ref.a.ris[:,-2:]>0.,aligned.ris[:,-2:]>0.),'compensated masks')
    same_pose = np.any((ref.a.ris[:,-2:]>0.)!=(outside.ris[:,-2:]>0.),axis=1)
    switch = np.count_nonzero((ref.a.ris[:,:-2]>0.)!=(aligned.ris[:,:-2]>0.),axis=1)
    f = aligned.field('T',ref.p)
    delta = np.linalg.norm(ref.a.field('H',ref.p)-f,axis=(1,2))
    matched = score(ref.w,f)
    fixed = ref.c.point.ris==0
    if fixed:
        need(delta.max()<1.e-9 and not same_pose.any() and not switch.any(),
             'mirrored fixed RIS')
        other = arrays(raw,alt.r,b,True)
        need(abs(other.field('H',alt.p)-alt.a.field('T',alt.p)).max()<1.e-9,
             'reverse fixed RIS symmetry')
    basis = minus(alt.m,ref.m)
    reverse = minus(control(data,b,name,'T',True).m,control(data,b,name,'H',True).m)
    paired = average(basis,reverse)
    limits = []
    for parity in (False,True):
        limits.append(minus(nested(data,b,name,'T',parity),nested(data,b,name,'H',parity)))
    envelope = average(*limits)
    if fixed:
        need(all(np.max(abs(v))==0. for v in paired.values()),'paired cancellation')
        # Ties can change the component chosen in an enlarged set.
        need(np.max(abs(envelope['utility']))<1.e-10,'nested symmetry')
    items = [stats(b,name,'H-T',label,q) for label,q in
             (('mirrored',reverse),('antithetic',paired),('nested',limits[0]),
              ('nested_antithetic',envelope))]
    items.append(stats(b,name,'H-T','turn',minus(matched,ref.m),matched['guard']))
    info = []
    for i in range(len(ref.w)):
        info.append(dict(b=b,scheme=name,draw=i+1,flip_if_unturned=int(same_pose[i]),
                         other_signs_changed=switch[i],bridge_error=difference[i],
                         field_change=delta[i],turn_ok=int(matched['guard'][i]),
                         turn_change=matched['utility'][i]-ref.m['utility'][i],
                         original=basis['utility'][i],mirror=reverse['utility'][i],
                         antithetic=paired['utility'][i],
                         nested=limits[0]['utility'][i],nested_antithetic=envelope['utility'][i]))
    return items,info


def rotations(data):
    rows = []
    for b in (2,0):
        for bs in ('Rot','Fix'):
            moving,rest = bs+'+Rot',bs+'+Fix'
            gains = {}
            for sign in 'HTC':
                direct = minus(control(data,b,moving,sign).m,control(data,b,rest,sign).m)
                combined = minus(nested(data,b,moving,sign),nested(data,b,rest,sign))
                need(combined['utility'].min()>=-1.e-10,'nested limits')
                rows.append(stats(b,bs,sign,'cold',direct))
                rows.append(stats(b,bs,sign,'nested',combined))
                gains[sign] = direct
            for t in 'TC':
                rows.append(stats(b,bs,'H-'+t,'change',minus(gains[t],gains['H'])))
    return rows


def assemble(root):
    data,cases,details = audit(root)
    out = {'solves.csv':table(cases),'tests.csv':table(details),
           'rotation.csv':table(rotations(data))}
    paired,activity,mirror = [],[],[]
    for left,right in (('H','T'),('T','H'),('H','C')):
        rows = []
        for b in (2,0):
            digital = []
            for name in NAMES[:4]:
                A = control(data,b,name,left)
                B = control(data,b,name,right)
                block,scores,vis,beam = hardware(A,B)
                digital.append(beam)
                rows.extend(block)
                paired.extend(scores)
                activity.append(vis)
                if (left,right)==('H','T'):
                    q,t = rotated(data,b,name)
                    paired.extend(q)
                    mirror.extend(t)
            out[f'digital-{left.lower()}-{right.lower()}-{b}.json'] = (
                json.dumps(digital,separators=(',',':'),allow_nan=False)+'\n')
        out[f'hardware-{left.lower()}-{right.lower()}.csv'] = table(rows)
    out.update({'paired.csv':table(paired),'activity.csv':table(activity),'mirror.csv':table(mirror)})
    from bridge_charts import figures
    out.update(figures(paired,activity))
    report = dict(cases=len(cases),entries=len(details),
                  residual=int(sum(v['residual'] for v in cases)),
                  passes=int(sum(v['side_and_probe'] for v in cases)),
                  max_gain=float(max(v['max_gain'] for v in cases)),
                  max_score=float(max(v['max_metric'] for v in cases)),
                  max_feasibility=float(max(v['max_feasibility'] for v in cases)),
                  max_single=float(max(v['max_single'] for v in activity)),
                  bridge_mirror=float(max(v['bridge_error'] for v in mirror)))
    return out,report


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--states-root',type=Path,default=HERE,help='parent of states/')
    cli.add_argument('--out',type=Path,help='new output directory')
    args = cli.parse_args()
    data,report = assemble(args.states_root)
    print(json.dumps(report,allow_nan=False,indent=2))
    if args.out:
        args.out.mkdir(parents=True)
        for f,s in data.items():
            with (args.out/f).open('xb') as stream:
                stream.write(s.encode('utf8'))
        return
    # Tables involving independent linear algebra can differ in final
    # digits between systems. Compare the values with explicit tolerances.
    for name,s in data.items():
        file = HERE/name
        if name.endswith('.csv'):
            a = csv.reader(StringIO(s))
            b = csv.reader(StringIO(file.read_text(encoding='utf8')))
            for line,other in zip(a,b,strict=True):
                for x,y in zip(line,other,strict=True):
                    if x!=y:
                        need(np.isclose(float(x),float(y),atol=2.e-8,rtol=2.e-7),
                             'table difference '+name)
        elif name.endswith('.json'):
            for w,z in zip(json.loads(s),json.loads(file.read_bytes()),strict=True):
                need(w['source']==z['source'] and w['other']==z['other']
                     and np.allclose(w['w'],z['w'],atol=2.e-8,rtol=2.e-7),
                     'digital command differs '+name)
        else:
            need(file.read_bytes()==s.encode('utf8'),'drawing differs '+name)


if __name__=='__main__':
    main()
