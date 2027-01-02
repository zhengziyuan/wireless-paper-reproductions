"""Ablate the chosen control changes on the same receiving draw.

These are fixed component substitutions. No additional line search, angle
selection or electronic optimization is performed. In particular, the best
individual substituted axis is not the optimum over that coordinate.
"""
from argparse import ArgumentParser
from decimal import Decimal
from pathlib import Path
import numpy as np

from records import HERE,N,packet,require,key,write_new,power
from actual import Channel,PAD,GAIN,LIMIT,PROBE,check_cosine,legal
from comparison import joint_data,bank,close
from report import sensitivity
from angle_review import table,encode


def same_side(c,r,z):
    """Check sign and nominal guard, without imposing a new 5e-13 cushion."""
    signed = c.sigma*z['rays']-c.band
    if np.min(signed)<-PAD:
        return False
    for u in np.flatnonzero(signed<=PAD):
        j,k = divmod(int(u),c.n)
        if (j,k) in c.centers and np.array_equal(
                r[j*3:j*3+2],c.p['angles'][j*3:j*3+2]):
            if c.centers[j,k]<=0.:
                return False
            continue
        val = check_cosine(dict(c.p,angles=r),j,k)
        if (val>0)!=(c.sigma[u]>0.) or val.copy_abs()<=(Decimal('1e-9') if c.band else Decimal(0)):
            return False
    return True


def angles(c,r):
    q = c.field(c.p,r)
    if not same_side(c,r,q):
        return None
    # A close-to-floor component combination would require a separate
    # decimal overlap decision. Retain a test for this rather than guessing.
    require(q['overlap']>1.e-10 and q['square']>1.e-15 and legal(q),'strong single-axis overlap')
    margin = c.margin(q)
    delta = q['utility']-c.base['utility']
    strict = margin>.5*PAD
    passes = False
    if strict and delta>GAIN:
        p = dict(c.p,angles=r)
        z = c.state(p)
        require(close(z['utility'],q['utility'],1.e-10),'angular scores')
        passes = z['side']<=LIMIT and max(c.probes(p,z)[:2])<=PROBE
    return float(delta),bool(strict),bool(passes)


def compare(i,t,q,v):
    p = packet(i)
    c = Channel(p)
    w,phase,r = v
    final = c.state(dict(p,w=w,phase=phase,angles=r))
    require(close(final['utility'],q['utility'],1.e-9),'selected utility')
    gain = final['utility']-c.base['utility']
    axis = r-p['angles']
    beam = np.linalg.norm(p['w']-w)/np.sqrt(power(p['cfg']))
    phase_change = 6.*np.linalg.norm(np.angle(phase*p['phase'].conj()))
    magnitude = np.linalg.norm(axis)
    step = np.linalg.norm([beam,phase_change,magnitude])
    require(abs(q['length']-step)<1.e-12,'scaled displacement')
    alone = angles(c,r)
    require(alone is not None and alone[1],'joint angles meet all margins')
    electronics = c.field(dict(p,w=w,phase=phase),p['angles'])
    require(legal(electronics) and electronics['overlap']>1.e-10 and c.precise_clear and
            np.allclose(electronics['rays'],c.base['rays'],atol=1.e-14,rtol=0.),
            'electronic substitution at original angles')
    e = electronics['utility']-c.base['utility']
    rows = []
    for a in np.flatnonzero(axis):
        pos = p['angles'].copy()
        pos[a] = r[a]
        one = angles(c,pos)
        if one is not None:
            rows.append((a+1,*one))
    candidates = [(0,0.,False,False),*rows]
    k,value,_,_ = max(candidates,key=lambda r:r[1])
    strict = max([0.]+[z for _,z,s,_ in rows if s])
    accepted = max([0.]+[z for _,z,_,ok in rows if ok])
    return dict(index=i,id=p['setting'],seed=p['seed'],source=int(t['source']),b=int(t['b']),
                moved=int(np.count_nonzero(axis)),above_1e_12=int((abs(axis)>1.e-12).sum()),
                angle_norm=magnitude,largest=np.max(abs(axis)),beam=beam,phase=phase_change,step=step,
                utility=gain,angles=alone[0],electronic=e,interaction=gain-alone[0]-e,
                allowed=len(rows),padded=sum(a[2] for a in rows),
                axis=int(k),single=value,strict=strict,accepted=accepted,angles_pass=int(alone[2]))


def summarize(data):
    if not data:
        return dict(n=0)
    def count(f):
        return sum(int(f(a)) for a in data)
    return dict(n=len(data),multiple=count(lambda t:t['above_1e_12']>=2),
                none_allowed=count(lambda t:t['allowed']==0),none_padded=count(lambda t:t['padded']==0),
                above={k:count(lambda t:t[k]>GAIN) for k in
                       ('utility','angles','electronic','single','strict','accepted')},
                angles_pass=count(lambda t:t['angles_pass']),
                combined_only=count(lambda t:t['single']<=GAIN<t['angles']),
                larger_than_single=count(lambda t:t['angles']>t['single']+1.e-10),
                better_single=count(lambda t:t['accepted']>t['utility']+1.e-10),
                better_angles=count(lambda t:t['angles_pass'] and t['angles']>t['utility']+1.e-10),
                with_joint_electronics=count(lambda t:t['utility']>t['angles']+1.e-10),
                smaller_with_electronics=count(lambda t:t['utility']<t['angles']-1.e-10),
                maxima={k:max(t[k] for t in data) for k in
                        ('step','beam','phase','angle_norm','largest','single','accepted','angles','electronic')},
                median_angle=float(np.median([t['angle_norm'] for t in data])))


def run(first=0,stop=N):
    initial,_,_,trials,values,controls = joint_data()
    rows,scores = sensitivity(initial,trials,values)
    controls.update(bank(HERE/'small'))
    data = []
    for i in range(first,stop):
        t = rows[i]
        pair = key(t)
        if pair in controls:
            data.append(compare(i,t,scores[pair],controls[pair]))
    main = [a for a in data if a['source']!=4]
    low = [a for a in data if a['source']==4]
    result = dict(first=first,stop=stop,main=summarize(main),extra=summarize(low))
    files = {'summary.json':encode(result)}
    for n in range(0,len(data),1300):
        files[f'parts-{n//1300:02d}.csv'] = table(data[n:n+1300])
    return result,files


if __name__=='__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--first',type=int,default=0)
    cli.add_argument('--stop',type=int,default=N)
    a = cli.parse_args()
    require(0<=a.first<a.stop<=N,'range')
    summary,files = run(a.first,a.stop)
    write_new(a.output,files)
    print(encode(summary).decode(),end='')
