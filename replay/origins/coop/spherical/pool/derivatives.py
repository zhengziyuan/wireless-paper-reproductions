"""Directional checks of the frozen-price differential and reoptimized rates.

Only the initial phases in this check come from a stored solution. Scores,
beams, prices and relative derivatives are all recomputed in this process.
"""
import argparse
import csv
from io import StringIO
import json
import statistics
from pathlib import Path
from transfer import (HERE,ROOT,AP,Prices,bank,groups,load,channels,need,reprice,
                      np)


def probes(point):
    sizes=point.x.phase.shape
    k=np.arange(np.prod(sizes)).reshape(sizes)+1
    axis=np.zeros(sizes)
    index=np.unravel_index(np.argmax(abs(point.grad)),sizes)
    axis[index]=1.
    yield 'coordinate',axis
    yield 'joint',np.cos(.241*k+.019*k**2)
    yield 'block',np.sin(.37*k)*(k<=sizes[1])
    yield 'common',np.ones(sizes)


def report(cfgs,inputs):
    counter=Prices()
    for case,cfg in cfgs.items():
        counter.case=case
        ch,*_=channels(cfg)
        with counter.installed():
            for name in groups(cfg):
                a=np.asarray(inputs[case]['methods'][name]['angles'])
                # Displace from the stationary point. A zero-gradient test
                # alone could mask a sign or normalization error.
                idx=np.arange(a.size).reshape(a.shape)+1
                phase=np.exp(1j*(a+.21*np.cos(idx*1.618)))
                p,_=reprice(ch,name,phase)
                need(p.sol['certified'],'starting prices')
                for kind,d in probes(p):
                    exact=float(np.sum(p.grad*d))
                    h=2.e-4
                    def fixed(step):
                        return p.lagrangian(ch.moments(phase*np.exp(1j*step*d)))
                    wide=(fixed(h)-fixed(-h))/(2*h)
                    near=(fixed(h/2)-fixed(-h/2))/h
                    extrapolated=(4.*near-wide)/3.
                    error=abs(exact-extrapolated)
                    need(error<1.e-7*max(1.,abs(exact)),(case,name,kind,exact,extrapolated))
                    row=dict(case=case,method=name,direction=kind,differential=exact,
                             difference=extrapolated,error=error,step=h)
                    if kind=='joint':
                        points=[reprice(ch,name,phase*np.exp(1j*s*h*d),p.sol)[0]for s in (-1,1)]
                        low,high=points
                        mask=p.mask==low.mask==high.mask
                        need(all(x.sol['certified']for x in points),'side prices')
                        lower=(high.g-low.sol['upper'])/(2*h)
                        upper=(high.sol['upper']-low.g)/(2*h)
                        row.update(same_mask=int(mask),secant=(high.g-low.g)/(2*h),
                            low=lower,high=upper,
                            distance=max(0.,lower-exact,exact-upper))
                    yield row


def products():
    rows=list(report(bank(),load(ROOT)))
    need(len(rows)==4*552 and sum(r['method']==AP for r in rows)==4*216,'cohort')
    joint=[r for r in rows if r['direction']=='joint']
    summary=dict(probes=len(rows),max_fixed=max(v['error']for v in rows),
                 largest_derivative=max(abs(v['differential'])for v in rows),
                 mask_unchanged=sum(v['same_mask']for v in joint),secants=len(joint))
    for i,title in enumerate(('changed','unchanged')):
        part=[r for r in joint if r['same_mask']==i]
        if part:
            worst=max(part,key=lambda r:r['distance'])
            summary[title]=dict(median=statistics.median(r['distance']for r in part),
                largest=worst['distance'],where=[worst['case'],worst['method']],
                above_1e_minus_5=sum(r['distance']>1.e-5 for r in part))
    s=StringIO()
    writer=csv.DictWriter(s,fieldnames=list(joint[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return {'directions.csv':s.getvalue(),'directions.json':json.dumps(summary,indent=2)+'\n'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--new',type=Path)
    args=parser.parse_args()
    for key,content in products().items():
        if args.new:
            args.new.mkdir(parents=True,exist_ok=True)
            with (args.new/key).open('xb')as f:f.write(content.encode())
        else:need((HERE/key).read_text('utf8')==content,key)
    print('Compared fixed-price differences and reoptimized secants.')
