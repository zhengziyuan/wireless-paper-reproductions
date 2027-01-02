"""Reprice every offer and validate its physical lower and price upper values.

The short verifier reads only summaries and the stored menus. Use --all
for a new solve of each power problem and an additional independent dense
reconstruction of all six user SINRs and of the upper certificate.
"""
from pathlib import Path
import argparse
from collections import Counter
import csv
import io
import json
import numpy as np
import time
from transfer import (HERE,need,bank,groups,channels,input_rows,proposals,
                      load,Prices,reprice,maximum,pack)
from verify_exact import fields,Channel,finite,decode
from audit import covers

SAFETY=1.-1.e-7
TARGET=HERE/'prices'


def table(rows):
    t=io.StringIO()
    writer=csv.DictWriter(t,fieldnames=list(rows[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return t.getvalue()


def budget(cfg):
    return np.r_[cfg.limit,np.repeat(cfg.power,cfg.counts[0])]


def check_slack(p):
    """Return normalized nonnegative terms and the residual in D8."""
    ch=p.x.ch
    sol=p.sol
    c=np.r_[sol['gt'],sol['power']]/budget(ch.cfg)
    lam=p.lam
    rho=sol['rho']
    u=sol['upper']
    z=p.scale
    T=p.signal+p.denom-p.x.offset
    a=float(lam@(p.signal-p.g*p.denom)/z)
    b=float(u*(1.-rho@c)/z)
    d=float((u*(lam@T+rho@c)-(1.+u)*(lam@p.signal))/z)
    err=abs(a+b+d-(u-p.g))
    need(z>=1.-1.e-10 and min(a,b,d)>-1.e-8 and err<1.e-9,'D8 decomposition')
    return a,b,d,float(err),float(z)


def recheck(cfgs,tag,final,sources):
    """Two independent physical evaluations for all candidates at one setting."""
    cfg=cfgs[tag]
    raw,_=fields(cfg,'sphere')
    original=[Channel(cfg,d,raw)for d in (False,True)]
    corr,_=finite(cfg)
    ch,*_=channels(cfg)
    targets=[(h,i,budget(c)/budget(cfg))for h,i,_ in covers(cfgs)if h==tag for c in [cfgs[i]]]
    options=list(proposals(cfgs,tag,sources))
    prices=Prices()
    prices.case=tag
    with prices.installed():
        for name in groups(cfg):
            original_set=final[tag]['offers'][name]
            fixed=original_set['screen']
            first=sources['joint'][tag]['offers'][name]['screen']
            need(first==fixed[:len(first)]and len(first)<len(fixed),'prefix equality')
            data=[];shift=[]
            for j,((label,phase),item)in enumerate(zip(options,fixed,strict=True)):
                p,status=reprice(ch,name,phase)
                need(p.sol['certified']and label==tuple(item[:3]),'reconstructed input')
                a,b,c,e,z=check_slack(p)
                record=pack(name,p.sol,p.x.phase,None)
                s,u,v,g=decode(record,{name:record},name,cfg,original,corr)
                err=max(abs(min(s)-item[3]),abs(u-item[4]),maximum(s-record['sinr']),
                        maximum(v-record['power']),abs(g-record['gt']))
                need(min(s)>0 and err<=1.e-6 and max(v)<=cfg.power+1.e-7
                     and g<=cfg.limit+1.e-8 and -1.e-8<=(u-min(s))/max(1.,u)<=2.1e-7,
                     (tag,name,j,'physical price agreement',err))
                # Same amplitude reduction for every stream and satellite.
                # Signal and transmitted interference scale by SAFETY, the
                # external part of each denominator remains unchanged.
                den=SAFETY*(p.denom-p.x.offset)+p.x.offset
                guarded=SAFETY*p.signal/den
                room_t=cfg.power-SAFETY*max(v)
                room_g=cfg.limit-SAFETY*g
                need(room_t>0 and room_g>0 and min(guarded-SAFETY*p.signal/p.denom)>-1.e-10
                     and min(p.signal/p.denom-guarded)>-1.e-10,'strict supply margins')
                data.append((err,a,b,c,e,z,room_t,room_g,min(guarded),u,status==2))
                for _,other,ratio in targets:
                    hi=final[other]['offers'][name]['screen'][j]
                    need(hi[:3]==item[:3],'identical labels across budgets')
                    # Use all prices at the old (stricter) budget and the new
                    # measured value. The inequalities are per common phase.
                    scaled=u*float(p.sol['rho']@ratio)
                    shift.append((min(s)-hi[4],hi[3]-scaled,scaled-u*max(ratio)))
            values=np.asarray(data)
            slack=np.max(shift,axis=0)if shift else np.zeros(3)
            need(max(slack)<1.e-6,'budget bracket')
            yield dict(case=tag,method=name,offers=len(data),first=len(first),
                successors=len(targets),inequalities=len(shift),max_error=max(values[:,0]),
                min_user=min(values[:,1]),min_resource=min(values[:,2]),min_price=min(values[:,3]),
                max_sum_error=max(values[:,4]),minimum_Z=min(values[:,5]),
                power_margin_W=min(values[:,6]),protection_margin=min(values[:,7]),
                safe_lower=max(values[:,8]),upper=max(values[:,9]),resets=int(sum(values[:,10])),
                against_higher=slack[0],against_price=slack[1],against_scale=slack[2])


def run(first,stop,folder=HERE,limit=None):
    need(0<=first<stop<=216,'index endpoints')
    cfgs=bank()
    sources=input_rows('pool',folder)
    final=load(folder)
    tick=time.monotonic()
    for key in list(cfgs)[first:stop]:
        yield list(recheck(cfgs,key,final,sources))
        if limit and time.monotonic()-tick>=limit:break


def record(first,stop,folder=HERE,limit=None):
    pieces=list(run(first,stop,folder,limit))
    rows=[row for piece in pieces for row in piece]
    return dict(first=first,stop=first+len(pieces),records=table(rows),
                count=sum(r['offers']for r in rows),checks=sum(r['inequalities']for r in rows),
                error=max(r['max_error']for r in rows),minimum=min(r['protection_margin']for r in rows))


def audit(rows):
    cfgs=bank()
    strikes=Counter(h for h,i,_ in covers(cfgs))
    data=load(HERE)
    count=earlier=checks=restarts=0
    positions=[(k,n)for k,cfg in cfgs.items()for n in groups(cfg)]
    need(len(rows)==len(positions)==552,'phase roles')
    for v,(k,n)in zip(rows,positions,strict=True):
        obs=data[k]['offers'][n]
        screen=obs['screen']
        need((v['case'],v['method'])==(k,n),'budget case')
        m=len(screen)
        need(int(v['offers'])==m and int(v['first'])==sum(i[0]!='joint'for i in screen)
             and int(v['resets'])==sum(i[5]==2 for i in screen),'offers and resets')
        need(int(v['inequalities'])==m*strikes[k] and int(v['successors'])==strikes[k],
             'successor count')
        count+=m;earlier+=int(v['first']);checks+=int(v['inequalities']);restarts+=int(v['resets'])
        need(abs(float(v['upper'])-obs['max_upper'])<1.e-6,'price upper')
        lo=obs['best']['value']
        need(SAFETY*lo-1.e-7<=float(v['safe_lower'])<=lo+1.e-7,'guarded lower')
        need(float(v['minimum_Z'])>=1.-1.e-10 and float(v['power_margin_W'])>0 and
             float(v['protection_margin'])>0 and float(v['max_error'])<=1.e-6 and
             float(v['max_sum_error'])<=1.e-9 and min(float(v[z])for z in
             ('min_user','min_resource','min_price'))>=-1.e-8,'slack test')
        need(max(float(v[z])for z in ('against_higher','against_price','against_scale'))<=1.e-6,
             'price comparison')
    need(earlier==35616 and count==49260,'all offers')
    result=dict(commands=count,first=earlier,price_comparisons=checks,restarts=restarts)
    for k in ['max_error','max_sum_error','against_higher','against_price','against_scale']:
        result[k]=max(float(v[k])for v in rows)
    for k in ['minimum_Z','power_margin_W','protection_margin','min_user','min_resource','min_price']:
        result[k]=min(float(v[k])for v in rows)
    return result


def collect(base):
    data=[]
    for f in sorted(base.glob('settings-*.csv')):
        with f.open(encoding='utf8')as stream:
            data.extend(csv.DictReader(stream))
    return audit(data)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all',type=Path,help='recompute the entire menu in a new directory')
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--stop',type=int,default=216)
    parser.add_argument('--review',type=Path,help='verify complete summary rows')
    opts=parser.parse_args()
    if opts.all:
        opts.all.mkdir(exist_ok=True,parents=True)
        for k,rows in enumerate(run(opts.first,opts.stop),opts.first):
            with (opts.all/f'settings-{k:03d}.csv').open('xb')as f:f.write(table(rows).encode('utf8'))
            print(k,sum(v['offers']for v in rows))
    else:print(json.dumps(collect(opts.review or TARGET),indent=2))
