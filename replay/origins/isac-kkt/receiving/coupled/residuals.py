"""Audit a second local model at each improved endpoint.

Its radius starts at the new point. No such second step is added to a design.
"""
from pathlib import Path
from argparse import ArgumentParser

from records import HERE,packet,key,require,write_new
from actual import Channel
from retouch import report
from test_step import direction
from second_pass import refine_model
from linear_check import LEVEL
from comparison import combined
from angle_review import encode,table


def again(p,controls,ref,strict=True):
    c = Channel(p)
    w,phase,r = controls
    q = dict(p,w=w,phase=phase,angles=r)
    t = c.state(q)
    data = report(c,q,t)
    require(data['physical'] and data['side']<=1.e-5 and max(data['micro'],data['tick'])<=1.e-6
            and data['gain']> (1.e-7 if strict else 1.e-10),'new control passes physical diagnostics')
    for name in ('rate','utility','nmse','side','ordinary','beam','phase','branch','slack',
                 'micro','tick','length','margin','overlap','square'):
        tol = 1.e-12 if name in ('margin','length') else 1.e-8
        require(abs(data[name]-ref[name])<=tol*max(1.,abs(data[name])),name+' replay')
    q['ref'] = dict(ref,w_residual=ref['beam'],phase_residual=ref['phase'],
                    rotation_residual=ref['ordinary'])
    end = Channel(q)
    require(end.precise_clear and (end.sigma==c.sigma).all() and end.margin(end.base)>.5e-12,'unchanged physical hemisphere')
    return end,data


def after(p,controls,ref,strict=True):
    ch,row = again(p,controls,ref,strict)
    cert,step = direction(ch)
    low,high = cert['lo'],cert['hi']
    if low<LEVEL<=high:
        lower,upper,_ = refine_model(ch)
        low,high = max(lower,low),min(upper,high)
    return dict(index=p['index'],id=p['setting'],seed=p['seed'],low=low,high=high,
                gain=row['gain'],ordinary=row['ordinary'],side=row['side'],
                margin=row['margin'],length=row['length'],micro=row['micro'],tick=row['tick'])


def compute(source=HERE,extra=None):
    rows,_,_,scores,accepted = combined(source,extra)
    out = []
    for i,t in enumerate(rows):
        if not t['chosen']:
            continue
        u = key(t)
        out.append(after(packet(i),accepted[u],scores[u]))
    stats = dict(total=len(out),below=sum(t['high']<LEVEL for t in out),
                 predicted=sum(t['low']>=LEVEL for t in out),
                 undecided=sum(t['low']<LEVEL<=t['high'] for t in out),
                 more=sum(t['low']>=1.e-7 for t in out),
                 worst=max(t['high'] for t in out),
                 width=max(t['high']-t['low'] for t in out))
    return stats,{'remaining.csv':table(out)}


if __name__=='__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--source',type=Path,default=HERE)
    cli.add_argument('--extra',type=Path)
    a = cli.parse_args()
    stats,tables = compute(a.source,a.extra)
    write_new(a.output,tables)
    print(encode(stats).decode(),end='')
