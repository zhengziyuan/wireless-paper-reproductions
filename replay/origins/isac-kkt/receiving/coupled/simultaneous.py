"""Apply one common joint-face trial rule to the entire flagged linear stratum.

Earlier successful joint-face trials count once. Each proposal starts from the
frozen receiver, even when a preceding split correction already succeeded.
"""
from argparse import ArgumentParser
from pathlib import Path

from records import HERE,packet,key,require,SIZE,blocks,write_new
from comparison import combined
from actual import Channel,GAIN
from linear_check import LEVEL
from retouch import report
from joint_faces import follow
from residuals import after
from angle_review import encode,table

TIE = 1.e-10


def challenged(rows):
    return [i for i,t in enumerate(rows[:SIZE]) if t['updated_lo']>=LEVEL]


def compare(source=HERE,extra=None):
    rows,_,second,prior,accepted = combined(source,extra)
    cached = {key(t):t for t in second if t['method']==2 and t['scale']==.997}
    out = []
    changed = {}
    for i in challenged(rows):
        u = rows[i]
        pair = key(u)
        base = prior[pair]['gain'] if pair in prior else 0.
        entry = dict(index=i,id=pair[0],seed=pair[1],reused=int(pair in cached),
                     previous=base)
        if pair in cached:
            q = cached[pair]
            require(q['clear'] and pair in prior and q['gain']==base,'same joint-face run')
        else:
            p = packet(i)
            c = Channel(p)
            require(c.precise_clear and not c.mask_changes and c.A>=1.e-10,
                    'joint stratum has stable derivatives and strong overlap')
            end,q = follow(c,.997)
        better = bool(q['clear'] and q['gain']>base+TIE)
        if better:
            require(pair not in cached and q['gain']>GAIN,'new improvement')
            state = tuple(end[k] for k in ('w','phase','angles'))
            checks = after(p,state,q)
            entry.update(low=checks['low'],high=checks['high'])
            changed[pair] = state
        out.append(dict(entry,chosen=int(better),**{k:v for k,v in q.items() if k not in entry}))
    return out,changed


def calculate(source=HERE,extra=None):
    rows,states = compare(source,extra)
    out = {f'trials-{j//770:02d}.csv':table(rows[j:j+770]) for j in range(0,len(rows),770)}
    for name,blob in blocks(states):
        out['accepted/'+name] = blob
    report = dict(flags=len(rows),cached=sum(t['reused'] for t in rows),
                  physical=sum(t['physical'] for t in rows),clear=sum(t['clear'] for t in rows),
                  better=len(states),new=sum(t['chosen'] and t['previous']==0. for t in rows),
                  max_difference=max((t['gain']-t['previous'] for t in rows if t['chosen']),default=0.))
    return report,out


if __name__=='__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--source',type=Path,default=HERE)
    cli.add_argument('--extra',type=Path)
    args = cli.parse_args()
    stats,files = calculate(args.source,args.extra)
    write_new(args.output,files)
    print(encode(stats).decode(),end='')
