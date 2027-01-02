"""Score sensitivity below the 1e-7 material-change threshold.

Regenerate the smaller joint proposals to retain their controls for the
post-test. This additional table does not alter any primary decision.
"""
from argparse import ArgumentParser
from pathlib import Path

from records import HERE,blocks,packet,write_new,key,require,LIMIT
from actual import Channel, GAIN, PROBE
from comparison import joint_data,close
from simultaneous import TIE
from joint_faces import follow
from residuals import after
from angle_review import encode,table


def calculate(root=HERE,extra=None,joint=None):
    records,_,_,trials,_,_ = joint_data(root,extra,joint)
    chosen = {}
    remainder = []
    for t in trials:
        if t['clear'] or not t['physical']:
            continue
        n = int(t['index'])
        if t['gain']<=TIE or t['side']>LIMIT or max(t['micro'],t['tick'])>PROBE or records[n]['chosen']:
            continue
        p = packet(n)
        v,row = follow(Channel(p),.997)
        require(not row['clear'] and row['physical'] and TIE<row['gain']<=GAIN and
                row['side']<=LIMIT and max(row['micro'],row['tick'])<=PROBE and
                all(close(row[s],t[s],1.e-10) for s in ('utility','rate','nmse','length')),
                'unchanged direct proposal')
        ij = key(t)
        state = v['w'],v['phase'],v['angles']
        chosen[ij] = state
        remainder.append(after(p,state,t,False))
    stats = dict(n=len(chosen),above_1e_8=sum(t['gain']>1.e-8 for t in remainder),
                 left=sum(t['high']>=1.e-8 for t in remainder),
                 largest=max(t['high'] for t in remainder))
    out = {'remaining.csv':table(remainder)}
    for name,blob in blocks(chosen):
        out['accepted/'+name] = blob
    return stats,out


if __name__=='__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--source',type=Path,default=HERE)
    cli.add_argument('--extra',type=Path)
    cli.add_argument('--joint',type=Path)
    args = cli.parse_args()
    stats,files = calculate(args.source,args.extra,args.joint)
    write_new(args.output,files)
    print(encode(stats).decode(),end='')
