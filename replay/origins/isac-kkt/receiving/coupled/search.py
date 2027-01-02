"""Regenerate the coupled perturbations and the separate corrected control bank.

Run from this directory. Each invocation writes only to a new directory.
Global indices 0..4534 are exceptions. Indices 4535..4789 are controls.
"""
import argparse
from collections import Counter
from pathlib import Path

from records import packet, population, blocks, write_new, require, SIZE, N, LIMIT
from actual import PROBE, GAIN
from test_step import assess, LEVEL
from retouch import refine
from angle_review import table,encode


def trial(i):
    c,row,tests = assess(packet(i))
    winner,attempts = refine(c,tests)
    history = [dict(index=i,id=row['id'],seed=row['seed'],attempt=n+1,**step)
               for n,step in enumerate(attempts)]
    valid = c.precise_clear and row['side']<=LIMIT and max(row['micro'],row['tick'])<=PROBE
    row.update(before_clear=int(valid),attempts=len(history),accepted=int(winner is not None),
               adopted=int(winner is not None and valid and i<SIZE))
    # A diagnostic control is never promoted, regardless of its score.
    return row,history,winner


def summary(rows,history):
    return dict(n=len(rows),exceptions=sum(r['index']<SIZE for r in rows),
                centers=sum(r['aligned'] for r in rows),clear=sum(r['before_clear'] for r in rows),
                flags=sum(r['lo']>=LEVEL for r in rows),
                undecided=sum(r['lo']<LEVEL<=r['hi'] for r in rows),
                positive=sum(r['gain']>GAIN for r in rows),
                over_probe=sum(r['gain']>PROBE for r in rows),
                max_gain=max(r['gain'] for r in rows),
                attempts=len(history),accepted=sum(r['accepted'] for r in rows),
                adopted=sum(r['adopted'] for r in rows),
                stops=dict(Counter(s['reason'] for s in history)))


def run(indices):
    rows = []
    history = []
    winners = {}
    population()
    for i in indices:
        try:
            v,t,p = trial(i)
        except Exception:
            print('Failure at',i,population()[i],flush=True)
            raise
        rows.append(v)
        history.extend(t)
        if p is not None:
            pair = population()[i]
            require(pair not in winners,'unique promoted state')
            winners[pair] = p['w'],p['phase'],p['angles']
    return rows,history,winners


def export(rows,history,winners,scope):
    body = {}
    for key,items in [('tests',rows),('corrections',history)]:
        for j in range(0,len(items),850):
            f = f'{key}/{scope}-{j//850:02d}.csv'
            body[f] = table(items[j:j+850])
    for stem,data in blocks(winners):
        body[f'accepted/{scope}-{stem}'] = data
    return body


def calculate(first,stop):
    require(0<=first<stop<=N,'row interval')
    rows,history,winners = run(range(first,stop))
    bundle = export(rows,history,winners,f'{first:04d}')
    return summary(rows,history),bundle


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--first',type=int,default=0)
    cli.add_argument('--stop',type=int,default=N)
    options = cli.parse_args()
    report,files = calculate(options.first,options.stop)
    write_new(options.output,files)
    print(encode(report).decode(),end='')
