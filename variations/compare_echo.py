"""Evaluate frozen sensing designs after adding new power-specific comparators."""
import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import run
from audit_run import require,digest
from robust_echo import fixed,knots
from sense import _band,_compare,BOUNDS,METHODS


def entries(d):
    b = d['robust']
    ref = b['reference_index']
    row = b['final']
    trial = b['trials'][row['start']]
    if row['stage']=='smooth':
        choice = trial
    else:
        choice = trial['correction' if row['stage']=='newton' else 'continuation']
    _compare(row['proof'],choice['proof'])
    return [(d['pool'][ref]['echo'],b['fixed_reference'][ref],'reference',ref),
            (choice['echo'],row['proof'],row['stage'],row['start'])]


def compare(left,right):
    a = run.check(left)['sense']
    b = run.check(right)['sense']
    require(not (set(a['values']) & set(b['values'])),'use disjoint training powers')
    old,new = [q['payload']['evidence'] for q in (a,b)]
    require(old['scene']==new['scene'],'different scenes')
    # The controls and all nine stops are taken BEFORE forming the larger pool.
    controls = [entries(old),entries(new)]
    pool = old['pool']+new['pool']
    points = knots(pool)
    choices = []
    for source,items in enumerate(controls):
        for echo,proof,stage,index in items:
            score = fixed(echo,points,proof['stops'])
            require(score['worst_db']>=proof['worst_db']-1.e-10,'weaker reference')
            require(score['stops']==proof['stops'],'changed deployment')
            choices.append(dict(group=source,stage=stage,index=index,
                                old_loss=proof['worst_db'],expanded=score))
    # A separate budget: choose any one original comparator AGAIN after
    # seeing the new pool. This is not used to modify a frozen design.
    all_fixed = [fixed(w['echo'],points) for w in pool]
    best = min(range(len(pool)),key=lambda k:all_fixed[k]['worst_db'])
    return dict(scene=old['scene'],power_interval=BOUNDS,laws=METHODS,
                source_files=[digest((d/'sense.json').read_bytes()) for d in (left,right)],
                powers=[a['values'],b['values']],n_controls=len(pool),frozen=choices,
                reselect_reference=dict(index=best,proof=all_fixed[best]),
                reference_band=_band(pool))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('first',type=Path)
    p.add_argument('second',type=Path)
    option=p.add_mutually_exclusive_group(required=True)
    option.add_argument('--out',type=Path,help='new JSON file')
    option.add_argument('--check',type=Path,help='recompute and compare with this JSON file')
    a=p.parse_args()
    if not __debug__:
        p.error('enable Python assertions')
    record=compare(a.first.resolve(),a.second.resolve())
    body=run.encode(record)
    if a.out:
        run.write(a.out,body)
    else:
        require(body==a.check.read_bytes(),'frozen-design comparison changed')
    print('Reference pool:',record['n_controls'],'designs')
    for v in record['frozen']:
        print(v['group']+1,v['stage'],'%.8f dB -> %.8f dB'%(v['old_loss'],v['expanded']['worst_db']))


if __name__=='__main__':
    main()
