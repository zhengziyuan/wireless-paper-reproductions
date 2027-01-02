"""One final angular opportunity per matched, previously selected control.

The only data required to solve are the ten original matched family files.
This script does not load plotted values, comparison tables, the larger
candidate library, or any of its terminal solutions.
"""
import argparse
from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
MATCHED = HERE.parent
POOL = MATCHED.parent
sys.path[:0] = [str(POOL/'finish'), str(POOL)]
from close_angles import (AP, FAST, ALLOWANCE, BACKTRACKS, MAX_ANGLES, MAX_BLOCKS,
                          TARGET, Finish, Prices, bank, channels, check_metrics,
                          differential_test, need, np, recover, short, tight, write)
from matched import METHODS, STEPS, groups, layouts

POLICY = dict(first=60, local_steps=STEPS, local_trials=2*STEPS, second=84,
              final_slots=1, angular_cap=MAX_ANGLES, block_cap_ap=MAX_BLOCKS,
              halvings_tested=BACKTRACKS, target=TARGET)


def selected(folder=MATCHED):
    cfgs = bank()
    order = layouts(cfgs)
    families = groups(folder)
    roles = {}
    for index, group in enumerate(families):
        row = order[index]
        need(group['cases'] == row and group['id'] == index and group['attempts'] == STEPS
             and group['settings'] == [cfgs[k].fields() for k in row], 'physical family')
        labels = group['labels']
        expected = [(k, m) for k in row for m in METHODS]
        need(len(labels) == 84 and len(group['points']) == 24 and
             labels[60:] == [['local', k, m] for k, m in expected], 'matched grid')
        for pair, item in zip(expected, group['points'], strict=True):
            need(pair == (item['case'], item['method']) and pair not in roles, 'role')
            design = item['design']
            scores = design['first']+item['final']
            trace = design['steps']
            i = max(range(84), key=lambda j: scores[j][0])
            need(len(design['first']) == 60 and len(scores) == 84 and
                 labels[i] == item['chosen'] and item['endpoint']['value'] == scores[i][0]
                 and item['upper'] == max(r[1] for r in scores) and
                 trace['tried'] <= 2*STEPS and len(trace['path']) <= STEPS, 'selected command')
            roles[pair] = item
    need(len(roles) == 240 and len(families) == 10, 'physical roles')
    return cfgs, families, roles


def refine(cfgs, roles):
    updates = []
    previous = None
    for (key, method), entry in roles.items():
        cfg = cfgs[key]
        if previous != key:
            ch = channels(cfg)[0]
            previous = key
        rec = entry['endpoint']
        point = recover(ch, method, rec)
        need(tight(point), 'starting price for every role')
        # Exactly the same early-exit rule applies to both architectures.
        if point.balanced():
            continue
        pre = differential_test(point)
        prices = Prices()
        prices.case = key
        task = Finish(point)
        with prices.installed():
            reason = task.solve()
        now = task.p
        record = short(now.final())
        p = recover(ch, method, record)
        need(p.g >= rec['value']-ALLOWANCE*max(1., rec['value']) and tight(p)
             and p.balanced(), ('unresolved angle', key, method))
        post = differential_test(p)
        diff = check_metrics(cfg, {method: record})
        updates.append(dict(case=key, method=method, initial=point.snapshot(),
                            endpoint=record, exit=reason, path=task.path,
                            counts=dict(task.counts), angles=task.angles, blocks=task.blocks,
                            changed=task.changed, before=pre, after=post, replay=diff,
                            lp=prices.stats()))
    return dict(policy=POLICY, roles=len(roles), updates=updates)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--families', type=Path, default=MATCHED)
    parser.add_argument('--out', type=Path, required=True, help='New directory only')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    cfgs, _, roles = selected(args.families)
    result = refine(cfgs, roles)
    write(args.out/'updates.json', result)
    counts = Counter(v['method'] for v in result['updates'])
    print('240 incoming controls, additional optimization:', dict(counts))


if __name__ == '__main__':
    main()
