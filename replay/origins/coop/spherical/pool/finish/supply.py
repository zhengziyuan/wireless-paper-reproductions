"""Strict feasible lower witnesses after the last angle search.

This is a physical replay. No angles or prices are optimized. Every stream's
power is multiplied by the same factor, also on the unchanged controls.
"""
import argparse
import json
from audit_finish import collect, overlay, csv_text
from close_angles import HERE, Path, Channel, decode, fields, finite, need, np, selected

ALPHA = 1.-1.e-7
TEST = 1.e-9


def budgets(path):
    cfgs, base, work = selected()
    merged, _, _ = overlay(cfgs, base, collect(path), work)
    due = {pair: i for i, pair in enumerate(work)}
    endpoints = 0
    smallest_w = smallest_gt = float('inf')
    loss = gap = 0.
    rows = []
    for key, cfg in cfgs.items():
        raw, _ = fields(cfg, 'sphere')
        direct = [Channel(cfg, b, raw) for b in (False, True)]
        corr, _ = finite(cfg)
        methods = merged[key]['methods']
        for name, rec in methods.items():
            # AP stores squared beam norms. MR stores the power coefficients
            # multiplying random or deterministic unnormalized beam products.
            scaled = dict(rec, coeff=ALPHA*np.asarray(rec['coeff']))
            a, u, watts, gt = decode(scaled, methods, name, cfg, direct, corr)
            room_w = float(cfg.power-max(watts))
            room_gt = float(cfg.limit-gt)
            fraction = a / np.asarray(rec['sinr'])
            lower = float(min(a))
            upper = float(u)
            width = (upper-lower)/max(1., upper)
            need(min(room_w, room_gt) > 0. and 0. < lower <= upper and width < 2.e-7,
                 'strict supply and lower witness')
            need(min(fraction) >= ALPHA-1.e-9 and max(fraction) <= 1.+1.e-9,
                 'per-user scaling')
            endpoints += 1
            smallest_w = min(smallest_w, room_w)
            smallest_gt = min(smallest_gt, room_gt)
            loss = max(loss, 1.-float(min(fraction)))
            gap = max(gap, width)
            if (key, name) not in due:
                continue
            # The prior upper takes a maximum over every screened command,
            # not just the command that achieved the best feasible value.
            data = base[key]['offers'][name]
            old = max(entry[4] for entry in data['screen'])
            need(old == data['max_upper'], 'prior menu price')
            rows.append(dict(index=due[key, name], case=key, method=name,
                             reserve_w=room_w, reserve_gt=room_gt,
                             feasible=lower, upper=upper, normalized_gap=width,
                             old_menu_upper=old, excess=lower-old,
                             clears=int(lower-old > TEST*max(1., old))))
    need(endpoints == 1152 and len(rows) == 73, 'strict supply coverage')
    rows.sort(key=lambda r: r['index'])
    return dict(power_factor=ALPHA, endpoints=endpoints, min_margin_w=smallest_w,
                min_margin_gt=smallest_gt, max_user_loss_fraction=loss,
                max_normalized_gap=gap, tested=len(rows),
                above_menu=sum(r['clears'] for r in rows)), rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--archive', type=Path, default=HERE/'states')
    ap.add_argument('--out', type=Path, help='Write a new CSV file')
    args = ap.parse_args()
    summary, rows = budgets(args.archive)
    if args.out:
        with args.out.open('xb') as f:
            f.write(csv_text(rows).encode())
    print(json.dumps(summary, allow_nan=False, sort_keys=True))


if __name__ == '__main__':
    main()
