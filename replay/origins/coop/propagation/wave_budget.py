"""One extra power solve at the preceding phase for each relaxed resource limit."""
import argparse
from pathlib import Path

from propagate import HERE, channels, need
from wave_report import case, emit, records
from clean_model import METHODS, designs
from clean_table import table
from continuation import phases
from moments import norm2
from power import Problem, solve
from wave_prices import certify
from replay import independent


def candidate(ch, method, phase):
    x = ch.moments(ch.default if phase is None else phase)
    ap = method.startswith('AP')
    problem = Problem(x, None if ap else x.mr('TTS' in method))
    sol = certify(problem, solve(problem))
    coeff = norm2(sol['v']) if ap else sol['v']
    y, b, power, gt, _ = independent(x, sol['t']/x.offset, sol['rho'], coeff, method)
    e = max(max(abs(y-sol['sinr'])), abs(b-sol['upper']), max(abs(power-sol['power'])), abs(gt-sol['gt']))
    need(e < 1.e-6 and max(power) <= ch.cfg.power+1.e-7 and gt <= ch.cfg.limit+1.e-8, 'feasible replay')
    return dict(trial=float(min(y)), fixed_upper=float(b), gap=sol['gap'], passed=int(sol['certified']),
                maximum_power=float(max(power)), gt=float(gt), dense_error=float(e),
                initial_gap=sol.get('price_correction', {}).get('initial_gap', '')), y


def study(root=HERE):
    saved, _ = records(root, 'sphere')
    findings = []
    for f in (2, 3, 4, 5):
        schedule = sorted((x, cfg) for fig, x, cfg in designs() if fig == f)
        prior = {}
        for x, cfg in schedule:
            row = saved[cfg]
            tag = case(cfg, row)
            ch, _ = channels(cfg, 'sphere')
            for m in METHODS:
                point = row['methods'][m]
                value = min(point['sinr'])
                keep = tag, phases(row, m), value
                z = point['sinr']
                previous = ''
                trial = dict(trial='', fixed_upper='', gap='', passed='', maximum_power='', gt='',
                             dense_error='', initial_gap='')
                if m in prior:
                    previous, phi, level = prior[m]
                    trial, y = candidate(ch[m.endswith('NoRIS')], m, phi)
                    if trial['trial'] > value+1.e-9*max(1., value):
                        keep = previous, phi, trial['trial']
                        z = y
                    need(keep[2] >= level-1.e-6*max(1., level), 'relaxed resource')
                prior[m] = keep
                findings.append(dict(figure=f, x=x, case=tag, method=m, fresh=value, prior_phase=previous,
                                     **trial, selected_phase=keep[0], retained=keep[2], gain=keep[2]-value,
                                     **{'sinr_'+str(i+1): float(v) for i, v in enumerate(z)}))
    trials = [r for r in findings if r['prior_phase']]
    need(len(findings) == 472 and len(trials) == 440, 'coverage')
    stats = dict(trials=len(trials), missed=sum(not r['passed'] for r in trials),
                 max_dense_error=max(r['dense_error'] for r in trials),
                 carried=sum(r['case'] != r['selected_phase'] for r in trials),
                 corrected_prices=sum(r['initial_gap'] != '' for r in trials),
                 largest=max(trials, key=lambda r: r['gain']))
    return {'adjacent.csv': table(findings), 'adjacent.json': stats}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root', type=Path, default=HERE)
    cli.add_argument('--out', type=Path, required=True)
    args = cli.parse_args()
    emit(args.out, study(args.root))
