"""Summarize the paired architectures and one-user substitutions from three CSVs."""
from pathlib import Path
import argparse
import csv
import json
import math
from collections import Counter, defaultdict

HERE = Path(__file__).resolve().parent
GAIN = 1.e-3  # percent


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(path, name):
    with (path/name).open(encoding='utf8', newline='') as stream:
        for record in csv.DictReader(stream):
            for key in record.keys()-{'case', 'single', 'multi', 'separation'}:
                if record[key] != '':
                    record[key] = float(record[key])
                    need(math.isfinite(record[key]), 'finite values')
            yield record


def summary(path):
    signs = {r['case']: r for r in rows(path, 'signs.csv')}
    third = {r['case']: r for r in rows(path, 'third.csv')}
    pairs = list(rows(path, 'refined.csv'))
    need((len(signs), len(third), len(pairs)) == (120, 96, 96), 'table sizes')
    need(set(third) == {r['single'] for r in pairs} == {k for k in signs if k[0] == 'S'},
         'single satellite coverage')
    need({r['multi'] for r in pairs} == {k for k in signs if k[0] == 'M'},
         'three satellite coverage')
    families = defaultdict(dict)
    best = Counter()
    modes = ('original_reserved', 'matched_reserved', 'single_only',
             'signs_only', 'matched_augmented', 'nominal_ratio')
    disagreements = Counter({k: 0 for k in modes})
    for pair in pairs:
        a, b = signs[pair['multi']], signs[pair['single']]
        lim = round(pair['limit']*100)
        need(abs(pair['limit']*100-lim) < 1.e-10 and 1 <= lim <= 12, 'threshold')
        key = (pair['leo_dB'],)
        for name, branch in ((pair['multi'], key), (pair['single'], key+(pair['latitude'], pair['rows']))):
            need(families[branch].setdefault(lim, name) == name, 'family pairing')
        tests = (a['original']/b['original'], a['matched']/b['matched'],
                 a['matched']/b['matched_best'], a['signed']/b['signed'],
                 a['matched_best']/b['matched_best'], a['lower']/b['lower'])
        lo, hi = a['lower']/b['upper'], a['upper']/b['lower']
        need(math.isclose(pair['ratio_low'], lo) and math.isclose(pair['ratio_high'], hi) and
             0. < lo <= tests[-1] <= hi, 'ratio bounds')
        first = lo > 1.
        need((first or hi < 1.) and pair['separation'] == ('first' if first else 'second'),
             'strict numerical separation')
        best['multi' if first else 'single'] += 1
        for field, value in zip(modes, tests):
            need(math.isclose(pair[field], value), 'paired ratio')
            disagreements[field] += int((value > 1.) != first)
    need(len(families) == 10 and all(len(r) == 12 for r in families.values()), 'ten families')
    falling = {k: [] for k in ('signed', 'matched_best', 'lower', 'upper')}
    for points in families.values():
        for i in range(1, 12):
            a, b = points[i], points[i+1]
            for k, values in falling.items():
                if signs[b][k]+1.e-9 < signs[a][k]:
                    values.append([a, b])

    def closest(field, tag):
        subset = [p for p in pairs if p['separation'] == tag]
        p = min(subset, key=lambda r: abs(r[field]-1.))
        return dict(multi=p['multi'], single=p['single'], value=p[field])

    improved = [r['case'] for r in signs.values() if r['matched_change_pct'] > GAIN]
    reversed_term = [k for k, r in third.items() if r['old_cross'] > 0. > r['new_cross']]
    single = [k for k in improved if k in third]
    need(single, 'nonempty material improvement group')
    smaller = []
    larger = []
    residuals = []
    for k in single:
        t, v = third[k], signs[k]
        need(math.isclose(t['original'], v['original']) and math.isclose(t['signed'], v['signed'])
             and t['signed'] > t['original'], 'replacement baseline')
        smaller.append(t['new_watts']*t['new_gt_per_W'] < t['old_watts']*t['old_gt_per_W'])
        larger.append(t['new_other_total'] > t['old_other_total'])
        residuals.append((t['signed']-t['third_only'])/(t['signed']-t['original']))
    return dict(pair_winners=dict(best), disagreements=dict(disagreements),
                closest_multi_lower=closest('ratio_low', 'first'),
                closest_single_upper=closest('ratio_high', 'second'),
                adjacent_tests=110, falling=falling,
                material_threshold_pct=GAIN, improved_cases=improved,
                reverse_cases=reversed_term, same_set=set(improved) == set(reversed_term),
                gain_min_pct=min(signs[k]['matched_change_pct'] for k in single),
                gain_max_pct=max(signs[k]['matched_change_pct'] for k in single),
                third_alone_pct_of_gain_min=100.*(1.-max(residuals)),
                third_alone_pct_of_gain_max=100.*(1.-min(residuals)),
                lower_stream_gt=sum(smaller), higher_other_spill=sum(larger),
                higher_sum_rate=sum(signs[k]['signed_rate'] > signs[k]['matched_rate'] for k in single))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tables', type=Path, default=HERE)
    data = summary(parser.parse_args().tables)
    print(json.dumps(data, allow_nan=False, indent=2))
