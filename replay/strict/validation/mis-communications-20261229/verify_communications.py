"""Check the released start summaries and independent field calculations."""
import math
import numpy as np
from beams import HERE, read, require, patterns
from population import verify_all
from comparison import verify_selected, figure8


def compare(x, y, tol=1e-11):
    if isinstance(y, bool):
        require(type(x) is bool and x is y, 'boolean')
    elif isinstance(y, dict):
        require(isinstance(x, dict) and set(x) == set(y), 'keys')
        for name, value in y.items():
            compare(x[name], value, tol)
    elif isinstance(y, list):
        require(isinstance(x, list) and len(x) == len(y), 'array length')
        for a, b in zip(x, y):
            compare(a, b, tol)
    elif isinstance(y, float):
        require(math.isfinite(x) and abs(x-y) <= tol, 'numerical replay')
    else:
        require(x == y, 'value')


def same_state(selected, results):
    maxima = {k: 0. for k in ('curves', 'snr', 'projected', 'printed')}
    count = points = 0
    for f, group in selected.items():
        native = read(HERE / f'matlab-f{f}.json')
        require(len(native['items']) == 2*len(group), 'MATLAB items')
        for lang, states in group.items():
            for s, st in states.items():
                q = native['items'][f'f{f}_{lang}_{s}']
                cut = patterns(st, np.linspace(-90, 90, 361))
                source = np.asarray(q['curves'])
                require(source.size == cut.size and source.shape[0] == 361, 'MATLAB grid')
                delta = float(np.max(abs(source.reshape(cut.shape) - cut)))
                require(delta < 1e-11, 'beam response')
                maxima['curves'] = max(delta, maxima['curves'])
                row = results[f][lang][s]
                for key in ('binary_min', 'relaxed_min', 'projected', 'printed'):
                    val = abs(q[key] - row[key])
                    tol = 1e-9 if f == '11' and key in ('projected', 'printed') else 1e-11
                    require(val < tol, key)
                    k = 'snr' if key.endswith('_min') else key
                    maxima[k] = max(val, maxima[k])
                for k in ('zero_weights', 'printed_pass', 'projected_pass'):
                    require(q[k] == row[k], 'domain or status')
                count += 1
                points += cut.size
    require((count, points) == (10, 16606), 'same state coverage')
    return dict(states=count, curve_values=points, max_abs=maxima)


def sum_witness(selected, sources):
    """Lower bound for four MIS lines at fixed theta, valid for any ordering."""
    out = {}
    for name, ref in sources.items():
        raw = np.array(ref['linear'])[:, :4].sum(axis=1)
        out[name] = {}
        for lang in ('python', 'matlab'):
            state = selected['8'][lang]['MIS']
            theta = complex(*state['theta'][0])
            # Sum_u gamma_u = (2+2 Re(theta))*G + .08*(1-Re(theta)).
            # G uses the same unshifted four unit phases, so 0 <= G <= .16.
            # Include slack for the saved binary64 magnitudes.
            eps = 1e-11
            low = .08 * (1 - theta.real) - eps
            high = low + .16 * (2 + 2 * theta.real) + 2 * eps
            discrepancy = np.maximum(np.maximum(low - raw, raw - high), 0.)
            i = int(np.argmax(discrepancy))
            out[name][lang] = dict(index=i, angle_degrees=ref['degrees'][i], observed_sum=float(raw[i]),
                                   allowed_min=low, allowed_max=high, lower_bound=float(discrepancy[i] / 4))
    return out


def audit():
    selected = read(HERE / 'selected.json')
    historical = read(HERE / 'figure7-historical.json')
    for item in historical['actual_physical_checks']:
        st = selected['7']['python'][item['baseline']]
        require(st['start'] == item['actual_selected_start'] and
                abs(st['saved_binary'] - item['fresh_physical_score']) < 1e-12, 'Fig. 7 historical binding')
    refs = read(HERE / 'figure8-readings.json')
    saved = read(HERE / 'replay.json')
    checked = verify_selected(selected)
    compare(checked, saved['selected_checks'], 1e-9)
    compare(figure8(selected, refs), saved['comparisons'])
    groups = verify_all(HERE / 'population', selected)
    prior = read(HERE / 'record-checks.json')
    for name, row in groups.items():
        record = prior[name]
        if name.startswith('11-'):
            compare(row['passed'], record['recorded_passed'])
            compare(row['reasons'], record['final_reasons'])
            require(row['starts'] == record['size'], 'Fig. 11 count')
        else:
            require(row['passed'] == record['checked'] and row['starts'] == record['checked'] + record['miss'],
                    'population check')
        if 'stages' in row:
            require(row['stages'] == row['projected_passes'] == record['endpoints'] == 115200 and
                    row['rowmean_passes'] == record['printed_pass'], 'native stages')
    count = sum(q['starts'] for q in groups.values())
    paused = prior['paused']
    require(count == 75452 and sum(r['starts'] for k, r in groups.items() if k.startswith('11-'))
            == paused['recorded_count'] == 15452 and not paused['resumed'], 'Fig. 11 remains paused')
    return dict(rows=count, groups=groups, same_state=same_state(selected, checked),
                fig8_sum_bound=sum_witness(selected, refs))


if __name__ == '__main__':
    result = audit()
    compare(result, read(HERE / 'checks.json'), 1e-9)
    print(result['rows'], 'start rows,', result['same_state']['curve_values'], 'same-state field values')
