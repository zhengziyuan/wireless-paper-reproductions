"""Aperture and comparison checks that do not import a production optimizer."""
import numpy as np
from beams import HERE, read, require, patterns, replay


def ordered_curves(states, x):
    return np.column_stack([patterns(states[s], x) for s in ('MIS', 'SMS')])


def estimate(ref, obtained):
    delta = obtained - ref
    require(delta.shape == (360, 5) and np.isfinite(delta).all(), 'five finite lines')
    per_label = [dict(max_abs=float(np.max(np.abs(col))), rmse=float(np.sqrt(np.mean(col**2))),
                      within=int(np.count_nonzero(np.abs(col) <= 1e-5))) for col in delta.T]
    return dict(by_label=per_label, max_abs=max(r['max_abs'] for r in per_label),
                labels_passing=[t for t, r in enumerate(per_label, 1) if r['within'] == 360])


def figure8(selected, sources):
    q = {}
    for key in ('eps', 'fig'):
        ref = sources[key]
        x = np.asarray(ref['degrees'])
        y = np.array(ref['linear'])
        require(len(x) == len(y) == 360 and x[0] == -90 and x[-1] == 90 and np.all(np.diff(x) > 0),
                'source axis')
        require(np.isfinite(y).all() and np.min(y) >= 0, 'source values')
        q[key] = {}
        for language in ('python', 'matlab'):
            z = selected['8'][language]
            curves = ordered_curves(z, x)
            q[key][language] = estimate(y, curves)
            # For theta = -1 all four position powers sum to exactly .16.
            # Use the measured theta and the no-shift field to test the general identity.
            theta = z['MIS']['theta'][0][0]
            base = dict(z['MIS'], ms2=[0, 0], theta=[])
            rhs = (2 + 2 * theta) * patterns(base, x)[:, 0] + .08 * (1 - theta)
            err = float(np.max(abs(curves[:, :4].sum(axis=1) - rhs)))
            require(err < 1e-12, 'power identity')
            q[key][language]['identity_error'] = err
        sums = y[:, :4].sum(axis=1)
        q[key]['sum_min'] = float(sums.min())
        q[key]['sum_max'] = float(sums.max())
    q['indexwise_axis_max_degrees'] = float(np.max(np.abs(np.subtract(sources['eps']['degrees'], sources['fig']['degrees']))))
    q['indexwise_snr_max'] = float(np.max(np.abs(np.subtract(sources['eps']['linear'], sources['fig']['linear']))))
    return q


def verify_selected(selected):
    out = {}
    for f, langs in selected.items():
        require(f in ('7', '8', '11'), 'known panel')
        require(set(langs) == ({'python'} if f == '11' else {'python', 'matlab'}), 'impl')
        geometry = {'7': ([1, 2], [1, 1], 4), '8': ([2, 2], [1, 1], 4), '11': ([1, 64], [1, 36], 2)}[f]
        a, b, k = geometry
        q = out[f] = {}
        for lang, cases in langs.items():
            q[lang] = {}
            for s in ('MIS', 'SMS'):
                st = cases[s]
                require(st['figure'] == int(f) and st['users'] == k and st['ms1'] == a and
                        st['ms2'] == (b if s == 'MIS' else [0, 0]), 'geometry')
                q[lang][s] = replay(st)
        if f != '11':
            x = np.linspace(-90, 90, 361)
            delta = ordered_curves(langs['matlab'], x) - ordered_curves(langs['python'], x)
            q['pointwise_curve_max_abs'] = np.max(np.abs(delta), axis=0).tolist()
        else:
            require(q['python']['MIS']['positions'] == 29, 'include the 29th legal displacement')
            q['dynamic_ris'] = .01 * a[0]**2 * a[1]**2
    return out
