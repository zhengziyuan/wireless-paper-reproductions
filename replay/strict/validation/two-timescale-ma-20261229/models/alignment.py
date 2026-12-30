"""Review coordinates and compare two disclosed iteration conventions."""
import numpy as np

COLUMNS = ('MRT_iid', 'MRT_corr', 'MRT_moments', 'ZF_iid', 'ZF_corr')
SCHEMES = ('MRT', 'ZF')
LANES = ('python', 'matlab')


def stack(records, key, count):
    arrays = [np.asarray(item[key], dtype=float) for item in records]
    n = np.array([len(u) for u in arrays], dtype=int)
    assert max(n) <= 10001 and min(n) >= 2
    # All accepted trajectories must have met the stated test before this step.
    # The display assumes the terminal design is then held fixed.
    j = np.arange(count)
    series = np.stack([u[np.minimum(j, len(u)-1)] for u in arrays])
    assert np.isfinite(series).all()
    return series, (j < n[:, None]).sum(axis=0)


def errors(rate, reference, active):
    """The two comparisons share 599 positions but use different starting points."""
    y = np.asarray(rate, float)
    x = np.asarray(reference, float)
    pop = np.asarray(active)
    assert y.shape == pop.shape == (601,) and x.shape == (600,)
    assert np.isfinite(y).all() and np.isfinite(x).all()
    rows = []
    for offset in (0, 1):
        d = y[offset:offset+600] - x
        ix = int(np.argmax(abs(d)))
        rows.append(dict(first=float(d[0]), last=float(d[-1]),
                         maximum=float(abs(d[ix])), at=ix+1, signed=float(d[ix]),
                         mean_absolute=float(abs(d).mean()), rms=float(np.sqrt(np.mean(d*d))),
                         all_observed=int(np.count_nonzero(pop[offset:offset+600] == 100))))
    return rows


def check_motion(row, n):
    assert row['sweeps'] >= 1 and row['count'] == n * row['sweeps']
    assert row['first_stop'] and row['last_increase'] < 5e-5
    assert row['max_primal_ratio'] <= 1 and row['max_gap_ratio'] <= 1
    assert all(row[k] == 0 for k in ('saved_certificate_violations', 'gap_exceedances', 'primal_exceedances'))
    assert row['min_increment'] >= -1e-6 and row['min_lower_slack'] >= -1e-6
    assert row['max_objective_error'] < 1e-8 and row['sweep_identity_error'] < 1e-8
    assert row['power_error'] < 1e-8 and row['leak_error'] < 1e-9 and row['sample_error'] < 1e-8
    assert row['minimum_eigenvalue'] > 0 and row['numerical_pass']
