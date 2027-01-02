"""Supplementary plots for the sensing study.

Use collection() to verify both experimental protocols with the one-way maps.
Figures 2–4 are one-way power maps of the reported physical designs.
Figures 5–6 show the EARLIER linear-epigraph, relaxed-schedule experiment.
The independent replay path applies the same linear plotting
units to the revised log-SINR solver, always before averaging over trials.

The default check only reads the distributed designs and evidence.
Use --output DIRECTORY for a fresh export. For a new linear trace, use
--block ID --output DIRECTORY once per original block 0..187, then
--updated DIRECTORY --output NEW_DIRECTORY to pool both sets of trials.
"""
import argparse
import csv
import json
from pathlib import Path
from statistics import fmean

import numpy as np

from aperture import HERE, SENSE, need, rays, read, unpack
from chartformat import (Canvas, axis, curve, key, ticks, rectangle, ramp,
                         INK, MUTED, HOT, GREEN, ORANGE)
from comm_report import table
from contrast import SCENE, Lattice, EPS
from ensemble import LAWS, STEPS, BATCH
from sensing import Echo, targets, chirp, analytic_schedule, PITCH


# All directions are grid samples. In particular, the maximum below is
# not a certified continuous peak. No interference enters a gain map.
AZ = np.arange(-180, 181)
POL = np.arange(91)
ANGLES = targets(SCENE).astype(int)
T = np.arange(9)
THRESHOLDS = np.array([-24., -20., -16., -12., -8., -4., -2.])
PALETTE = [ramp(HOT, i / len(THRESHOLDS)) for i in range(len(THRESHOLDS) + 1)]


def gain_grid(fields):
    """Independent separable 2-D Fourier evaluation, in row/column order."""
    need(fields.shape == (9, 400) and np.max(np.abs(abs(fields)-1.)) < 2.e-10,
         'nine passive 20 by 20 apertures')
    d = rays(np.tile(AZ, len(POL)), np.repeat(POL, len(AZ)))
    scale = 2j * np.pi * PITCH * np.arange(20)
    phases = fields.reshape(9, 20, 20)
    maps = []
    for directions in np.array_split(d, 33):
        a = np.exp(directions[:, :1] * scale)
        b = np.exp(directions[:, 1:] * scale)
        f = np.einsum('pr,jrc,pc->jp', a, phases, b, optimize=True)
        maps.append(abs(f)**2)
    power = np.concatenate(maps, axis=1).reshape(9, len(POL), len(AZ))
    need(np.isfinite(power).all() and power.max() <= 400.**2 + 1.e-7,
         'one-way coherent ceiling')
    need(np.max(abs(power[:, :, 0] - power[:, :, -1])) < 1.e-7 and
         np.max(np.ptp(power[:, 0, :], axis=1)) < 1.e-7, 'seam and polar axis')
    peak = power.max(axis=(1, 2))
    need(np.all(peak > 0.), 'nonzero patterns')
    fraction = power / peak[:, None, None]
    # On the seam resolve equal maxima by the first grid sample.
    index = np.argmax(np.round(fraction.reshape(9, -1), 12), axis=1)
    py, px = np.unravel_index(index, power.shape[1:])
    need(np.min(fraction[T, py, px]) >= 1. - 1.e-12, 'peak ties')
    return power, fraction, peak, AZ[px], POL[py]


def raster(level):
    """Omit runs of the most common colour and paint that background once."""
    h, w = level.shape
    base = int(np.bincount(level.ravel()).argmax())
    out = [f'<path d="M0 -.5h{w}v{h}H0Z" fill="{PALETTE[base]}"/>']
    lines = [[] for _ in PALETTE]
    for y, v in enumerate(level[::-1]):
        cuts = np.r_[0, np.flatnonzero(np.diff(v)) + 1, w]
        for i, j in zip(cuts[:-1], cuts[1:], strict=True):
            if v[i] != base:
                lines[v[i]].append(f'M{i} {y}h{j-i}')
    for colour, runs in zip(PALETTE, lines, strict=True):
        if runs:
            path = ''.join(runs)
            out.append(f'<path d="{path}" stroke="{colour}" stroke-width="1.04" fill="none"/>')
    return ''.join(out)


def beam_chart(figure, title, details, fraction, values):
    side = figure == 4
    metric = 'PSLR' if side else 'SINR'
    c = Canvas(1232, 876, f'{figure:02d}    |    Normalized one-way power    /    {title}',
               details)
    c.label(36, 115, 'Gain relative to each sampled peak (dB)', 15, INK, bold=True)
    for j, colour in enumerate(PALETTE):
        x = 401 + j * 59
        rectangle(c, x, 99, 59, 16, colour)
        if j:
            c.label(x, 134, f'{int(THRESHOLDS[j-1])}', 13, MUTED, 'middle')
    c.label(401, 134, '<', 13, MUTED)
    c.label(401+59*len(PALETTE), 134, '0', 13, MUTED, 'middle')
    c.label(1183, 115, 'Open ring = target', 15, INK, 'end')
    for j, (az, polar) in enumerate(ANGLES):
        x = 52 + (j % 3) * 401
        y = 184 + (j // 3) * 213
        w, h = 354, 137
        c.label(x, y-15, f'{az}° / {polar}°', 16, INK, bold=True)
        c.label(x+w, y-15, f'{metric}  {values[j]:.2f} dB', 15, INK, 'end')
        sx, sy = w / len(AZ), h / len(POL)
        level = np.searchsorted(10.**(THRESHOLDS/10.), np.round(fraction[j], 12),
                                side='right')
        c.out.append(f'<g transform="translate({x} {y+sy/2:.5f}) scale({sx:.8f} {sy:.8f})">')
        c.out.append(raster(level))
        c.out.append('</g>')

        def X(t):
            return x + (t + 180.5) * sx

        def Y(t):
            return y + (90.5 - t) * sy

        for v in (-180, -90, 0, 90, 180):
            c.label(X(v), y+h+20, v, 12, MUTED, 'middle')
        for v in (0, 45, 90):
            c.label(x-11, Y(v)+4, v, 12, MUTED, 'end')
        if side:
            c.out.append(f'<rect x="{X(0):.3f}" y="{Y(70):.3f}" width="{90*sx:.3f}" '
                         f'height="{40*sy:.3f}" stroke="white" stroke-width="1" '
                         'stroke-dasharray="3 3" fill="none"/>')
        c.out.append(f'<circle cx="{X(az):.3f}" cy="{Y(polar):.3f}" stroke="white" '
                     'stroke-width="2.1" fill="none" r="6"/>')
    c.label(35, 817, 'Azimuth (horizontal) and polar angle (vertical), in degrees. '
            'Each panel divides |F|² by its own peak on the 1° grid.', 15, INK, bold=True)
    c.label(35, 849, 'PSLR uses the 60 × 60 sector scan (dashed box), target guards and eight rival targets. It uses two-way echo power.'
            if side else 'The numbers above the maps use two-way power, the eight other targets at the same offset and receiver noise.',
            14, MUTED)
    return c.finish()


def source_design(figure, law, work):
    model = Echo(SCENE, LAWS[law])
    trial = None
    record = None
    if figure == 2:
        x = chirp(SCENE)
        slots = analytic_schedule(SCENE)
        title = 'Quadratic phases'
    elif figure == 3:
        rec = read(work/'allstarts'/'champions.json')[law]
        x = np.asarray(rec['x'])
        slots = np.asarray(rec['slots'], int)
        trial = rec['trial']
        title = f'Refined trial {trial}'
    else:
        from main_echo_figures import guarded
        record = guarded(work/'peaks')
        x = np.angle(np.r_[unpack(record['phi']), unpack(record['theta'])])
        slots = np.asarray(record['point']['slots'], int)
        title = 'Target powers protected'
    need(x.shape == (656,) and slots.shape == (9,) and
         np.all((slots >= 0) & (slots < 25)), 'phase and displacement dimensions')
    phases = model.full(*model.angles(x))[slots]
    p = abs(model.A @ phases.T)**2
    echo = model.eta * p**2
    wanted = np.diag(echo)
    rival = np.sum(echo * (1.-np.eye(9)), axis=0)
    sinr = 10.*np.log10(wanted / (1.+rival))
    need(max(abs(sinr-model.metrics(x, slots)['per_target'])) < 1.e-7, 'target SINR')
    values = sinr
    if figure == 3:
        need(abs(min(sinr)-rec['score']*10./np.log(10.)) < 1.e-7 and
             max(abs(sinr-model.metrics(x)['per_target'])) < 1.e-7, 'reported winner')
    if record is not None:
        z = Lattice().view(x, slots)
        other = np.asarray(z['off_axis'])
        need(max(abs(wanted-z['desired'])) < 1.e-7 and
             max(abs(other-record['point']['off_axis'])) < 1.e-7 and min(other) > 0.,
             'same sector comparison')
        values = 10.*np.log10(wanted/other)
        regularized = 10.*np.log10(wanted/(other+EPS))
        need(max(abs(regularized-10.*np.log10(record['point']['ratio']))) < 1.e-7,
             'recorded grid objective')
    return phases, title, trial, slots, sinr, values, np.diag(p), record


def gains(figure, work=HERE):
    need(figure in (2, 3, 4), 'gain figure')
    out, rows = {}, []
    for law in (['single'] if figure == 4 else LAWS):
        tag = 'single_PRI' if law == 'single' else 'archive'
        inputs = source_design(figure, law, work)
        phases, title, trial, slots, sinr, values, expected, record = inputs
        power, fraction, peak, az, polar = gain_grid(phases)
        at = power[T, ANGLES[:, 1], ANGLES[:, 0]+180]
        need(np.max(abs(at-expected)) < 1.e-7 and min(at) > 0., 'target gain')
        label = 'Single PRI' if law == 'single' else 'Recovered coefficient'
        if figure == 4:
            label = 'Discrete sector PSLR, with no denominator offset'
        details = f'{label}    /    20 × 20 and 16 × 16 layers    /    30 dBm    /    Nine target directions'
        suffix = '' if law == 'single' else '-recovered'
        out[f'echo-{figure:02d}-gain{suffix}.svg'] = beam_chart(figure, title, details, fraction, values)
        for j, (a, e) in enumerate(ANGLES):
            row = dict(figure=figure, scale=tag, trial=trial, target=j, azimuth=a, polar=e,
                       slot=slots[j], grid_samples=len(AZ)*len(POL), peak_power=peak[j],
                       peak_azimuth=az[j], peak_polar=polar[j], target_power=at[j],
                       relative_gain_dB=10.*np.log10(at[j]/peak[j]), sinr_dB=sinr[j])
            if record is not None:
                r = record['replay'][j]
                row.update(design=record['design'], grid60_no_epsilon_dB=values[j],
                           grid60_regularized_dB=r['grid_db'], continuous_lower_dB=r['lower_db'],
                           continuous_upper_dB=r['upper_db'])
            rows.append(row)
    out[f'echo-{figure:02d}-gain.csv'] = table(rows)
    return out


# Earlier reconstruction: explicit relaxed probability vectors and a
# linear epigraph. Preserve the original final-selection rule, even when
# the selected start failed an inner solver check.
def legacy(root=SENSE):
    folder = root.parent/'mis-sensing-fig3-20261229'
    means = read(folder/'averages.json')['data']
    chosen = read(folder/'selections.json')
    summary = read(folder/'summary.json')
    spec = chosen['settings']
    need(spec['number_of_starts'] == 6000 and spec['outer_iterations'] == 30 and
         spec['power_dbm'] == 30 and spec['reference_echo_db'] == -73.88 and
         spec['effective_reference_gain_factor'] == 1, 'earlier control')
    result = {}
    for name, lang in [('Python', 'python'), ('MATLAB', 'matlab')]:
        rows = []
        for path in sorted(folder.glob(lang+'-*.csv')):
            with path.open(encoding='utf8', newline='') as stream:
                rows.extend(csv.DictReader(stream))
        need([int(r['start']) for r in rows] == list(range(1, 6001)), 'earlier start IDs')
        eligible = [r for r in rows if float(r['primal']) <= float(r['feasibility_tol'])]
        winner = max(eligible, key=lambda r: float(r['eta']))
        trial = int(winner['start'])
        rec = chosen['states'][str(trial)]
        passed = bool(int(winner['combined']))
        h = rec['history']
        need(rec['language'] == lang and rec['original_start'] == trial and
             passed == rec['combined'] and trial == summary[lang]['reconstructed_selection']['start'],
             'same selected trial')
        m = means[lang]
        need(m['n'] == [6000]*30 and [r['step'] for r in h] == list(range(1, 31)) and
             all(len(r['q']) == 9 for r in h), 'complete linear traces')
        population = np.column_stack((m['eta'], m['q']))
        selected = np.asarray([[v['eta'], max(0., *v['q'])] for v in h])
        end = [fmean(float(r[k]) for r in rows) for k in ('eta', 'primal')]
        endpoint = [float(winner[k]) for k in ('eta', 'primal')]
        need(np.max(abs(population[-1]-end)) < 1.e-10 and
             np.max(abs(selected[-1]-endpoint)) < 1.e-10, 'step 30 from individual final rows')
        result[name] = (trial, passed, population, selected)
    return result


# Revised solver: recover a linear epigraph for EVERY initialization
# before summing. Clipped natural-log residuals cannot just be multiplied
# by a decibel conversion constant and read as linear residuals.
def linearize(history):
    h = np.asarray(history)
    u, z = h[..., 0], h[..., 1]
    q = np.maximum(0., z-u)
    need(np.max(abs(q-h[..., 2])) < 1.e-9, 'stored log gap')
    eta = np.exp(z)
    gap = eta * (-np.expm1(-q))
    need(np.allclose(gap, np.maximum(0., eta-np.exp(u)), rtol=2.e-12, atol=2.e-10),
         'positive part in linear units')
    return np.stack((eta, gap), axis=-1)


def replay_block(number, root=SENSE, work=HERE):
    """Re-solve one original 32-start pair (16 starts in the last block).

    This optional function is never used by the ordinary redraw. It requires
    the solver backend to reproduce the saved states and all mean log traces.
    """
    from ensemble import optimize
    from trace_twin import stage
    need(0 <= number < 188 and BATCH == 32 and STEPS == 30, 'block number')
    scene = read(root/'settings.json')['points'][0]
    need(scene == SCENE, 'primary geometry')
    out = []
    for law, groups in stage(work).items():
        g = groups[number]
        a, b = number*BATCH, min((number+1)*BATCH, 6000)
        need((g['first'], g['stop'], g['inner'], g['outer']) == (a, b, 8, 30),
             'same initializations and budget')
        r = optimize(Echo(scene, LAWS[law]), a, b, inner=8, outer=30)
        h = r['history']
        t = g['winner'] - a
        final = np.asarray(g['raw'])
        err = max(np.max(abs(h.mean(axis=0)-g['average'])),
                  np.max(abs(r['phases'][t]-g['phases'])),
                  np.max(abs(r['final'][t]-g['last'])),
                  np.max(abs(np.c_[r['seed'], r['last'], r['score']]-final[:, 1:4])),
                  np.max(abs(h[:, -1, 2]-final[:, 13])))
        need(err < 1.e-8 and t == int(r['score'].argmax()) and
             np.array_equal(r['stamps'], final[:, 4]), 'fixed numerical replay')
        values = linearize(h)
        out.append(dict(law=law, first=a, stop=b, max_error=float(err),
                        sums=values.sum(axis=0).tolist()))
    return out


def revised(folder, root=SENSE, work=HERE):
    """Consume only a complete set of 188 disjoint paired blocks."""
    from trace_twin import verify, stage
    states = verify(read(work/'paired-paths.json'), root, work)
    raw = stage(work)
    sums = {law:np.zeros((30, 2)) for law in LAWS}
    for j in range(188):
        packet = read(folder/f'linear-block-{j:03d}.json')
        need([q['law'] for q in packet] == list(LAWS), 'paired laws')
        for q in packet:
            law = q['law']
            g = raw[law][j]
            a, b = g['first'], g['stop']
            need(a == j*32 and b == min(6000, a+32) and 0. <= q['max_error'] < 1.e-8 and
                 (q['first'], q['stop']) == (a, b), 'complete paired replay')
            v = np.asarray(q['sums']) / (b-a)
            need(v.shape == (30, 2) and np.isfinite(v).all() and np.all(v >= 0.), 'linear sums')
            # Because the multipliers sum to one after projection,
            # eta_log >= min(log SINR), up to numerical error. Thus
            # current log return + positive log gap reconstructs the final
            # log epigraph. Individual earlier values are NOT available.
            last = np.asarray(g['raw'])
            u, qlog = last[:, 2], last[:, 13]
            endpoint = linearize(np.column_stack((u, u+qlog, qlog))).mean(axis=0)
            need(np.allclose(endpoint, v[-1], atol=2.e-7, rtol=2.e-8), 'revised endpoint')
            expected = np.exp(np.asarray(g['average'])[:, :2])
            check = np.column_stack((v[:, 0]-v[:, 1], v[:, 0]))
            need(np.all(check >= expected*(1.-2.e-8)-1.e-10), 'arithmetic vs geometric means')
            sums[law] += v * (b-a)
    out = {}
    for law, name in [('single', 'Single PRI'), ('archive', 'Recovered')]:
        z = states[law]
        out[name] = (z['trial'], None, sums[law]/6000., linearize(z['history']))
    return out


def linear_charts(data, updated=False):
    """Two scales or implementations, each with an independent ordinate range."""
    files = {}
    xs = range(1, 31)
    for n, measure in ((5, 'linear_eta'), (6, 'positive_linear_violation')):
        gap = n == 6
        unit = 'log10 of the linear residual' if gap else 'linear SINR'
        title = 'Maximum positive fairness violation' if gap else 'Linear epigraph'
        method = 'Replayed binary schedules' if updated else 'Earlier relaxed schedules'
        c = Canvas(1160, 877, f'{n:02d}    |    {title}    /    {method}',
                   'One trajectory with a fixed trial ID and the arithmetic mean over 6,000 starts    /    Nine directions    /    30 dBm')
        key(c, 37, 111, 'All starts', GREEN)
        key(c, 259, 111, 'Selected trial', ORANGE)
        c.label(1119, 115, 'Vertical scale    /    '+unit, 15, MUTED, 'end')
        rows = []
        for i, (name, (trial, passed, population, chosen)) in enumerate(data.items()):
            for j, tracks in enumerate((population, chosen)):
                need(tracks.shape == (30, 2) and np.isfinite(tracks).all() and
                     min(tracks[:, 1]) >= 0., 'linear statistics')
                y = tracks[:, n-5]
                v = np.log10(np.maximum(y, 1.e-12)) if gap else y
                span = list(v)
                if np.ptp(v) < 1.e-7:
                    span += [v[0]-.5, v[0]+.5]
                scale = ticks(span, start=min(span))
                text = 'All 6,000 starts' if not j else f'Trial {trial}'
                if j and passed is not None:
                    text += '    /    passed' if passed else '    /    inner cap reached'
                xy = axis(c, 91+570*j, 190+314*i, 453, 182, f'{name}    /    {text}',
                          [1, 5, 10, 15, 20, 25, 30], scale, 'Outer iteration')
                curve(c, xy, zip(xs, v, strict=True), ORANGE if j else GREEN, rad=2.8)
                for step, raw_value, display in zip(xs, y, v, strict=True):
                    rows.append(dict(figure=n, series=name, quantity=measure, outer=step,
                        group='selected' if j else 'mean', count=1 if j else 6000,
                        trial=trial if j else None, combined_pass=passed if j else None,
                        value=raw_value, display=display))
        a = ('Trial IDs start at zero. This is the 30-round screening experiment. Every start is converted to linear units before averaging.'
             if updated else
             'IDs start at one. The highest final epigraph passing primal feasibility is kept. The MATLAB trial missed an inner check.')
        b = ('Take the largest positive constraint residual per trial, then average. Only the display floors values below 10⁻¹².'
             if gap else
             'The epigraph is a solver variable. A positive residual means the weakest target is below this value.')
        c.label(32, 815, a, 14, INK)
        c.label(32, 844, b, 14, MUTED)
        tag = 'replayed' if updated else 'linear'
        files[f'echo-{n:02d}-{tag}.svg'] = c.finish()
        files[f'echo-{n:02d}-{tag}.csv'] = table(rows)
    return files


def make(part='all', root=SENSE, work=HERE):
    need(part in ('all', 'gain', 'linear', 2, 3, 4), 'plot group')
    files = {}
    for n in (2, 3, 4):
        if part in ('all', 'gain', n):
            files.update(gains(n, work))
    if part in ('all', 'linear'):
        files.update(linear_charts(legacy(root)))
    return files


def collection(root=SENSE,work=HERE):
    data=make('all',root,work)
    data.update(linear_charts(revised(work/'linear',root,work),updated=True))
    need(len(data)==16,'one-way power and two sets of linear traces')
    return data


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    selection = cli.add_mutually_exclusive_group()
    selection.add_argument('--part', choices=['gain', 'linear', '2', '3', '4'])
    selection.add_argument('--block', type=int, metavar='0..187')
    selection.add_argument('--updated', type=Path, metavar='BLOCK_DIRECTORY')
    cli.add_argument('--output', type=Path)
    options = cli.parse_args()
    if options.block is not None:
        if options.output is None:
            cli.error('--block needs --output')
        path = options.output / f'linear-block-{options.block:03d}.json'
        if path.exists():
            cli.error('block already present')
        block = replay_block(options.block)
        options.output.mkdir(parents=True, exist_ok=True)
        with path.open('x', encoding='utf8', newline='\n') as f:
            json.dump(block, f, separators=(',', ':'), allow_nan=False)
            f.write('\n')
        print(path)
        return
    if options.updated:
        files = linear_charts(revised(options.updated), updated=True)
    else:
        part = options.part or 'all'
        files = collection() if part=='all' else make(int(part) if part.isdigit() else part)
    if options.output:
        options.output.mkdir(parents=True)
    for name, text in files.items():
        if options.output:
            with (options.output/name).open('xb') as f:
                f.write(text.encode('utf8'))
        elif name.endswith('.csv'):
            from compare import tabular
            tabular(text, HERE/'figures'/name)
        else:
            need(text == (HERE/'figures'/name).read_text(encoding='utf8'), name)
        print(name, len(text.encode('utf8')))


if __name__ == '__main__':
    main()
