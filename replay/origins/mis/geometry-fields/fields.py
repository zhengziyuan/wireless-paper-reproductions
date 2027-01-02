"""Recover the three schedules used alongside sensing Figures 8, 10 and 14.

Python 3.10+ standard library. With --geometry the script can run in an
otherwise empty directory. No original program, plots or data are inputs
to the geometry calculation. See README.md for the full replay stages.
"""
import argparse
import cmath
import csv
import io
import json
import math
from dataclasses import dataclass
from itertools import product
from math import cos, sin, pi, log, log10, fsum, radians
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALES = (('single_PRI', 10 ** (-73.88 / 10)), ('archive', (0.04 * 0.0016) ** 2 / 0.001))
FIGURES = (8, 10, 14)
TIE_DB = 1e-10
TABLES = ('settings.csv', 'targets.csv', 'summary.json')


def require(ok, message):
    if not ok:
        raise ValueError(message)


@dataclass(frozen=True)
class Case:
    figure: int
    point: int
    m: int
    n: int
    az: int
    polar: int
    dbm: int
    scale: str
    eta: float

    @property
    def key(self):
        return self.figure, self.point, self.scale

    @property
    def width(self):
        return self.m - self.n + 1

    @property
    def scene(self):
        return dict(ms1=[self.m, self.m], ms2=[self.n, self.n],
                    Kphi=self.az, Ktheta=self.polar, power_dbm=self.dbm)

    @property
    def dotted(self):
        return {8: self.n == 6, 10: self.m-self.n == 4,
                14: self.n == 16 and self.polar == 3}[self.figure]


def layouts(figure):
    if figure == 8:
        for dbm, n in product(range(15, 31, 3), range(6, 10)):
            yield 10, n, 2, 2, dbm
    elif figure == 10:
        for m, d in product(range(10, 15), range(1, 5)):
            yield m, m-d, 2, 2, 30
    else:
        require(figure == 14, 'figure')
        for a, (n, p) in product(range(2, 8), ((17, 2), (16, 2), (15, 2), (16, 3))):
            yield 20, n, a, p, 30


def settings():
    for f in FIGURES:
        for j, (m, n, a, p, dbm) in enumerate(layouts(f)):
            for name, per_watt in SCALES:
                yield Case(f, j, m, n, a, p, dbm, name,
                           per_watt * 10 ** ((dbm - 30) / 10))


def unit(z):
    require(abs(abs(z)-1) <= 1e-12, 'invalid saved phasor')
    return z / abs(z)


def phasors(rows, size):
    require(len(rows) == size, 'shape of phase array')
    return tuple(unit(complex(r, i)) for r, i in rows)


def cell_sum(cells):
    return complex(fsum(v.real for v in cells), fsum(v.imag for v in cells))


class Field:
    """Explicit complex aperture at every legal displacement."""
    def __init__(self, q):
        m, n = q.m, q.n
        self.q = q
        self.locs = tuple(product(range(m), repeat=2))
        self.angles = tuple((90*a/(q.az-1), 30+40*b/(q.polar-1))
                            for b in range(q.polar) for a in range(q.az))
        self.rays = [(sin(radians(t))*cos(radians(a)), sin(radians(t))*sin(radians(a)))
                     for a, t in self.angles]
        self.indices = range(len(self.angles))
        self.steer = [[cmath.exp(2j*pi*(r*x+c*y)/3) for r, c in self.locs]
                      for x, y in self.rays]
        self.covers = [tuple((i+r)*m+j+c for r, c in product(range(n), repeat=2))
                       for i, j in product(range(q.width), repeat=2)]
        self.slots = range(len(self.covers))

    def initial(self):
        gap = self.q.width-1
        def chirp(width, sign):
            return tuple(cmath.exp(sign * 1j*pi*(r*r+c*c)/(3*gap))
                         for r, c in product(range(width), repeat=2))

        # A true half-cell step goes to the larger integer even if
        # evaluating sin(30 degrees) returned just under 0.5.
        def nearest(x):
            u = gap*x
            i = math.floor(u)
            return i + int(u-i >= 0.5-1e-13)

        ids = [nearest(x)*self.q.width + nearest(y) for x, y in self.rays]
        if gap == 1 and self.q.az == self.q.polar == 2:
            require(ids == [2, 1, 2, 1], 'half-cell angles must round up along each axis')
        return (chirp(self.q.m, -1), chirp(self.q.n, 1)), ids

    def aperture(self, phase, slot):
        w = list(phase[0])
        for i, z in zip(self.covers[slot], phase[1], strict=True):
            w[i] *= z
        return w

    def fields(self, phase, slot):
        w = self.aperture(phase, slot)
        return [cell_sum([v*a for v, a in zip(w, row, strict=True)]) for row in self.steer]

    def sweep(self, phase):
        return [[self.q.eta * abs(f)**4 for f in self.fields(phase, s)] for s in self.slots]

    def powers(self, echo, s, k):
        desired = echo[s][k]
        interference = fsum(echo[s][j] for j in self.indices if j != k)
        return desired, interference, 10*log10(desired/(1+interference)) if desired > 0 else -math.inf

    def top(self, echo):
        winners = []
        for k in self.indices:
            levels = [self.powers(echo, s, k)[2] for s in self.slots]
            best = max(levels)
            require(math.isfinite(best), 'zero response at every position')
            winners.append([s for s in self.slots if best-levels[s] <= TIE_DB])
        return winners

    def select(self, echo, schedule):
        require(len(schedule) == len(self.angles) and
                all(type(s) is int and s in self.slots for s in schedule), 'slot IDs')
        samples = [self.powers(echo, s, k) for k, s in enumerate(schedule)]
        worst = min(t[2] for t in samples)
        require(math.isfinite(worst), 'a selected target is in an exact null')
        if len(set(schedule)) < len(schedule):
            require(worst < 0, 'a shared stop must leave at least one SINR below 0 dB')
        return Choice(tuple(schedule), samples, worst)

    def weighted_gradient(self, phase, selected, multipliers):
        """Angular derivative of the weighted sum of fixed-stop log SINRs."""
        p = self.q.m**2
        g = [0.] * (p+self.q.n**2)
        for k, slot in enumerate(selected.ids):
            w = self.aperture(phase, slot)
            cells = [[z*a for z, a in zip(w, row, strict=True)] for row in self.steer]
            volts = [cell_sum(c) for c in cells]
            terms = [0.] * p
            for j, f in enumerate(volts):
                coeff = (-4/abs(f)**2 if k == j else
                         4*self.q.eta*abs(f)**2/(1+selected.samples[k][1]))
                z = coeff*multipliers[k]*f.conjugate()
                for a, v in enumerate(cells[j]):
                    terms[a] += (z*v).imag
            for a, h in enumerate(terms):
                g[a] += h
            for b, a in enumerate(self.covers[slot]):
                g[p+b] += terms[a]
        return g

    def difference(self, phase, ids, weights, g):
        # Differentiate the fixed schedule, not a discontinuous argmax.
        v = [sin(1+i*0.3129) for i in range(len(g))]
        length = math.hypot(*v)
        dv = [a/length for a in v]
        analytic = fsum(a*b for a, b in zip(g, dv, strict=True))

        def scalar(h):
            rotated = [z*cmath.exp(1j*h*a) for z, a in zip(phase[0]+phase[1], dv, strict=True)]
            trial = rotated[:self.q.m**2], rotated[self.q.m**2:]
            result = []
            for k, s in enumerate(ids):
                e = [self.q.eta * abs(f)**4 for f in self.fields(trial, s)]
                result.append(weights[k]*log(e[k]/(1+fsum(e[:k]+e[k+1:]))))
            return fsum(result)

        h = 2e-5
        return abs(analytic - (scalar(h)-scalar(-h))/(2*h))


@dataclass
class Choice:
    ids: tuple
    samples: list
    worst: float

    @property
    def used(self):
        return len(set(self.ids))


def geometry():
    """Phase I. No file input of any kind."""
    result = {}
    for q in settings():
        model = Field(q)
        phases, ids = model.initial()
        power = model.sweep(phases)
        geo = model.select(power, ids)
        best = model.top(power)
        # Keep the geometric stop on numerical ties, else choose the first.
        free = model.select(power, [s if s in top else top[0] for s, top in zip(ids, best, strict=True)])
        require(all(y[2] >= x[2]-TIE_DB for x, y in zip(geo.samples, free.samples, strict=True)),
                'a free assignment cannot reduce the score')
        require(q.key not in result, 'duplicate experiment label')
        result[q.key] = dict(q=q, geo=geo, free=free, tied=sum(len(z)>1 for z in best))
    require(len(result) == 136, 'coverage')
    return result


def close(a, b, label, tol=1e-7):
    require(math.isfinite(float(a)) and math.isfinite(float(b)) and
            abs(float(a)-float(b)) <= tol, f'{label}: {a} vs {b}')
    return abs(float(a)-float(b))


def key(scene):
    return tuple(scene['ms1'] + scene['ms2'] +
                 [scene['Kphi'], scene['Ktheta'], scene['power_dbm']])


def recover(products, source):
    """Phase II. Read only the controls needed to audit the numerical design."""
    wanted = {key(r['q'].scene) for r in products.values()}
    cases = {}
    for path in sorted((source/'power').glob('cases-*.json')):
        for row in json.loads(path.read_bytes()):
            identity = key(row['scene'])
            if identity not in wanted:
                continue
            require(identity not in cases, 'ambiguous numerical controls')
            cases[identity] = row
    require(cases.keys() == wanted and len(cases) == 64, 'coverage by physical input')

    for r in products.values():
        q = r['q']
        record = cases[key(q.scene)]
        require(q.scene == record['scene'], 'numerical geometry')
        block = record['designs'][q.scale]
        phase = phasors(block['phi'], q.m**2), phasors(block['theta'], q.n**2)
        solver = block['certificate']
        m = Field(q)
        power = m.sweep(phase)
        chosen = m.select(power, solver['schedule'])
        tops = m.top(power)
        require(all(s in options for s, options in zip(chosen.ids, tops, strict=True)),
                f'{q.key}: numerical schedule is not a maximizing branch')
        require(chosen.worst >= r['free'].worst-1e-7, 'retained analytic floor')
        weights = solver['multipliers']
        require(len(weights) == len(chosen.ids) and abs(fsum(weights)-1.) <= 1e-8 and
                min(weights) >= -1e-10, 'invalid user weights')
        gradient = m.weighted_gradient(phase, chosen, weights)
        residual = math.hypot(*gradient)
        slack = fsum(w*(sample[2]-chosen.worst)*log(10)/10
                     for w, sample in zip(weights, chosen.samples, strict=True))
        passed = residual <= 1e-5 and slack <= 1e-6
        error = m.difference(phase, chosen.ids, weights, gradient)
        require(error <= 1e-7, 'directional derivative check')
        other = next(v for name, v in SCALES if name != q.scale)
        factor = other*10**((q.dbm-30)/10)/q.eta
        held = min(10*log10(factor*p/(1+factor*i)) for p, i, _ in chosen.samples)
        r.update(idx=record['index'], block=block, opt=chosen, grad=residual, slack=slack,
                 stationary=passed, rescaled=held, deriv_error=error)


def same_design(saved, choice, label):
    require(tuple(saved['schedule']) == choice.ids and saved['offset_count'] == choice.used,
            label+' assignment')
    d = close(saved['worst'], choice.worst, label+' minimum')
    for (d0, i0, y0), s, i, y in zip(choice.samples, saved['snr'], saved['interference'],
                                      saved['per_target'], strict=True):
        d = max(d, close(y, y0, label+' target'), close(s, 10*log10(d0), label+' desired'))
        close(i, i0, label+' interference', 1e-9*max(1, i0))
    return d


def compare(products, source):
    """Phase III. Reconcile all published values, schedules and acceptance tests."""
    rows = {}
    for f in FIGURES:
        with (source/'figures'/f'echo-{f:02d}.csv').open(encoding='utf8', newline='') as stream:
            for row in csv.DictReader(stream):
                k = (int(row['figure']), int(row['point']), row['scale'])
                require(k[0] == f and k not in rows, 'duplicated figure or point')
                rows[k] = row
    require(rows.keys() == products.keys(), 'unpaired plotted labels')

    for k, v in products.items():
        t = rows[k]
        q, geo, free, opt = (v[a] for a in ('q', 'geo', 'free', 'opt'))
        side = q.width
        block = v['block']
        test = block['certificate']
        expected = (v['idx'], q.m, q.n, q.dbm, q.az, q.polar, q.az*q.polar, side**2)
        require(expected == tuple(int(t[a]) for a in
                ('index', 'm', 'n', 'power_dBm', 'azimuths', 'polar', 'targets', 'slots')),
                'reported dimensions')
        require(t['design'] == 'geometric' and int(t['used']) == opt.used and
                t['stationary'] == str(v['stationary']) and test['passed'] is v['stationary'],
                'assignment count or stationarity of the numerical design')
        close(t['coefficient'], q.eta, 'table power law', 1e-12*q.eta)
        close(block['level'], q.eta, 'control power law', 1e-12*q.eta)
        ref = t['reference_dB']
        require(bool(ref) == q.dotted, 'reference membership')
        if ref:
            close(ref, opt.worst, 'dotted numerical reference')
        dg = close(t['gradient'], v['grad'], 'angular norm', 1e-9)
        close(test['gradient'], v['grad'], 'control angular norm', 1e-9)
        ds = close(t['slack'], v['slack'], 'slack', 1e-9)
        close(test['slack'], v['slack'], 'control slack', 1e-9)
        close(test['last'], opt.worst*log(10)/10, 'control log ratio')
        close(block['other'], v['rescaled'], 'other coefficient')
        d0 = close(t['value_dB'], geo.worst, 'geometric plot')
        d1 = close(t['reassigned_dB'], free.worst, 'same phases reselected')
        d2 = close(t['optimized_dB'], opt.worst, 'numerical solution')
        d3 = close(t['rescaled_dB'], v['rescaled'], 'numerical rescaling')
        close(t['geometric_dB'], geo.worst, 'geometric column')
        ctrls = block['controls']
        cg = same_design(ctrls['analytic'], geo, 'geometry')
        co = same_design(block['solution'], opt, 'numerical')
        original_ids = tuple(ctrls['assigned']['schedule'])
        alt = original_ids != free.ids
        if alt:
            # Accept a different label only if it is also a maximizing slot.
            m = Field(q)
            power = m.sweep(m.initial()[0])
            require(all(s in best for s, best in zip(original_ids, m.top(power), strict=True)),
                    'archived free choice outside the numerical tie')
            free = m.select(power, original_ids)
        cf = same_design(ctrls['assigned'], free, 'free')
        v.update(alternative=alt, errors=(d0, d1, d2, d3, max(cg, co, cf), dg, ds))


def rows_for(products):
    """One settings row and K target rows per labelled input."""
    overall, by_target = [], []
    for v in products.values():
        q = v['q']
        axes = dict(figure=q.figure, point0=q.point, scale=q.scale)
        summary = dict(axes, m=q.m, n=q.n, azimuths=q.az, polar_angles=q.polar,
                       targets=q.az*q.polar, power_dBm=q.dbm, eta=q.eta,
                       available_slots=q.width**2)
        labels = ('geo', 'free', 'opt') if 'opt' in v else ('geo', 'free')
        for tag in labels:
            choice = v[tag]
            summary[tag+'_slots0'] = ' '.join(map(str, choice.ids))
            summary[tag+'_used'] = choice.used
            summary[tag+'_min_dB'] = choice.worst
            if tag == 'free':
                summary['free_gain_dB'] = choice.worst-v['geo'].worst
        if 'opt' in v:
            summary.update(opt_stationary=v['stationary'], opt_grad=v['grad'], opt_slack=v['slack'],
                           opt_rescaled_dB=v['rescaled'], opt_dotted=q.dotted,
                           opt_power_index0=v['idx'], opt_used_differs=v['opt'].used != v['geo'].used)
        overall.append(summary)

        for j in range(q.az*q.polar):
            target = dict(axes, target0=j, azimuth_deg=90*(j % q.az)/(q.az-1),
                          polar_deg=30+40*(j//q.az)/(q.polar-1))
            for tag in labels:
                item = v[tag]
                s = item.ids[j]
                signal, interference, db = item.samples[j]
                target[tag+'_slot0'] = s
                target[tag+'_signal'] = signal
                target[tag+'_interference'] = interference
                target[tag+'_sinr_dB'] = db
            by_target.append(target)
    return overall, by_target


def summarize(products):
    def count(records):
        def changed(a, b):
            return sum(v[a].ids != v[b].ids for v in records)

        def unequal(a, b):
            return sum(v[a].used != v[b].used for v in records)

        out = dict(rows=len(records), target_rows=sum(len(v['geo'].ids) for v in records),
                   geometric_shared=sum(v['geo'].used < len(v['geo'].ids) for v in records),
                   free_shared=sum(v['free'].used < len(v['free'].ids) for v in records),
                   free_geo_other_slots=changed('free', 'geo'),
                   free_geo_other_count=unequal('free', 'geo'),
                   free_improvement_over_1e_6_dB=sum(v['free'].worst-v['geo'].worst > 1e-6 for v in records),
                   free_top_ties=sum(v['tied'] for v in records))
        if 'opt' in records[0]:
            out.update(opt_shared=sum(v['opt'].used < len(v['opt'].ids) for v in records),
                       opt_stationary=sum(v['stationary'] for v in records),
                       opt_dotted=sum(v['q'].dotted for v in records),
                       opt_geo_other_slots=changed('opt', 'geo'),
                       opt_geo_other_count=unequal('opt', 'geo'),
                       opt_free_other_count=unequal('opt', 'free'),
                       saved_free_tie_changes=sum(v['alternative'] for v in records))
        return out

    rows = list(products.values())
    data = dict(panels={str(f): count([v for v in rows if v['q'].figure == f]) for f in FIGURES},
                scales={name: count([v for v in rows if v['q'].scale == name]) for name, _ in SCALES},
                total=count(rows),
                distinct_scaled_inputs=len({(key(v['q'].scene), v['q'].scale) for v in rows}))
    if 'opt' in rows[0]:
        maxima = [max(col) for col in zip(*(v['errors'] for v in rows), strict=True)]
        data['max_abs_error'] = dict(zip(('geo_plot_dB', 'free_dB', 'opt_dB',
                                          'opt_rescaled_dB', 'target_and_control_dB',
                                          'opt_grad', 'opt_slack'),
                                         maxima, strict=True))
        data['max_abs_error']['weighted_derivative'] = max(v['deriv_error'] for v in rows)
    return data


def csv_text(rows):
    out = io.StringIO()
    w = csv.DictWriter(out, list(rows[0]), lineterminator='\n')
    w.writeheader()
    for row in rows:
        w.writerow({k: format(v, '.14g') if type(v) is float else v for k, v in row.items()})
    return out.getvalue()


def build(geometry_only=False, source=HERE.parent):
    data = geometry()
    if not geometry_only:
        recover(data, source)
        compare(data, source)
    summary = summarize(data)
    out = [csv_text(v) for v in rows_for(data)]
    out.append(json.dumps(summary, indent=2, allow_nan=False)+'\n')
    return dict(zip(TABLES, out, strict=True))


def verify_products(files, reference=HERE):
    for name in TABLES[:2]:
        got = csv.DictReader(io.StringIO(files[name]))
        ref = csv.DictReader(io.StringIO((reference/name).read_text(encoding='utf8')))
        require(ref.fieldnames == got.fieldnames, 'field names')
        for a, b in zip(got, ref, strict=True):
            require(a.keys() == b.keys() and None not in a, 'row shape')
            for field, value in a.items():
                if field.endswith('_dB') or field.endswith('_deg'):
                    close(value, b[field], field)
                elif field.endswith(('_signal', '_interference')) or field == 'eta':
                    close(value, b[field], field, 1e-8*max(abs(float(value)), 1e-16))
                elif field in ('opt_grad', 'opt_slack'):
                    close(value, b[field], field, 1e-9)
                else:
                    require(value == b[field], (name, field, value, b[field]))
    got = json.loads(files[TABLES[2]])
    ref = json.loads((reference/TABLES[2]).read_bytes())
    require(got['max_abs_error'].keys() == ref['max_abs_error'].keys(), 'error diagnostics')
    for record in (got, ref):
        require(all(0 <= v <= 1e-7 for v in record.pop('max_abs_error').values()),
                'reported errors exceed thresholds')
    require(got == ref, 'counts')


def save(files, destination):
    destination.mkdir(parents=True, exist_ok=False)
    for name, body in files.items():
        with (destination/name).open('x', encoding='utf8', newline='') as stream:
            stream.write(body)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group()
    group.add_argument('--geometry', type=Path, metavar='NEW_DIR', help='standalone, no stored inputs')
    group.add_argument('--make', type=Path, metavar='NEW_DIR', help='include numerical checks and save tables')
    args = cli.parse_args()
    files = build(geometry_only=args.geometry is not None)
    destination = args.geometry or args.make
    if destination is None:
        verify_products(files)
    else:
        save(files, destination)
    print(files['summary.json'], end='')


if __name__ == '__main__':
    main()
