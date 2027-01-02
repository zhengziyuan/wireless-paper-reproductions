"""Numerical stages for one explicitly selected run of the 100 W model."""
from contextlib import contextmanager
from pathlib import Path
import sys
import time

import numpy as np
from run_store import HERE, HOT, GRID, STRICT, PARENT_MODULES, load, save, require

# The two strict modules provide a moment formula, not input observations.
sys.path[:0] = [str(HOT), str(GRID), str(STRICT)]
import channel
import transfer
import physical_sweep
import measure
import shared_model
import shared_study
import corrected_rows
import corrected_figures

for key in PARENT_MODULES:
    require(Path(sys.modules[key].__file__).resolve() == HOT / (key+'.py'), f'Unexpected module {key}')
for key, folder in [('grid_math', GRID), ('fig10_independent', STRICT)]:
    require(Path(sys.modules[key].__file__).resolve() == folder / (key+'.py'), 'Strict kernel path')


@contextmanager
def locations(module, **fields):
    """Supply a root to the existing fixed-location readers in this serial process."""
    old = {name: getattr(module, name) for name in fields}
    try:
        for name, value in fields.items():
            setattr(module, name, value)
        yield
    finally:
        for name, value in old.items():
            setattr(module, name, value)


def physical_inputs():
    """Check the six compact layouts. Neither scores nor initial beams are allowed."""
    src = load(HERE / 'instant-inputs.json')
    require(set(src) == {'layouts', 'records'}, 'Model-only input')
    geometry = {'pos_array', 'pos_user', 'bore_sight', 'pos_RIS'}
    parameters = set('K U M N J P_T cas_PL protected ground satellite B_u G_R lambda_c T_cs D k_b'.split())
    require(len(src['layouts']) == 12 and src['layouts'][:6] == [None]*6, 'Reserved layout indices')
    require(len(src['records']) == 6, 'Six configurations')
    for u, rec in enumerate(src['records'], start=1):
        require(set(rec) == {'layout', 'parameters'} and rec['layout'] == u + 5, 'Layout identifier')
        require(set(src['layouts'][u+5]) == geometry and set(rec['parameters']) == parameters,
                'Unexpected data in a model record')
        cfg = transfer.parameters('4b', u)
        p = transfer.describe(cfg)
        require((p['users'], p['cells'], p['ratio'], p['watts'], p['gain'], p['bandwidth']) ==
                (u, 25, 100., 100., 1.e5, 2.e8), 'Physical inputs')
        require(abs(p['amplitude']-.28) < 1.e-14 and abs(p['threshold']-10**.3) < 1.e-14,
                'Physical amplitude and protected SINR')
    require(transfer.parameters('8a', 4)['locations'] == transfer.parameters('9', 7)['locations'],
            'Shared last aperture point')
    require(channel.TOTAL == 1000 and physical_sweep.LIMIT == 600, 'Sampling bank and solver cap')


def admission(out):
    """Recompute all 18 protected-only brackets, including the 50 W calibration."""
    data = shared_model.admission()
    cases = data.pop('cases')
    require(len(cases) == 18, 'Protection grid')
    data['derivatives'] = [shared_study.verify_gradient(shared_model.config(c['db'], c['U']))
                           for c in cases]
    # Extra diagnostic starts are kept outside the design population.
    data['test'] = []
    for j in (0, 5, 11, 17):
        c = cases[j]
        cfg = shared_model.config(c['db'], c['U'])
        for method in shared_study.METHODS:
            law = shared_model.model(cfg, method != 'NoRIS')
            trial = shared_study.one(law, shared_model.projector(law),
                                     c['profiles']['common'], method, 107)
            data['test'].append(trial[0])
    save(out / 'common-guard.json', data)
    for db in (0, 10, 20):
        block = [c for c in cases if c['db'] == db]
        require([c['U'] for c in block] == list(range(1, 7)), 'User counts')
        save(out / f'common-limit-{db}.json', block)
    keys = [t[:3] for t in shared_study.inputs(out)]
    expected = [('common', d, u) for d in (0, 10, 20) for u in range(1, 7)] + [('requested', 20, 6)]
    require(keys == expected, 'Changed admission pattern. Inspect the computed intervals before rendering.')


def instantaneous(study, j, out):
    panel, index = transfer.grid()[j]
    q = physical_sweep.experiment(panel, index, study.draws)
    a = q['admission']
    require(a['admitted'] == study.draws and not a['excluded'], 'Unexpected channel exclusion')
    require(all(len(x) == study.draws for x in q['raw'].values()), 'Paired returns')
    for entry in q['methods'].values():
        require(entry['min_margin'] >= -1.e-8 and entry['max_error'] <= 1.e-7, 'Physical return')
        require(entry['stops'] + len(entry['limited']) + len(entry['blocked']) == study.draws,
                'Stopping records')
    users = q.pop('users')
    require(bool(users) == (j in (5, 11)), 'Distribution settings')
    if users:
        save(out / 'transferred' / f'users-{j:02}.json', users)
    save(out / 'transferred' / f'case-{j:02}.json', q)


def timing(study, u, source, out):
    """Same timing scope at every batch size. Keep a zero CPU tick in a short preview."""
    cfg = transfer.parameters('4b', u)
    pars = transfer.describe(cfg)
    baseline = load(source / 'transferred' / f'case-{5+u:02}.json')
    require(baseline['n'] == study.draws and baseline['description'] == pars, 'Timing control')
    with transfer.limits(pars['watts'], pars['threshold']):
        batch, ids, gate = transfer.generate(cfg, study.draws)
        require(gate['excluded'] == [] and len(ids) == study.draws, 'Timed draw IDs')
        h, g, b, theta, p = batch
        records = []
        cpu = time.process_time
        for repeat in range(study.repetitions):
            order = ('Trust', 'Alternating')
            if (repeat+u) % 2:
                order = order[::-1]
            for slot, key in enumerate(order):
                before = time.perf_counter()
                start = cpu()
                if key == 'Trust':
                    a = cpu()
                    angles, phase_info = measure.solve(h, g, b, theta)
                    phase = cpu()-a
                    z = measure.run(h, g, b, angles, p, 'Random', iterations=measure.LIMIT)
                    z['stopped'] &= phase_info['stopped']
                else:
                    z = measure.alternate(*batch, timer=cpu)
                    phase = z['phase_time']
                total = cpu()-start
                elapsed = time.perf_counter()-before
                require(0 <= phase <= total + 1.e-10 and elapsed > 0, 'Clock order')
                require(study.mode != 'full' or phase > 0, 'CPU time unresolved in a full batch')
                error = float(np.max(abs(z['rates'].sum(axis=1)-baseline['raw'][key])))
                require(error < 2.e-7 and z['stopped'].sum() == baseline['methods'][key]['stops'],
                        'Timing changed the numerical result')
                records.append(dict(method=key, repeat=repeat, order=slot, total=total,
                                    phase=phase, elapsed=elapsed, max_difference=error))
        log = dict(users=u, n=study.draws, records=records)
        if u == 6:
            # Additional path, excluded from the Figure 3 time intervals.
            trial = measure.alternate(*batch, cap=120)
            y = trial['path']
            for step, key in ((20, 'AO20'), (100, 'Alternating')):
                err = float(np.max(abs(y[:, step]-baseline['raw'][key])))
                require(err < 2.e-7, 'Trajectory agreement')
            log.update(trace=y.mean(axis=0).tolist(),
                       trace_se=(y.std(axis=0, ddof=1)/np.sqrt(study.draws)).tolist(),
                       step_histogram=np.bincount(trial['steps'], minlength=121).tolist(),
                       stops120=int(trial['stopped'].sum()), step100_difference=err)
    save(out / 'timing' / f'users-{u}.json', log)


def field(study, j, source, out):
    label, d, u, gate = shared_study.inputs(source)[j]
    result = shared_study.experiment(d, u, gate, starts=study.starts)
    for method, selected in result['designs'].items():
        trials = selected['trials']
        require(len(trials) == study.starts and [row['seed'] for row in trials] == list(range(study.starts)),
                'Seed coverage')
        require(selected['score'] == max(x['score'] for x in trials) and
                selected['score'] == trials[selected['index']]['score'], 'Moment selection')
        require(len(selected['mc']['samples']) == study.evaluation and
                min(selected['sinr'][:-u]) >= gate['target']-1.e-8, 'Statistical evaluation')
        for row in trials:
            require(row['protection_margin'] >= -1.e-8 and row['power_error'] < 1.e-7, method)
    save(out / 'common-fields' / f'field-{j:02}.json', dict(profile=label, **result))


def calculate(run, name, out):
    """Select model-only inputs and the verified prior stages of this run."""
    with locations(channel, HERE=HERE):
        physical_inputs()
        if name == 'admission':
            admission(out)
        elif name.startswith('instant-'):
            instantaneous(run.study, int(name[-2:]), out)
        elif name.startswith('field-'):
            field(run.study, int(name[-2:]), run.root / 'admission', out)
        elif name.startswith('clock-'):
            u = int(name[-1])
            timing(run.study, u, run.root / f'instant-{5+u:02}', out)
        elif name == 'result':
            from fresh_report import assemble
            assemble(run, out)
        else:
            raise ValueError(name)
