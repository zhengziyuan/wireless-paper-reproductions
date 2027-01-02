"""Regenerate the power-protected MIS sensing design for Figure 4.

Run from replay/origins/mis with Python and the replay dependencies.
By default the only initial data are the strict solver's model parameters.
Use --from-witness to explicitly substitute the saved SINR state for that solve.
See SECTOR.md for the distinction between these experiments.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import sys

import numpy as np
import scipy

MIS = Path(__file__).resolve().parents[1]
PEAK = MIS/'peaks'
STRICT = MIS.parents[2]/'strict'/'mis-sensing'
sys.path[:0] = [str(MIS), str(PEAK)]
from aperture import need, read, unpack
from sensing import Echo, DECLARED, targets
from contrast import trial, starting, SCENE, MUS
from peak_check import check
from peak_report import (chosen, provenance, rebuild, tabulate, target_table,
                         accounting)
from floor_steps import guarded as floor_search
from fixed_design import design
from ridge_refine import improve
from active_polish import run as local_search

SEED = 851
FIRST = 'path-sinr-851-70-2.json'
STEM = 'floor851'
SUBDIR = 'mis-sensing-fig3-20261229'
STEPS = ('warm', 'second', 'ridge', 'refined', 'tracked', 'local')
CAPS = dict(zip(STEPS, (900, 1150, 750, 650, 217, 1000), strict=True))
PLAN = dict(start=SEED, geometry=SCENE, coefficient=DECLARED,
            stages=CAPS, period=10, contrast=[70, 2], domain='sector',
            solver=dict(outer=30, inner=4000, random=241219071))
CODE = ('run.py', 'engine.py', 'solver_erratum.py', 'same_cone_projection.py',
        'normalization.py', 'settings_corrected.json')


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def scalar(x):
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, np.generic):
        return x.item()
    raise TypeError(type(x).__name__)


def put(file, value):
    if not isinstance(value, str):
        value = json.dumps(value, default=scalar, allow_nan=False, separators=(',', ':')) + '\n'
    file.parent.mkdir(exist_ok=True, parents=True)
    with file.open('xb') as f:
        f.write(value.encode('utf8'))


def close(a, b, tolerance=1.e-7):
    a, b = np.asarray(a), np.asarray(b)
    need(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
         and np.max(abs(a-b)) <= tolerance, 'physical agreement')


def decode(z):
    out = {key:np.array(z[key]['real']) + 1j*np.array(z[key]['imag'])
           for key in ('phi', 'theta')}
    out.update(X=np.array(z['X']), eta=np.asarray(z['eta']))
    return out


def validate_start(q):
    """Verify phase storage, relaxed scheduling and SINR without the strict code."""
    need(q['original_start'] == SEED and q['language'] == 'python', 'Python start 851')
    z = decode(q['state'])
    phi, theta, X = z['phi'], z['theta'], z['X']
    need(phi.shape == (400,) and theta.shape == (256,) and X.shape == (9, 25)
         and z['eta'].shape == (), 'strict state dimensions')
    close(np.abs(np.r_[phi, theta]), np.ones(656), 1.e-12)
    close(X.sum(1), np.ones(9), 1.e-12)
    need(X.min() >= -1.e-12, 'probabilities')
    m = Echo(SCENE)
    # This route rebuilds every position, with all eight competing targets.
    echo = m.eta*abs(m.A @ m.full(phi, theta).T)**4
    gamma = echo/(1. + (1.-np.eye(9)) @ echo)
    relaxed = (X*gamma).sum(1)
    binary = np.eye(25)[X.argmax(1)]
    result = q['metrics']
    close(result['binary_schedule'], binary)
    close(result['min_relaxed_metric'], min(relaxed))
    close(result['min_binary_metric'], min((binary*gamma).sum(1)))
    close(result['maximum_constraint'], float(z['eta'])-min(relaxed))
    close(result['eta'], z['eta'])
    return float(min(relaxed))


def resolve_start(directory):
    """Use the original 1-based stream order and complete per-start budgets."""
    root = directory.resolve(strict=True)
    stamps = {k:digest(root/k) for k in CODE}
    sys.path.insert(0, str(root))
    import run as strict
    from engine import sensing_solve, serialize
    settings = read(root/'settings_corrected.json')
    need(settings['kind'] == 'sensing' and settings['number_of_starts'] == 6000
         and settings['outer_iterations'] == 30 and settings['rcg_max_iterations'] == 4000
         and settings['initialization']['seed'] == PLAN['solver']['random']
         and settings['line_search']['line_search_policy'] == 'corrected_product_pr_wolfe'
         and settings['line_search']['non_descent_policy'] == 'documented_non_descent_restart'
         and settings['reference_echo_noise_domain'] == 'raw_per_PRI'
         and settings['reference_echo_unit'] == 'inverse_watt'
         and settings['effective_reference_gain_factor'] == 1
         and settings['reference_echo_db'] == -73.88 and settings['power_dbm'] == 30
         and settings['spacing_over_wavelength'] == 1./3.
         and settings['incidence_direction_cosines'] == [0, 0], 'full strict solver settings')
    m = strict.make_model(SCENE, settings)
    need((m.M, m.N, m.U, m.targets) == (400, 256, 25, 9), 'strict array and positions')
    close(np.column_stack((m.config['azimuth_deg'], m.config['elevation_deg'])), targets(SCENE))
    close(m.beta, np.full(9, DECLARED), 1.e-20)
    close(m.config['noise_over_power'], 1., 1.e-14)
    rng = strict.PortableRandom(settings['initialization']['seed'])
    for _ in range(SEED):
        z = strict.initialize(m, settings, rng)
    # Independently jump over 850 complete draws plus the 225 placement weights.
    close(np.r_[z['phi'], z['theta']], np.exp(1j*starting('seed-850')), 1.e-12)
    initial = serialize(z)
    z, history, scores = sensing_solve(m, z, strict.solver_options(settings), 'sinr')
    status = strict.solver_diagnostics(history, settings, 'sinr', m, z, scores)
    need(status['outer_termination_valid'] and 1 <= len(history) <= 30, 'outer budget')
    for name in CODE[:-1]:
        need(Path(sys.modules[name[:-3]].__file__).resolve() == root/name, 'strict module source')
    need(stamps == {k:digest(root/k) for k in CODE}, 'unchanged solver sources')
    records = []
    for i, row in enumerate(history, 1):
        stop = row['stop']
        need(row['outer_iteration'] == i and 1 <= len(row['inner']) <= 4000,
             'ordered outer iterations and inner limits')
        records.append(dict(step=i, eta=row['eta'], q=row['q'], tolerance=row['epsilon_used'],
                      norm=stop['projected_kkt_norm'], reason=stop['reason'],
                      stored_entries=len(row['inner']), multipliers=row['lambda'],
                      penalty=row['rho_used'], step_norm=row['step']))
    state = dict(original_start=SEED, language='python', history=records, state=serialize(z),
                 metrics=scores, combined=status['convergence_verified'],
                 final_kkt=status['original_problem_kkt_verified'], diagnostics=status)
    return state, dict(mode='fresh', source_hashes=stamps, initial=initial, rng_end=rng.state)


def phase_input(folder):
    return folder/'initial'/SUBDIR/'selections.json'


def records_path(folder, stage):
    if stage == 'contrast':
        return folder/'contrast'/FIRST
    return folder/'peaks'/f'{STEM}-{stage}.json'


def start(folder, strict=STRICT, witness=None):
    need(not folder.exists(), 'choose a new destination')
    if witness is None:
        q, meta = resolve_start(strict)
    else:
        q = read(witness)['states'][str(SEED)]
        meta = dict(mode='provided_phases', witness_sha256=digest(witness))
    value = validate_start(q)
    folder.mkdir(parents=True, exist_ok=False)
    put(phase_input(folder), dict(states={str(SEED):q}))
    meta.update(plan=PLAN, numpy=np.__version__, scipy=scipy.__version__,
                phases_sha256=digest(phase_input(folder)))
    put(folder/'start.json', meta)
    print(meta['mode'], SEED, 'achieved relaxed SINR', value, 'KKT', q['final_kkt'], flush=True)
    return dict(mode=meta['mode'], score=value, combined=q['combined'], kkt=q['final_kkt'],
                sweeps=len(q['history']), entries=sum(x['stored_entries'] for x in q['history']),
                caps=sum(x['reason'] == 'iteration_cap' for x in q['history']))


def read_start(folder):
    meta = read(folder/'start.json')
    need(meta['plan'] == PLAN and meta['phases_sha256'] == digest(phase_input(folder)),
         'phase source or design settings changed')
    q = read(phase_input(folder))['states'][str(SEED)]
    validate_start(q)
    return q


def contrast_stage(folder):
    q = read_start(folder)
    f = records_path(folder, 'contrast')
    need(not f.exists(), 'contrast already evaluated')
    # starting() reads the local packet made above, never the distributed selection.
    z = trial('sinr-851', root=phase_input(folder).parent, inner=70, cycles=2)
    need(z['code'] == 'sinr-851' and z['inner'] == 70 and z['cycles'] == 2,
         'correct contrast budget')
    rows = z['steps']
    need(len(MUS) <= len(rows) <= 2*len(MUS)
         and all(1 <= sum(s['mu'] == mu for s in rows) <= 2 for mu in MUS)
         and all(0 <= s['iterations'] <= 70 for s in rows), 'continuation history')
    need(z['point']['min_db'] >= z['initial']['min_db']-1.e-8, 'keep hard incumbent')
    put(f, z)
    return dict(seed=q['original_start'], steps=len(rows), slots=z['point']['slots'],
                initial_db=z['initial']['min_db'], grid_db=z['point']['min_db'],
                dense_db=z['dense']['min_db'], floor=z['point']['desired'],
                caps=sum(s['iterations'] == 70 for s in rows),
                gradient=z['selected_test']['gradient'], final_stop=z['final_stop'])


def stage_result(z):
    t = z['test']
    return dict(cap=z['cap'], reason=z['reason'], grid_db=z['point']['min_db'],
                dense_db=z['dense']['min_db'], gradient=t['gradient'], slack=t['slack'],
                floor_min_log_slack=min(t['floor']['log_surplus']),
                accepted=z.get('accepted'), resets=z.get('resets'), calls=z.get('calls'),
                exchanges=z.get('exchanges', 0), iterations=z.get('iterations'),
                scheduler_model_db=z.get('final', {}).get('hard_db'))


def stage(folder, name, wall=None):
    """Perform exactly one explicitly requested stage. Older candidates stay on disk."""
    need(name in STEPS, 'stage name')
    read_start(folder)
    out = records_path(folder, name)
    need(not out.exists(), 'stage already completed')
    i = STEPS.index(name)
    source = records_path(folder, STEPS[i-1] if i else 'contrast')
    reference = read(records_path(folder, 'contrast'))
    parent = read(source)
    key = STEM+'_'+name
    initial = {'sinr851':reference}
    if i:
        initial[STEM+'_'+STEPS[i-1]] = parent
    cap = CAPS[name]
    result = None
    candidate = None
    if name == 'warm':
        z = floor_search(source, cap, 'sector', wall=wall)
    elif name == 'second':
        pair = design(source, STEM, 0, cap, wall=wall)
        z, candidate = pair['second'], pair.get('fixed')
    elif name in ('ridge', 'refined', 'tracked'):
        z, _, result = improve(source, cap, wall=wall, fine=name == 'refined',
                               track=name == 'tracked')
    else:
        z, candidate = local_search(source, cap, PLAN['period'], wall=wall)
    need(z['cap'] == cap and z['mode'] == 'sector', 'iteration budget and angular domain')
    provenance(key, z, initial)
    need(min(z['test']['floor']['log_surplus']) >= -1.e-8, 'nine physical echo floors')
    if result is None:
        result = check(z, .001)
    put(out, z)
    if candidate is not None:
        provenance(STEM+'_fixed', candidate, initial)
        put(folder/'candidates'/f'{name}.json', candidate)
    summary = dict(**stage_result(z), lower_db=result['lower_db'], upper_db=result['upper_db'],
                   equality_candidate=candidate is not None,
                   parent_sha256=digest(source), sha256=digest(out))
    if candidate is not None:
        summary['equality_sha256'] = digest(folder/'candidates'/f'{name}.json')
    put(folder/'checks'/f'{name}.json', summary)
    print(name, summary['reason'], summary['lower_db'], summary['upper_db'], flush=True)
    return summary


def collect(folder):
    """Rebuild the complete fixed-schedule path and check all stage transitions."""
    q = read_start(folder)
    path = records_path(folder, 'contrast')
    records = {'sinr851':read(path)}
    polished = {}
    for name in STEPS:
        f = records_path(folder, name)
        z = read(f)
        a = read(folder/'checks'/f'{name}.json')
        need(a['parent_sha256'] == digest(path) and a['sha256'] == digest(f),
             'matched parent and result')
        need(z['cap'] == CAPS[name] and z['reason'] == a['reason'], 'stage accounting')
        path = f
        records[STEM+'_'+name] = z
        if a['equality_candidate']:
            g = folder/'candidates'/f'{name}.json'
            need(digest(g) == a['equality_sha256'], 'equality result')
            polished[name] = read(g)
    seed = records['sinr851']
    need(seed['code'] == 'sinr-851' and q['original_start'] == SEED, 'phase path')
    return records, polished


def checks(folder, records, polished):
    # The original report assumes that every contrast block hit its cap.
    # Do not impose this historical stopping outcome on a new solve.
    data = {'sinr851':check(records['sinr851'], .001, control=True)}
    data['sinr851'].update(filename='../contrast/'+FIRST, source='sinr851')
    for name in STEPS:
        key = STEM+'_'+name
        data.update(rebuild(records, only=[key]))
        a = read(folder/'checks'/f'{name}.json')
        need(a['lower_db'] <= data[key]['upper_db']+1.e-8 and
             a['upper_db'] >= data[key]['lower_db']-1.e-8,
             'independent angular enclosures intersect')
    fixed = STEM+'_fixed'
    equal = {}
    for name, z in polished.items():
        # Recheck the 60 and 121 meshes and obtain tight continuous bounds.
        obs = rebuild(dict(records, **{fixed:z}), only=[fixed])[fixed]
        equal[name] = obs
    if equal:
        name = max(equal, key=lambda k:equal[k]['lower_db'])
        records[fixed], data[fixed] = polished[name], equal[name]
        put(records_path(folder, 'fixed'), polished[name])
    # chosen() compares only the physical, floor-preserving alternatives.
    selected, = [k for k in data if k.startswith(STEM+'_') and k in chosen(data)]
    return data, selected


def recheck_charts(files, key, solution, proof):
    """Verify each plotted target, including the two SINR conventions."""
    regular, gain = [list(csv.DictReader(io.StringIO(files[name])))
                     for name in ('echo-04.csv', 'echo-04-gain.csv')]
    need(len(regular) == len(gain) == 9, 'two complete target tables')
    service = proof['service']
    for j, (a, b) in enumerate(zip(regular, gain, strict=True)):
        need(a['design'] == key == b['design'] and int(a['target']) == j == int(b['target'])
             and int(a['slot']) == solution['point']['slots'][j] == int(b['slot']),
             'identical retained target and slot')
        p = service['power'][j]
        interference = service['interference'][j]
        close(p, float(a['signal']))
        close(p, DECLARED*float(b['target_power'])**2)
        close(p/(1.+interference), service['sinr'][j])
        close(float(a['sinr_dB']), 10.*np.log10(service['sinr'][j]))
        close(float(b['sinr_dB']), float(a['sinr_dB']))
        close(float(a['recovered_sinr_dB']), 10.*np.log10(service['archive_sinr'][j]))
        close(float(a['grid60_dB']), float(b['grid60_regularized_dB']))
        close(float(b['grid60_no_epsilon_dB']), 10.*np.log10(p/float(a['grid60_interferer'])))
        close(float(a['grid121_dB']), 10.*np.log10(solution['dense']['ratio'][j]))
        close(float(a['sector_lower_dB']), proof['peaks'][j]['lower_db'])
        close(float(a['sector_upper_dB']), proof['peaks'][j]['upper_db'])
        need(float(a['log_surplus']) >= -1.e-8, 'target power floor')
    return len(regular)


def report(folder):
    from main_echo_figures import guarded, sector_maps
    from echo_companions import gains
    path = folder/'peaks'
    need(not (path/'targets.csv').exists(), 'report already created')
    records, polished = collect(folder)
    data, key = checks(folder, records, polished)
    put(path/'enclosures.json', {k:v for k,v in data.items() if k.startswith(STEM+'_')})
    put(path/'controls.json', {'sinr851':data['sinr851']})
    put(path/'targets.csv', tabulate(target_table(records, data)))
    output = guarded(path)
    need(output['design'] == key, 'selected sector input')
    files = {**sector_maps(output), **gains(4, work=folder)}
    proof = data[key]
    count = recheck_charts(files, key, records[key], proof)
    for name, text in files.items():
        put(folder/'charts'/name, text)
    stages = {}
    for k, v in data.items():
        if k == 'sinr851':
            continue
        count_steps = accounting(k, records[k])
        stages[k] = dict(**stage_result(records[k]), lower_db=v['lower_db'],
                         upper_db=v['upper_db'], log_pass=v['certificate']['log_pass'],
                         linear_pass=v['certificate']['linear_pass'], used=count_steps['completed'])
    svc = proof['service']
    winner = dict(selected=key, count=count, slots=records[key]['point']['slots'],
                  grid_db=proof['grid_db'], dense_db=proof['dense_db'],
                  lower_db=proof['lower_db'], upper_db=proof['upper_db'],
                  minimum_power=svc['minimum_power'], minimum_sinr_db=svc['minimum_sinr_db'],
                  minimum_archive_sinr_db=svc['archive_minimum_sinr_db'],
                  certification=proof['certificate'],
                  upper_log_slack=proof.get('upper_log_slack'),
                  upper_linear_slack=proof.get('upper_linear_slack'))
    put(folder/'sector.json', dict(winner=winner, stages=stages))
    return winner


def compare(folder, archived, original=MIS):
    """Compare only after the new report exists. Never select a design using these data."""
    from main_echo_figures import guarded
    fresh = read_start(folder)
    old = read(archived)['states'][str(SEED)]
    validate_start(old)
    summary = read(folder/'sector.json')
    selected = summary['winner']['selected']
    older = guarded(original/'peaks')
    before, after = decode(old['state']), decode(fresh['state'])
    angles = lambda a,b:float(np.max(abs(np.angle(a*np.conjugate(b)))))
    h = lambda z:tuple((row['reason'], row['stored_entries']) for row in z['history'])
    change = dict(initial_mode=read(folder/'start.json')['mode'],
                  phase_change_rad=max(angles(before[k], after[k]) for k in ('phi', 'theta')),
                  schedule_change=float(np.max(abs(before['X']-after['X']))),
                  relaxed_delta=validate_start(fresh)-validate_start(old),
                  strict_history_matches=h(fresh) == h(old),
                  fresh_verified=bool(fresh['combined']), earlier_verified=bool(old['combined']))
    stages = {}
    for name in ('contrast', *STEPS, 'fixed'):
        current = records_path(folder, name)
        reference = records_path(original, name)
        if not current.is_file() or not reference.is_file():
            continue
        a, b = read(current), read(reference)
        phase = max(angles(unpack(a[k]), unpack(b[k])) for k in ('phi', 'theta'))
        stages[name] = dict(phase_change_rad=phase, same_slots=a['point']['slots']==b['point']['slots'],
                            same_exit=a.get('reason')==b.get('reason'),
                            grid_db_delta=a['point']['min_db']-b['point']['min_db'],
                            dense_db_delta=a['dense']['min_db']-b['dense']['min_db'])
    new, previous = summary['winner'], read(original/'peaks'/'enclosures.json')[older['design']]
    gain = dict(selected=selected, earlier=older['design'],
                lower_db=new['lower_db']-older['upper'], upper_db=new['upper_db']-older['lower'],
                minimum_sinr_db=new['minimum_sinr_db']-previous['service']['minimum_sinr_db'],
                minimum_power=new['minimum_power']-previous['service']['minimum_power'])
    report = dict(start=change, stages=stages, selected_difference=gain)
    put(folder/'comparison.json', report)
    return report


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('task', choices=['start', 'contrast', *STEPS, 'report', 'compare', 'all'])
    cli.add_argument('directory', type=Path, help='new folder for start or all, existing folder otherwise')
    inputs = cli.add_mutually_exclusive_group()
    inputs.add_argument('--strict', type=Path, help='strict/mis-sensing solver directory')
    inputs.add_argument('--from-witness', type=Path, help='explicitly reuse the initial Python SINR phases')
    cli.add_argument('--archive', type=Path, help='older selections.json, compare only')
    args = cli.parse_args()
    if (args.from_witness or args.strict) and args.task not in ('start', 'all'):
        cli.error('initialization options apply only to start or all')
    if args.archive and args.task != 'compare':
        cli.error('--archive is restricted to compare')
    folder = args.directory
    steps = ('start', 'contrast', *STEPS, 'report') if args.task == 'all' else (args.task,)
    for name in steps:
        if name == 'start':
            result = start(folder, args.strict or STRICT, args.from_witness)
        elif name == 'contrast':
            result = contrast_stage(folder)
        elif name == 'report':
            result = report(folder)
        elif name == 'compare':
            reference = args.archive or MIS.parents[1]/'strict'/'validation'/SUBDIR/'selections.json'
            result = compare(folder, reference)
        else:
            result = stage(folder, name)
        print(name, json.dumps(result, default=scalar, allow_nan=False), flush=True)


if __name__ == '__main__':
    main()
