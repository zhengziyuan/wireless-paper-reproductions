"""Public entry points for fresh designs and their checks. No manuscript data."""
from collections import Counter
import json

from chain import M, P, RANGES, S, T, W, need, save


def outputs(folder, products):
    for label, body in products.items():
        save(folder/label, body)


def progress(tag, i):
    if i and i % 12 == 0:
        print(tag, i, flush=True)


def wave(tree):
    """Re-solve the tangent-wave orbital control, storing actual commands."""
    from wave_solve import codes, solve_one
    from wave_report import artifacts
    from price_path import Prices
    from solve_exact import store

    directory = tree/W
    log = Prices()
    states = []
    with log.installed():
        for group, number, cfg in codes():
            log.case = group[0].upper()+f'{number:03d}'
            states.append(solve_one(cfg, number, 'sphere'))
            progress('wave', len(states))
    need(len(states) == 216 and log.steps == log.positive+len(log.skips)
         and all(r['stop'] > r['step'] for r in log.skips), 'wave coverage and guarded LP')
    store(directory/'sphere', states)
    report = artifacts(directory, 'sphere')
    outputs(directory, {'curves.csv': report['curves'], **report['plots'],
                        'audit.json': report['audit'], 'lp.json': log.stats()})
    need(report['audit']['rows'] == 1360 and len(report['plots']) == 11, 'propagation products')
    return dict(settings=len(states), rows=1360, plots=11, lp_zero=len(log.skips),
                replay=max(v['max_dense_error'] for v in report['audit']['groups'].values()))


def finite(tree):
    """Independently generate both the three-start bank and first MR refresh."""
    from solve_exact import search, store
    from exact_tables import products, read_all
    from checkpoint import run
    from transfer import load
    from score import check_first

    rows = []
    for r in search(0, 216):
        rows.append(r)
        progress('finite', len(rows))
    store(tree/S, rows)
    pages = products(read_all(tree/S))
    outputs(tree/S, pages)
    stats = json.loads(pages['audit.json'])
    first = tree/P/'first'
    store(first, list(run(0, 216)))
    refresh = check_first(load(first), load(tree/S))
    return dict(settings=len(rows), starts=stats['starts'], missing_stops=stats['missed_starts'],
                replay=stats['largest_error'], price_steps=stats['price_steps'],
                independent_refreshes=len(refresh))


def contrast(tree):
    """Rebuild only the finite-link controls used by differences.compute.

    This is the sphere branch of wave_compare.held_tests. The earlier signed,
    scalar and compensated controls play no role in the orbital comparison.
    """
    import orbit_power
    import differences
    from wave_report import records, case, table
    from wave_compare import channels, decode, independent, path_id, finite, gap, held, full

    root = tree/W
    designs, _ = records(root, 'sphere')
    corrections = {}
    links = []
    for cfg, row in designs.items():
        path = path_id(cfg)
        if path not in corrections:
            corrections[path] = finite(cfg)[0]
        legs = channels(cfg, 'sphere')[0]
        for method in row['methods']:
            state, a, b, coeff = decode(row, legs, method)
            beam = independent(state, a, b, coeff, method)[-1]
            args = (state, 'TTS' in method, coeff, beam)
            nominal = held(*args)
            need(gap(nominal, full(*args)) < 1.e-6, 'held terminal field')
            exact = full(*args, corrections[path])
            links.append(dict(case=case(cfg, row), method=method, path=path,
                              nominal=nominal['minimum'], nominal_raw=nominal['raw'],
                              nominal_rate=nominal['sum_rate'], **exact))
    need(len(links) == 1152 and len(corrections) == 13, 'orbital transfer')
    save(root/'long-links.csv', table(links))
    adjusted, watts, _ = orbit_power.results(root)
    save(root/'orbit.csv', table(adjusted))
    save(root/'orbit-weights.csv', table(watts))
    # Reconstruct from the written powers, not only in-memory optimizer results.
    refreshed, _, _ = orbit_power.results(root, verify=True)
    outputs(tree/S, differences.compute(tree/S, root))
    return dict(held=len(links), refitted=len(adjusted), paired_architecture_rows=384,
                unclosed=sum(not r['certified'] for r in adjusted),
                replay=max(r['dense_error'] for r in refreshed))


def pass_range(tree, tag):
    from transfer import run, bank, groups
    from solve_exact import store

    start, stop = RANGES[tag]
    kind = tag.split('-')[0]
    cfg = bank()
    expected = list(cfg)[start:stop]
    rows = []
    for index, row in enumerate(run(kind, range(start, stop), tree/P), start):
        rows.append(row)
        need(row['stage'] == kind and row['key'] == expected[index-start], 'phase-pass order')
        progress(tag, len(rows))
    need(len(rows) == stop-start, 'complete stage interval')
    store(tree/P/'joint' if kind == 'joint' else tree/P, rows)
    return dict(first=expected[0], last=expected[-1], settings=len(rows),
                offers=sum(len(z['screen']) for row in rows for z in row['offers'].values()),
                missed=sum(not r['methods'][m]['control']['balanced']
                           for r in rows for m in groups(cfg[r['key']])))


def menu_report(tree):
    """Check 3 source families, all offers and the winners after sharing."""
    import score
    from transfer import bank, load, input_rows
    from final_angles import variant_menu

    source = input_rows('pool', tree/P)
    final = load(tree/P)
    dense = score.check_tuples({**{k: source[k] for k in ('first', 'joint')}, 'pool': final}, bank())
    need({k: v['records'] for k, v in dense.items()} == {'first': 336, 'joint': 552, 'pool': 1152},
         'replayed commands')
    calls = sum(len(x['power']) for r in source['finite'].values() for x in r['history'].values())
    # The original reporting function verifies a historical step count in
    # audit.older. The stopping rule itself need not use that number of steps.
    standard = calls == 4383
    files = score.products(tree/P, physical=False) if standard else variant_menu(source, final)
    stats = json.loads(files['audit.json'])
    need((stats['first_screen'], stats['repriced']) == (35616, 49260), 'all prices')
    outputs(tree/P, files)
    return dict(first=stats['first_screen'], second=stats['repriced'], menus=552, power_steps=calls,
                same_step_count=standard, independent=dense, maximum_menu_gap=stats['fixed_gap'])


def matched_search(tree, tag):
    import matched

    first, stop = RANGES[tag]
    count = 0
    for group in matched.run(first, stop, tree/P):
        i = group['id']
        need(i == first+count and len(group['points']) == 24, 'matched key order')
        save(tree/M/f'family-{i:02d}.json', group)
        count += 1
        print('matched', i, flush=True)
    need(count == stop-first, 'complete families')
    return dict(families=count, designs=count*24, offers_first=count*24*60, offers_second=count*24*84)


def pairs(tree):
    import matched_report
    import terminal_angles
    import pair_report

    # Only at this point do the larger-menu scores enter a side-by-side table.
    products = matched_report.products(tree/M)
    outputs(tree/M, products)
    cfgs, _, roles = terminal_angles.selected(tree/M)
    packet = terminal_angles.refine(cfgs, roles)
    save(tree/T/'updates.json', packet)
    pages = pair_report.products(tree/M, tree/T, lineage=True)
    outputs(tree/T, pages)
    return dict(roles=len(roles), paired=192, updated=len(packet['updates']),
                initial_stops=json.loads(products['assessment.json'])['final_pass'],
                terminal_stops=len(roles), curves=384, plots_per_pass=2)


def prices(tree, tag):
    import certificates
    dest = tree/P/'prices'
    if tag == 'prices':
        summary = certificates.collect(dest)
        save(dest/'summary.json', summary)
        return summary
    start, stop = RANGES[tag]
    packet = certificates.record(start, stop, tree/P)
    need(packet['first'] == start and packet['stop'] == stop, 'full pricing interval')
    save(dest/f'settings-{start:03d}-{stop-1:03d}.csv', packet.pop('records'))
    return packet


def smoke(tree):
    """A complete channel class with no other resource settings in this grid."""
    import score
    import transfer as tr
    import checkpoint
    import solve_exact
    import verify_exact
    import close_angles
    import wave_solve

    cfgs = tr.bank()
    counts = Counter(tr.same(c) for c in cfgs.values())
    key = next(k for k, c in cfgs.items() if not c.single and counts[tr.same(c)] == 1)
    cfg = cfgs[key]
    index = list(cfgs).index(key)
    opts = {key: cfg}
    with tr.Prices().installed() as guard:
        guard.case = key
        main = wave_solve.solve_one(cfg, int(key[1:]), 'sphere')
    dense = solve_exact.solve_case(index)
    checks, starts = verify_exact.check_row(dense, cfg, dense['id'])
    first = checkpoint.recover(key, cfg)
    source = {'finite': {key: dense}, 'main': {key: main}, 'first': {key: first}}
    local = tr.priced(key, opts, source, 'joint')
    source['joint'] = {key: local}
    res = tr.priced(key, opts, source, 'pool')
    tests = score.check_tuples({'first': {key: first}, 'joint': {key: local},
                                'pool': {key: res}}, opts)
    ch = tr.channels(cfg)[0]
    pending = [(key, m) for m in tr.groups(cfg)
               if not close_angles.recover(ch, m, res['methods'][m]).balanced()]
    updates = [close_angles.run(i, opts, {key: res}, pending) for i in range(len(pending))]
    need(all(u['closed'] for u in updates) and len(checks) == 8 and len(starts) == 9
         and len(res['offers'][tr.AP]['screen']) == 11, 'one complete class')
    save(tree/'smoke.json', dict(key=key, local=local, pool=res, updates=updates))
    return dict(case=key, starts=len(starts), dense_tests=tests, updated=len(updates))


def execute(tag, tree):
    if tag == 'wave':
        return wave(tree)
    if tag == 'finite':
        return finite(tree)
    if tag == 'contrast':
        return contrast(tree)
    if tag.startswith(('joint-', 'pool-')):
        return pass_range(tree, tag)
    if tag == 'menus':
        return menu_report(tree)
    if tag == 'finish':
        from final_angles import generate
        return generate(tree)
    if tag.startswith('matched-'):
        return matched_search(tree, tag)
    if tag == 'pairs':
        return pairs(tree)
    if tag.startswith('prices'):
        return prices(tree, tag)
    if tag == 'smoke':
        return smoke(tree)
    from bounds import experiment
    return experiment(tag, tree)
