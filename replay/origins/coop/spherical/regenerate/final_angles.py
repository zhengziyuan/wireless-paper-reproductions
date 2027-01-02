"""Allow a fresh run to have its own list of missed local stopping tests."""
from collections import Counter
import json
import math

from chain import P, F, save, need


def panels(cfgs, previous, final, polished):
    import score
    data = score.series({cfg: final[k] for k, cfg in cfgs.items()})
    for v in data:
        sinr = [v[f'sinr_{i}'] for i in range(1, 7)]
        rate = math.fsum(math.log2(1.+x) for x in sinr)
        need(abs(v['minimum']-min(sinr)) < 1.e-8 and abs(v['sum_rate']-rate) < 1.e-8,
             'six receivers at one command')
        need(abs(v['value']-(rate if v['figure'] == 12 else min(sinr))) < 1.e-8,
             'displayed quantity')
    out = {'curves.csv': score.table([dict(r, scheme=score.name(r['scheme'])) for r in data]),
           'architecture.csv': score.table(score.assess_arch(cfgs, previous, final))}
    for fig in range(2, 13):
        page = score.chart(fig, data)
        if polished:
            page = page.replace('JOINT PHASE SEARCH', 'FINAL PHASE CHECK')
            page = page.replace('Joint uses a common command set and refits power for every budget.',
                                'Joint refines the selected phases at the operating point.')
        out[f'figure-{fig:02d}.svg'] = page
    return out


def variant_menu(source, final):
    """Preserve control and trial checks when the number of price steps changes."""
    import audit
    import score
    from transfer import AP, TOL, bank
    from angles import ANGLE_TOL, AO_TOL

    cfgs = bank()
    original = source['finite']
    starts = steps = 0
    for k, r in original.items():
        for name, h in r['history'].items():
            log = h['power']
            steps += len(log)
            need([v[1] for v in log if v[0] == -1] == (
                [0] if name == AP or cfgs[k].single else [0, 1]), 'direct and PA')
            need(all(-1.e-9 <= rec[3] <= TOL for rec in log), 'price steps')
            control = r['methods'][name]['control']
            for t in control['trials']:
                entries = [v for v in log if v[0] == t['seed']]
                ok = t['residual'] <= ANGLE_TOL and not t['failed']
                if name == AP:
                    here, prior = entries[-1][2], entries[-2][2]
                    relative = abs(here-prior)/max(1.e-8, prior)
                    need(abs(relative-t['relative']) < 1.e-12, 'relative AP stop')
                    ok = ok and relative < AO_TOL
                elif t['seed'] == control['winner']:
                    need(control['refresh'] == entries[0][2], 'MR refresh')
                need(ok == t['ok'], 'trial exit')
                starts += 1
    need(starts == 1656, 'trial count')
    marks = score.check_first(source['first'], original)
    paths, selected = score.joint_stats(cfgs, source, final)
    files = panels(cfgs, original, final, False)
    old, new = [audit.decreases(list(audit.compare(bank_, cfgs))) for bank_ in (original, final)]
    stats = dict(starts=starts, price_steps=steps, old=old, new=new,
                 first_screen=sum(v['candidates'] for v in paths),
                 repriced=sum(v['candidates'] for v in selected),
                 fixed_gap=max(v['set_gap'] for v in selected))
    files.update({'refresh.csv': score.table(marks), 'refinement.csv': score.table(paths),
                  'candidates.csv': score.table(selected),
                  'audit.json': json.dumps(stats, indent=2, allow_nan=False)+'\n'})
    return files


def actual_work(cfgs, bank):
    import close_angles as c
    pending = []
    count = 0
    for k, cfg in cfgs.items():
        ch = c.channels(cfg)[0]
        state = bank[k]
        need(state['stage'] == 'pool', 'incoming pool')
        for m in c.groups(cfg):
            point = c.recover(ch, m, state['methods'][m])
            count += 1
            if not point.balanced():
                pending.append((k, m))
    need(count == 552, 'complete pool')
    return pending


def related(work, cfgs):
    from close_angles import AP
    return 2*sum(name == AP and not cfgs[k].single for k, name in work)


def variant_finish(cfgs, source, work, data):
    """Use the same numerical gates, with coverage determined by the new run."""
    import close_angles as c
    import audit_finish as a
    from supply import ALPHA, TEST

    final = {k: dict(row, methods=dict(row['methods'])) for k, row in source.items()}
    roles = {r: i for i, r in enumerate(work)}
    changes, pa, limits = [], [], []
    for i, ((key, name), row) in enumerate(zip(work, data, strict=True)):
        expected = {name}
        if name == c.AP and not cfgs[key].single:
            expected.update(c.PA.values())
        need((row['index'], row['case'], row['method']) == (i, key, name) and row['closed']
             and set(row['methods']) == expected, 'all correction keys')
        for method, dst in row['methods'].items():
            src = source[key]['methods'][method]
            need(dst['certified'] and abs(dst['gap']) <= c.CLOSED, 'refined price')
            final[key]['methods'][method] = dst
            pair = a.paired(i, key, method, src, dst)
            if method != name:
                need('control' not in dst and 'angles' not in dst, 'PA must use selected AP')
                pa.append(pair)
                continue
            a.trace(row, src, dst)
            need(pair['change'] >= -c.ALLOWANCE*max(1., pair['before'])-1.e-13
                 and row['replay'] < 1.e-8, 'incremental trace')
            changes.append(pair)
    need(len(changes) == len(work) and len(pa) == related(work, cfgs), 'all associated controls')
    max_err = 0.
    margins = []
    tests = total = 0
    for k, cfg in cfgs.items():
        ch = c.channels(cfg)[0]
        new = final[k]['methods']
        max_err = max(max_err, c.check_metrics(cfg, new))
        for name in c.groups(cfg):
            point = c.recover(ch, name, new[name])
            post = c.differential_test(point)
            need(point.balanced() and post['maximum'] <= c.GRADIENT, 'final angle residual')
            tests += 1
            if (k, name) not in roles:
                continue
            rec = data[roles[k, name]]
            initial = c.recover(ch, name, source[k]['methods'][name])
            before = c.differential_test(initial)
            need(c.tight(point) and not initial.balanced(), 'correction origin')
            for label, values in [('before', before), ('after', post)]:
                need(max(abs(x-rec[label][field]) for field, x in values.items()) < 2.e-8,
                     'recorded derivative')
            if name == c.AP:
                limits.append(dict(case=k, joint0=a.fixed_beam_bounds(initial)[0],
                                   joint1=a.fixed_beam_bounds(point)[0]))
        raw, _ = c.fields(cfg, 'sphere')
        channels = [c.Channel(cfg, flag, raw) for flag in (False, True)]
        delta, _ = c.finite(cfg)
        for name, rec in new.items():
            reduced = dict(rec, coeff=ALPHA*c.np.asarray(rec['coeff']))
            x, upper, watts, gt = c.decode(reduced, new, name, cfg, channels, delta)
            w, g = float(cfg.power-max(watts)), float(cfg.limit-gt)
            ratio = x/c.np.asarray(rec['sinr'])
            low = float(min(x))
            need(min(w, g) > 0 and 0 < low <= upper and (upper-low)/max(1., upper) < 2.e-7
                 and min(ratio) >= ALPHA-1.e-9 and max(ratio) <= 1.+1.e-9, 'strict margin')
            total += 1
            if (k, name) in roles:
                old = max(s[4] for s in source[k]['offers'][name]['screen'])
                margins.append(dict(case=k, method=name, feasible=low, reserve_w=w, reserve_gt=g,
                                    clears=int(low-old > TEST*max(1., old))))
    need(total == 1152 and tests == 552 and len(margins) == len(work), 'full endpoint count')
    files = panels(cfgs, source, final, True)
    for label, rows in [('finish', changes), ('pa', pa), ('phase_bounds', limits),
                        ('comparisons', a.compare_budgets(cfgs, source, final)), ('supply', margins)]:
        if rows:
            files[label+'.csv'] = a.csv_text(rows)
    return files, dict(endpoints=total, stationary_tests=tests, replay=max_err,
                       above_menu=sum(r['clears'] for r in margins))


def generate(tree):
    import close_angles as c
    import audit_finish as a
    import curves_finish
    import supply

    cfgs, base = c.bank(), c.load(tree/P)
    work = actual_work(cfgs, base)
    split = Counter(m for _, m in work)
    same = split == {c.AP: 43, c.STAT: 5, c.FAST: 25} and related(work, cfgs) == 76
    output = tree/F
    folder = output/'states'
    folder.mkdir(parents=True, exist_ok=False)
    save(output/'pending.json', dict(items=work, counts=split, release_counts=same))
    data = []
    for begin in range(0, max(1, len(work)), 10):
        end = min(begin+10, len(work))
        fresh = [c.run(i, cfgs, base, work) for i in range(begin, end)]
        c.write(folder/(f'angles-{begin:03d}-{end-1:03d}.json' if fresh else 'angles-empty.json'),
                fresh)
        data.extend(fresh)
    unresolved = [[v['case'], v['method'], v['exit']] for v in data if not v['closed']]
    need(not unresolved, ('residual gate failed', unresolved))
    if same:
        # Original verifier and renderer, now pointed at newly solved pool states.
        stats, files, _ = a.verify(folder, full=True, archived=False)
        files.update(curves_finish.products(folder))
        proof, margins = supply.budgets(folder)
        files.update({'checks.json': stats, 'supply.csv': a.csv_text(margins), 'supply.json': proof})
        result = dict(endpoints=stats['count']['endpoints'],
                      stationary_tests=stats['count']['stationary_tests'],
                      replay=stats['maxima']['metric_error'], above_menu=proof['above_menu'])
    else:
        files, result = variant_finish(cfgs, base, work, data)
    for label, content in files.items():
        save(output/label, content)
    return dict(updated=len(work), counts=dict(split), related_pa=related(work, cfgs),
                release_counts=same, **result)
