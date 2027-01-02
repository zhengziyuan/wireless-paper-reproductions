"""Optional all-phase price searches, physical checks and discrete witnesses."""
import json
from pathlib import Path

from chain import B, G, RANGES, need, save


def adaptive(tree):
    import assess
    import envelope
    import price_chart
    import resource
    import propose
    import certify

    need(Path(resource.__file__).resolve() == tree/G/'resource.py',
         'use a clean interpreter for the local resource-price optimizer')
    # The check is intentionally strict. This part requires the archived
    # protocol sizes, not the archived solutions, and equal AP roles.
    root = tree/G
    cfgs, policies = envelope.material()
    for label in ('multi', 'single'):
        rows = [envelope.solve(key, cfg, policies[key]) for key, cfg in cfgs.items()
                if bool(cfg.single) == (label == 'single')]
        save(root/(label+'.json'), json.dumps(rows, separators=(',', ':'), allow_nan=False)+'\n')
    review = assess.products(root)
    for name, body in review.items():
        save(root/name, body)
    save(root/'price-ratio.svg', price_chart.plot(root/'pairs.csv'))
    witness = root/'interval/witnesses'
    propose.save(propose.build(root), witness)
    text, stats = certify.check(certify.read(witness))
    save(root/'interval/separation.csv', text)
    report = json.loads(review['summary.json'])
    return dict(prices=report['checks'], streams=report['stream_tests'], integer=stats)


def mr_prices(tree, stage):
    import price_search as ps

    left, right = RANGES[stage]
    dest = tree/B/'certificates'
    dest.mkdir(parents=True, exist_ok=False)
    grid, _, labels = ps.source(False)
    need(len(labels) == 336, 'MR price inventory')
    leaves = 0
    for i in range(left, right, ps.PACK):
        batch = [ps.solve(j, grid, labels) for j in range(i, min(right, i+ps.PACK))]
        ps.save(dest, batch)
        leaves += sum(len(r['leaves']) for r in batch)
        print('MR price', batch[-1]['id'], flush=True)
    return dict(settings=right-left, leaves=leaves)


def mr_extra(tree):
    import refine

    dest = tree/B/'refinements'
    dest.mkdir(parents=True, exist_ok=False)
    grid, _, _ = refine.source(False)
    keys = refine.labels()
    need(len(set(keys)) == len(keys) == 120, 'MR pairs')
    for i in range(0, len(keys), 8):
        refine.write(dest, [refine.generate(grid[k], k) for k in keys[i:i+8]])
        print('MR alternative', i+8, flush=True)
    return dict(settings=len(keys))


def mr_tables(tree):
    import chart
    import compare
    import gain_figure
    import verify_bound as vb
    import verify_refined as vr

    root = tree/B
    prices = vb.read(root/'certificates')
    need(set(prices) == set(range(336)), 'complete MR prices')
    raw = vb.tables(vb.review(prices, range(336)))
    for name, rows in raw.items():
        save(root/name, vb.encode(rows))
    keys = vr.labels()
    packets = vr.packets(root/'refinements')
    need(set(keys) == packets.keys(), 'all additional candidates')
    updated = vr.build(packets, keys, root)
    need([len(v) for v in updated.values()] == [120, 96, 96], 'MR comparison sizes')
    for name, rows in updated.items():
        save(root/name, vr.encode(rows))
    for source, name, create, test in [
            ('refined.csv', 'architecture-bounds.svg', chart.chart, chart.check),
            ('signs.csv', 'sign-gains.svg', gain_figure.figure, gain_figure.check)]:
        values = chart.read(source, root)
        text = create(values)
        save(root/name, text)
        test((root/name).read_text(encoding='utf8'), values)
    save(root/'comparison.json', compare.summary(root))
    return dict(proofs=len(prices), refinements=len(packets), pairs=96, plots=2)


def mr_integer(tree):
    import suggest
    import verify_mr

    root = tree/B
    target = root/'interval/witnesses'
    suggest.generate(target, root/'refinements')
    table, stats = verify_mr.check(target)
    save(root/'interval/separation.csv', table)
    return stats


def experiment(tag, tree):
    if tag == 'ap':
        return adaptive(tree)
    if tag in ('mr-a', 'mr-b'):
        return mr_prices(tree, tag)
    if tag == 'mr-extra':
        return mr_extra(tree)
    if tag == 'mr':
        return mr_tables(tree)
    need(tag == 'mr-integer', 'unknown experiment')
    return mr_integer(tree)
