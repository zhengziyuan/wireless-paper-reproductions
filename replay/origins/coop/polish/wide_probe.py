"""One independent Figure 6 diagnostic at 45 subsurfaces per terminal."""
from pathlib import Path
import argparse
import json

from search import (PROTOCOL, STEPS, COLUMNS, channels, need, designs, banks,
                    solve_one, recover, refine, probes, label)


def example(cap=STEPS):
    [cfg] = [p for f, x, p in designs() if f == 6 and x == 45]
    index = banks()['multi'][cfg]
    need(index == 54 and cfg.cells == 45 and cfg.limit == .06, 'wide aperture')
    # Generate all primary policies from geometry and three initial phases.
    primary = solve_one(cfg, index, 'sphere')
    name = 'AP-AO'
    src = primary['methods'][name]
    p = recover(channels(cfg, 'sphere')[0][0], name, src)
    ctrl = src['control']
    need(abs(p.block_norm()-ctrl['endpoint_phase_gradient']) < 1.e-7,
         'final power refresh changed own-user gradient')
    best, path = refine(p, cap)
    return dict(protocol=PROTOCOL, figure=6, case=label(index), method=name, cap=cap,
                settings=cfg.fields(), columns=COLUMNS, paths={'own':path}, selected='own',
                probes=dict(primary=probes(p), selected=probes(best)),
                selected_gradient=best.grad.tolist(),
                ao=dict(winner=ctrl['winner'], outer=ctrl['outer'], relative=ctrl['relative'],
                        block_residual=ctrl['residual'], after_refresh=ctrl['endpoint_phase_gradient']))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', type=Path, required=True, help='new JSON file')
    cli.add_argument('--cap', type=int, default=STEPS)
    args = cli.parse_args()
    need(1 <= args.cap <= 400, 'step cap')
    result = example(args.cap)
    with args.out.open('x',encoding='utf-8',newline='\n') as f:
        json.dump(result,f,allow_nan=False,separators=(',', ':'))
        f.write('\n')
    for key in ('start','end'):
        row = result['paths']['own'][key]
        print(result['case'],key,row['value'],row['ap_max_block'])
