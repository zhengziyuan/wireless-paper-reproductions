"""Original vector figures using released simulation and v2 coordinate tables."""
import argparse
from pathlib import Path
import json
import numpy as np

from channels import need
from drawing import Chart,nice,panel,TEAL,SLATE
from plan import layout,GROUPS,STANDARD,SWEEP
from comparison import HERE,REFERENCE,METRICS

LABELS = ('Rot + rot','Rot + fixed','Rot + none','Fixed + rot','Fixed + fixed','Fixed + none')
ANGULAR = ('BS, RIS 90°','BS, RIS 45°','BS, RIS 0°','BS, no RIS','RIS, BS 45°','RIS, BS 0°')
METRIC = ('Weighted utility','Sum rate (bit/s/Hz)','Beampattern NMSE')
TITLES = {
    'power0':('Transmit power (dBm)','2 × 2 BS   ·   6 × 6 RIS   ·   2 users   ·   b = 0   ·   ρ = 10'),
    'power2':('Transmit power (dBm)','2 × 2 BS   ·   6 × 6 RIS   ·   2 users   ·   b = 2   ·   ρ = 10'),
    'array':('Number of BS antennas','Linear BS   ·   6 × 6 RIS   ·   3 users   ·   30 dBm   ·   b = 0   ·   ρ = 10'),
    'users':('Number of users','2 × 4 BS   ·   6 × 6 RIS   ·   30 dBm   ·   b = 2   ·   ρ = 10'),
    'range':('Rotation limit (degrees)','2 × 2 BS   ·   6 × 6 RIS   ·   2 users   ·   30 dBm   ·   b = 2   ·   ρ = 10'),
    'weights':('Beampattern NMSE','2 × 2 BS   ·   6 × 6 RIS   ·   2 users   ·   30 dBm   ·   b = 2   ·   Variable ρ')}


def drawn(items,names,group,coordinate,scheme,j,mode,stats):
    if mode=='rear':
        group = 'rear-' + ('power' if group=='power0' else 'array')
        mode = 'joint'
    i = names[group,coordinate,scheme]
    return stats['means'][mode][i][j]


def curves(group,grid,j,mode,stats,raw):
    items,names = layout()
    trade = group=='weights'
    order = tuple(raw['order'])
    if trade:
        need(order==('Rot+Rot','Rot+Fix','Fix+Rot','Fix+Fix'),'trade legend')
    out = []
    for i,name in enumerate(order):
        if mode=='paper':
            xx,yy = raw['series'][name]['x'],raw['series'][name]['y']
        else:
            xx = list(grid)
            yy = [drawn(items,names,group,x,name,1 if trade else j,mode,stats)for x in grid]
            if trade:
                xx = [drawn(items,names,group,x,name,2,mode,stats)for x in grid]
        out.append((i,xx,yy))
    return out


def plot(group,number,j,stats,source,compare='paper'):
    raw = source['figures'][str(number)]
    trade = group=='weights'
    grid = list(GROUPS[group][1])
    xlabel,subtitle = TITLES[group]
    title = f'Fig. {number}   /   '+('Rate–sensing trade-off' if trade else METRIC[j])
    modes = {'paper':('paper','joint'),'reuse':('joint','reuse'),'rear':('rear','joint')}[compare]
    labels = {'paper':'v2 curve readings','joint':'Corrected solver, independent runs',
              'reuse':'After sharing feasible designs','rear':'Earlier two-sided gain with corrected solver'}
    lines = [curves(group,grid,j,mode,stats,raw) for mode in modes]
    ys = [y for data in lines for _,u,v in data for y in v]
    yy = nice(ys)
    if trade:
        xx = nice([x for data in lines for _,u,v in data for x in u],7)[::-1]
        title += '   ·   Sum rate (bit/s/Hz)'
    else:
        xx = grid
    doc = Chart(1160,563,title,subtitle)
    key = ANGULAR if group=='range'else LABELS
    if trade:
        key = ('Rot + rot','Rot + fixed','Fixed + rot','Fixed + fixed')
    doc.legend(key)
    for i,(tag,values) in enumerate(zip(modes,lines)):
        panel(doc,80+i*568,188,469,267,labels[tag],xx,yy,values,xlabel,trade)
    if compare=='paper':
        note = 'Each new point averages 100 channels. Labels give BS then RIS, with fixed denoting the physical pose.'
        if trade:
            note = 'The v2 paths have 18, 22, 29 and 37 markers. New paths use 37 weights each. The horizontal axis decreases to the right.'
        if group=='range':
            note = 'The first array sweeps the horizontal axis. The other array has the indicated limit or is absent.'
    elif compare=='reuse':
        note = 'The right panel retains the best feasible candidate for each channel and weight. This extra step uses only simulated states.'
    else:
        note = 'Both panels use the same random inputs. The right panel enforces the visible half-space in Eq. 11.'
    doc.label(32,542,note,14,SLATE)
    return doc.end()


def gallery(info,refs):
    for g,(figs,grid) in GROUPS.items():
        if not figs:
            continue
        for j,number in enumerate(figs):
            for tag in ('paper','reuse','rear'):
                if tag=='rear'and g not in ('array','power0'):
                    continue
                yield f'{tag}-{number:02d}.svg',plot(g,number,j,info,refs,tag)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path)
    args = p.parse_args()
    stats = json.loads((HERE/'statistics.json').read_bytes())
    refs = json.loads(REFERENCE.read_bytes())
    if args.output:
        args.output.mkdir(exist_ok=True,parents=True)
    for name,chart in gallery(stats,refs):
        if args.output:
            with (args.output/name).open('x',encoding='utf8',newline='\n')as f:
                f.write(chart)
        else:
            need((HERE/'charts'/name).read_text('utf8')==chart,'chart '+name)
    print('Checked or exported 38 ISAC panels')


if __name__=='__main__':
    main()
