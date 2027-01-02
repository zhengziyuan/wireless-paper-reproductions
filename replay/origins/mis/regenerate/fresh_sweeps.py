"""Regenerate Figures 7–16 of the sensing paper in a new directory.

The only catalogue inputs are the two geometry lists and the figure indices.
No recorded SINR, shift, phase, seed ranking or waveform is an input.
"""
from pathlib import Path
import argparse
import sys
import math
import numpy as np

SRC=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(SRC))
from aperture import SENSE,read,need
from transitions import save,emit,continued
from sense_grid import experiment,cases,KINDS,COUNT
from main_sensing import index
from main_echo_figures import make
import power_design as power
import bottleneck
import independent_ris as ris


def plan(root=SENSE):
    slots=index(root)
    points=cases(root)
    need(set(i for f,j,i in slots if f>=7)==set(range(92)),'published axes')
    return dict(study='echo',count=COUNT,points=points)


def solve(folder,first,last,root=SENSE):
    need(0<=first<last<=150,'zero-based half-open case numbers')
    setup=plan(root)
    if folder.exists():
        need(read(folder/'plan.json')==setup,'geometry or budget changed')
    else:
        folder.mkdir(parents=True)
        save(folder/'plan.json',setup)
    for i in range(first,last):
        scene=setup['points'][i]
        base=folder/'echo'/f'cases-{i:03d}.json'
        warm=folder/'matching'/f'assigned-{i:03d}.json'
        if not base.exists():
            save(base,[dict(index=i,**experiment(scene))])
        if not warm.exists():
            q=bottleneck.experiment(scene)
            bottleneck.validate(scene,q)
            save(warm,[dict(index=i,**q)])
        for f in (base,warm):
            q,=read(f)
            need(q['index']==i and q['scene']==scene and set(q['designs'])==set(KINDS),
                 'placement and geometry')
        print('Completed case',i,flush=True)


def restore_native(folder,root=SENSE):
    """Normalize MATLAB's scalar representation for the one-target controls."""
    setup=plan(root)
    need(read(folder/'plan.json')==setup,'sweep plan')
    for i,s in enumerate(setup['points']):
        q=read(folder/'exchange'/f'echo-{i:03d}.json')
        need(q['index']==i and q['scene']==s and q['max_steps']==1350 and
             q['n_starts']==COUNT and set(q['designs'])==set(KINDS),'native experiment')
        for d in q['designs'].values():
            z=d['solution']
            v=np.atleast_1d(z['per_target'])
            need(len(v)==s['Kphi']*s['Ktheta'] and abs(min(v)-z['worst'])<1.e-7,
                 'per-target data')
            z['per_target']=v.tolist()
        save(folder/'native'/f'cases-{i:03d}.json',[q])


def comparators(folder,root=SENSE):
    for lab,prefix in [('archive','ris'),('single_PRI','pulse')]:
        r=ris.grid(root,incidence=1,ref=KINDS[lab])
        need(len(ris.verify(r,root,KINDS[lab]))==36,'two full RIS panels')
        save(folder/(prefix+'-records.json'),r)


def join(folder,root=SENSE):
    """Solve all common-geometry groups in increasing power, preserving controls."""
    restore_native(folder,root)
    return finish(folder,root)


def finish(folder,root=SENSE):
    continued('echo',folder,150,40,inputs=root)
    points=cases(root)
    total=len(power.groups(points))
    # Each group includes all tested powers, including version-specific cases.
    for j in range(0,total,6):
        last=min(total,j+6)
        packet=power.run(j,last,root,folder,timeout=math.inf)
        need(packet['stop']==last and packet['total']==total,'power sequence')
        save(folder/'power'/f'cases-{j:03d}.json',packet['rows'])
        print('Power groups',last,'/',total,flush=True)
    comparators(folder,root)
    return draw(folder,root)


def draw(folder,root=SENSE):
    files,table,summary=make('sweeps',root,folder)
    need(len(files)==20,'two files per panel')
    emit(folder/'figures',files)
    emit(folder,{'power-summary.csv':table})
    save(folder/'power-statistics.json',summary)
    return summary


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('stage',choices=['python','figures'])
    cli.add_argument('directory',type=Path)
    cli.add_argument('--first',type=int,default=0)
    cli.add_argument('--last',type=int,default=150)
    args=cli.parse_args()
    if args.stage=='python':
        solve(args.directory,args.first,args.last)
    else:
        if (args.first,args.last)!=(0,150):cli.error('finish a complete parameter sweep')
        print(join(args.directory))


if __name__=='__main__':main()
