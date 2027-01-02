"""Regenerate Figures 2, 3, 5 and 6 under both echo normalizations.

All phase vectors, shifts, optimization histories and ranks come from new
runs. The main Figure 4 has its own protected-peak experiment.
"""
import argparse
import math
from pathlib import Path
import sys
import numpy as np

SRC=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(SRC),str(SRC/'allstarts')]
from aperture import read,need,SENSE
from transitions import save,emit,continued
import ensemble as e
import trace_twin as twin
import main_echo_figures as figures
import echo_companions as detail
import refine_all as refine
import terminal
import selection


def plan(root=SENSE):
    scene=read(root/'settings.json')['points'][0]
    need(scene==figures.SCENE and e.BATCH==32 and e.STEPS==30,'nine-target acquisition')
    return dict(study='nine',scene=scene,starts=6000,blocks=188,paired=e.LAWS,**refine.PROTOCOL)


def check(directory,root,*,create=False):
    if create and not directory.exists():
        directory.mkdir(parents=True)
        save(directory/'plan.json',plan(root))
    setup=read(directory/'plan.json')
    need(setup==plan(root),'use one geometry and one work budget')
    return setup


def screen(directory,first,last,root=SENSE):
    """Compute pairs of 32 starts, or 16 starts for block 187."""
    need(0<=first<last<=188,'block range')
    check(directory,root,create=True)
    for j in range(first,last):
        a=j*32
        b=min(6000,a+32)
        path=directory/'ensemble'/f'batch-{a:04d}.json'
        if not path.is_file():
            packet=e.run(a,b,inner=8,root=root,timeout=math.inf)
            need(packet['end']==b,'30 full sweeps')
            save(path,packet['groups'])
        pair=read(path)
        need([z['law']for z in pair]==list(e.LAWS) and
             all((z['first'],z['stop'],z['inner'],z['outer'])==(a,b,8,30)for z in pair),
             'paired initializations')
        print('Screened block',j,'start IDs',a,'to',b-1,flush=True)


def leaders(directory,root=SENSE):
    """Record the short-run paths and continue all 188 pairs of leaders."""
    check(directory,root)
    paths=twin.replay(root,directory)
    save(directory/'paired-paths.json',paths)
    continued('ensemble',directory,188,refine.PROTOCOL['second'],inputs=root)
    raw,states=refine.packets(directory)
    need(len(raw)==len(states)==376,'all block winners')
    return [(q['law'],q['trial'])for q in paths]


def one_pair(j,scene,raw,cache):
    """Replay once for both the uniform continuation and the linear means."""
    groups=[];sums=[];mat=[]
    for n,law in enumerate(e.LAWS):
        record=raw[j,law]
        h=[]
        g,arr=refine.run_part(scene,record,cache[j,law],histories=h)
        trace,=h
        a,b=g['first'],g['stop']
        need(a==32*j and b==min(a+32,6000) and trace.shape==(b-a,30,8),
             'all accepted steps on this block')
        err=max(float(np.max(abs(trace.mean(axis=0)-record['average']))),g['replay_error'])
        need(err<1.e-8,'same block means')
        v=detail.linearize(trace)
        sums.append(dict(law=law,first=a,stop=b,max_error=err,sums=v.sum(axis=0).tolist()))
        groups.append(g)
        mat.append(np.column_stack((np.full(len(arr),n),arr)))
    return groups,sums,np.vstack(mat)


def follow(directory,first,last,root=SENSE,with_mat=False):
    """Continue a block interval, with every failed stop retained."""
    need(0<=first<last<=188,'block range')
    scene=check(directory,root)['scene']
    raw,cache=refine.packets(directory)
    need(len(raw)==len(cache)==376,'run leaders before follow')
    for j in range(first,last):
        stem=f'block-{j:03d}'
        result=directory/'allstarts/results'/(stem+'.json')
        linear=directory/'linear'/('linear-'+stem+'.json')
        output=directory/'mat'/(stem+'.mat')
        need(not any(f.exists()for f in (result,linear,output)),'choose an unprocessed interval')
        groups,sums,mat=one_pair(j,scene,raw,cache)
        save(result,groups)
        save(linear,sums)
        if with_mat:
            output.parent.mkdir(exist_ok=True)
            refine.export(output,mat)
        print('Continued block',j,'through trial',groups[0]['stop']-1,flush=True)


def repair(directory,root=SENSE):
    """Only the unresolved endpoints receive an additional solver pass."""
    check(directory,root)
    folder=directory/'allstarts'
    rows,winners,n,error=selection.combine(directory,root,folder)
    extra=terminal.run(0,188,root,folder)
    save(folder/'extra.json',extra)
    confirm=terminal.finish(directory,root,folder)
    for key,value in confirm.items():
        save(folder/(key+'.json'),value)
    save(folder/'winners.json',winners)
    stats={tag:selection.stats(values)for tag,values in rows.items()}
    save(folder/'screening.json',dict(**stats,examples=n,worst_error=error))
    chart,table=selection.plot(rows)
    emit(folder,{'distribution.svg':chart,'distribution.csv':table})
    return confirm['outcome']


def pictures(directory,root=SENSE):
    """Recompute the table entries from the retained physical designs."""
    check(directory,root)
    folder=directory/'allstarts'
    state=twin.verify(read(directory/'paired-paths.json'),root,directory)
    solved=terminal.finish(directory,root,folder)
    need(read(folder/'champions.json')==solved['champions'],'same selected states')
    out=figures.paths(state)
    for k,v in figures.maps(state,None).items():
        out[k.replace('echo-03','echo-03-screen')]=v
    out.update(figures.final_maps(solved['champions']))
    for n in (2,3):
        out.update(detail.gains(n,directory))
    curves=detail.revised(directory/'linear',root,directory)
    out.update(detail.linear_charts(curves,updated=True))
    need(len(out)==23,'all figures and tables for 2, 3, 5, 6')
    emit(directory/'figures',out)
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['screen','leaders','follow','repair','figures'])
    p.add_argument('directory',type=Path)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--last',type=int,default=188)
    p.add_argument('--mat',action='store_true',help='export all phases of the uniform pass')
    a=p.parse_args()
    if a.stage not in ('screen','follow') and (a.first,a.last)!=(0,188):
        p.error('only screen and follow allow subsets')
    if a.mat and a.stage!='follow':
        p.error('use --mat with follow')
    if a.stage=='screen': screen(a.directory,a.first,a.last)
    elif a.stage=='leaders': print(leaders(a.directory))
    elif a.stage=='follow': follow(a.directory,a.first,a.last,with_mat=a.mat)
    elif a.stage=='repair': print(repair(a.directory))
    else: print(*pictures(a.directory))


if __name__=='__main__':main()
