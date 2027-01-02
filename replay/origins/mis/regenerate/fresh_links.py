"""Rebuild communication figures from dimensions and two independent solvers.

Run 'python', then generate the second phase bank with fresh_links_native
in MATLAB. Run 'figures' to verify both banks and draw the new curves.
"""
import argparse
from math import prod
from pathlib import Path
import sys
import json

SRC=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(SRC),str(SRC/'independent')]
import comm_grid as grid
from aperture import need,read
from main_communication import axes,validate,validate_native
import main_link_figures
import mis_upper
import certify_static
import two_rays
from transitions import save,emit,continued


def groups(small=False):
    # Enumerate both orientations using dimensions only. Order is immaterial
    # for the physical selection. Keep the old order for the deterministic seeds.
    rows=[]
    for f,_,m,n,k,_ in axes(legacy=True):
        if small and f>8:break
        rows.append(dict(figure=f,first=m,second=n,K=k,SMS_elements=prod(m)+prod(n)))
    order=grid.ordering(rows)
    del order['extra']
    parts={k:v for k,v in order.items()if v}
    need(sum(map(len,parts.values()))==(6 if small else 859),'independent layout list')
    return parts


def describe(small):
    return dict(study='links',patterns_only=small,keys=groups(small),starts=grid.TOTAL,
                top=grid.TOP,screen=grid.STEPS,steps=grid.CAP)


def windows(plan):
    return [(group, first, keys[first:first+6])
            for group, keys in plan['keys'].items() for first in range(0,len(keys),6)]


def check_python(rows, codes, fixed, stationary):
    need(list(rows)==codes,'complete batch')
    for k,v in rows.items():
        need(k==grid.key(v['first'],v['second'],v['users']) and
             v['screening']['count']==grid.TOTAL,'correct channel and budget')
        validate(v)
        if stationary:
            fixed[k]=v
        else:
            need(v['score']>=fixed[grid.fixed_id(k)]['score']-1.e-8,'embedded baseline')


def solve(folder,small=False,resume=False,batches=None):
    plan=describe(small)
    items=windows(plan)
    first,stop=(0,len(items)) if batches is None else batches
    need(0<=first<stop<=len(items),'zero-based batch range with exclusive stop')
    if resume:
        need(read(folder/'plan.json')==plan,'resume only identical input')
    else:
        need(first==0,'start at zero or supply --resume with the fresh plan and fixed controls')
        folder.mkdir(parents=True)
        save(folder/'plan.json',plan)
    fixed={}
    for j,(group,start,codes) in enumerate(items[:stop]):
        stationary=group=='fixed'
        if j<first and not stationary:
            continue
        path=folder/'communications'/f'{group}-{start:03d}.json'
        stored=j<first or (resume and path.is_file())
        if stored:
            rows=read(path)
        else:
            rows={}
            for k in codes:
                base=None if stationary else fixed[grid.fixed_id(k)]
                rows[k]=grid.design(k,base)
        check_python(rows,codes,fixed,stationary)
        if not stored:
            save(path,rows)
            print(group,start,len(plan['keys'][group]),flush=True)
    return plan


def native(folder,plan):
    """Translate MATLAB cell arrays to files indexed by the physical keys."""
    metric={}
    for group,codes in plan['keys'].items():
        for first in range(0,len(codes),6):
            name=f'{group}-{first:03d}.json'
            portion=read(folder/'exchange'/name)
            data=portion['rows']
            need(portion['first']==first and portion['group']==group and
                 [v['code']for v in data]==codes[first:first+6],'native coverage')
            for v in data:
                need(grid.key(v['first'],v['second'],v['users'])==v['code'],'native geometry')
                validate(v)
                need(v['screening']['count']==6000,'native phase starts')
            required={v['code']:v for v in data if not v['certificate']['passed']}
            improved=portion['updated']
            need([v['code'] for v in improved]==list(required),'independent follow-up set')
            for v in improved:
                origin=required[v['code']]
                validate_native(v['code'],origin,v,validate(origin))
                metric[v['code']]=v
            save(folder/'independent/states'/name,{v['code']:v for v in data})
    save(folder/'independent/metric/cases.json',metric)


def certificates(folder):
    fixed=grid.load('fixed',folder/'communications')
    weights={}
    prices={}
    for code,v in fixed.items():
        witness=mis_upper.search(v['first'],v['users'])
        mis_upper.audit(v,witness)
        weights[code]=dict(code=code,**witness)
        prices[code]=certify_static.optimize(code)
        certify_static.verify(code,prices[code],weights[code])
    save(folder/'independent/fixed-bounds.json',weights)
    save(folder/'diagonal-prices.json',prices)
    save(folder/'two-rays.json',two_rays.global_optima())


def figures(folder):
    plan=read(folder/'plan.json')
    small=plan['patterns_only']
    need(isinstance(small,bool) and plan==describe(small),'input plan')
    count=sum(map(len,plan['keys'].values()))
    native(folder,plan)
    continued('comm',folder,count,80)
    certificates(folder)
    out=main_link_figures.make(folder,patterns_only=small)
    emit(folder/'figures',out)
    return out


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('stage',choices=['python','figures'])
    cli.add_argument('directory',type=Path)
    cli.add_argument('--patterns-only',action='store_true')
    cli.add_argument('--resume',action='store_true')
    cli.add_argument('--batches',type=int,nargs=2,metavar=('FIRST','STOP'),
                     help='zero based, exclusive stop, six layouts per full batch')
    a=cli.parse_args()
    if a.stage=='python':
        solve(a.directory,a.patterns_only,a.resume,a.batches)
    else:
        if a.patterns_only or a.resume or a.batches:cli.error('selection options belong to the python stage')
        print(*figures(a.directory))


if __name__=='__main__':main()
