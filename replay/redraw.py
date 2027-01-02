"""Rebuild simulation figures and tables from released numerical evidence.

The default behavior compares the regenerated files without writing them.
Use --output PATH for a separate copy in a new folder. The published
charts are consulted only after the numeric and drawing functions return.
"""
import argparse
from graphics_guard import numerical_build
import csv
import hashlib
import io
import json
from math import isclose,isfinite
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'coverage'))
from gallery import SETS,ORDER,CN,HOT,COOP,ISAC,MA,COMM,SENSE,links
from scope import need


def rebuild(p):
    base=ROOT/'origins'/SETS[p][0]
    sys.path.insert(0,str(base))
    if p==MA:
        import curves,plots
        source=curves.make_curves()
        panels=plots.render(source=source)
        sys.path.insert(0,str(base/'fullgrid'))
        import fullgrid_report,fullgrid_plot
        data,_=fullgrid_report.report()
        pictures=fullgrid_plot.draw(data)
        return {**{'fullgrid/'+k+'.csv':v for k,v in data.items()},
                **{'fullgrid/'+k+'.svg':v for k,v in pictures.items()},
                **{'curves/'+name+'.csv':v for name,v in source.items()},
                **{'plots/'+name+'.svg':v for name,v in panels.items()}}
    if p==ISAC:
        from joint_figures import artifacts
        return {('charts/'if k.endswith('.svg')else '')+k:v for k,v in artifacts().items()}
    if p==COOP:
        from json import loads
        src=base/'propagation'
        sys.path.insert(0,str(src))
        from wave_report import artifacts
        sys.path.insert(0,str(base/'clock9'))
        from timing9 import products
        sys.path.insert(0,str(base/'polish-figures'))
        from draw import products as refined_comparison
        data=artifacts(src)
        times=products(loads((base/'clock9/clocks.json').read_bytes()))
        return {**{'propagation/'+k:v for k,v in data['plots'].items()},
                **{'polish-figures/'+k:v for k,v in refined_comparison().items()},
                'propagation/curves.csv':data['curves'],
                'clock9/clock-summary.csv':times['clock-summary.csv'],
                'clock9/figure-13.svg':times['figure-13.svg']}
    if p==HOT:
        from corrected_figures import make
        return {'figures/'+k:v for k,v in make().items()}
    if p==COMM:
        from main_link_figures import make
        return {'figures/'+k:v for k,v in make().items()}
    if p==SENSE:
        from main_echo_figures import make
        from echo_companions import collection
        a,_,_=make('maps')
        a.update(collection())
        b,extra,_=make('sweeps')
        sys.path.insert(0,str(base/'illumination'))
        import echo_tables,illumination_plots
        controls=echo_tables.build()
        pair=illumination_plots.render(tables=controls)
        return {**{'figures/'+k:v for k,v in {**a,**b}.items()},'power-summary.csv':extra,
                **{'illumination/'+k:v for k,v in controls.items()},
                **{'illumination/'+k:v for k,v in pair.items()if k.startswith('physical-')}}
    raise ValueError(p)


def numbers(p):
    first=7 if p==COMM else 3 if p==MA else 2
    return range(first,first+len(CN[p]))


def select(p,n):
    use=set(links(p,n)[:2])
    if p==COOP and n in (4,5):
        use.update(f'polish-figures/figure-{n:02d}.'+ext for ext in ('svg','csv'))
    if p==COMM and n==7:use.update(['figures/comm-07-axis.svg','figures/comm-07-axis.csv'])
    if p==SENSE:
        if n in (2,3):use.add(f'figures/echo-{n:02d}.svg')
        if n in (2,3,4):
            use.update([f'figures/echo-{n:02d}-gain.svg',f'figures/echo-{n:02d}-gain.csv'])
            if n<4:use.add(f'figures/echo-{n:02d}-gain-recovered.svg')
        if n in (5,6):
            for part in ('linear','replayed'):
                use.update(f'figures/echo-{n:02d}-{part}.'+ext for ext in ('svg','csv'))
        if n>=7:use.add('power-summary.csv')
        if n in (15,16):
            use.update(f'figures/echo-{n:02d}.'+ext for ext in ('svg','csv'))
            use.update('illumination/'+t+'.csv' for t in ('effect','plane-controls','plane-mis',
                        'sphere-controls','distances'))
    if p==MA:
        pic=links(p,n)[0]
        use.update(links(p,j)[1] for j in numbers(p)if links(p,j)[0]==pic)
    if p==HOT:
        if n in (4,8,9):use.add('figures/instant-pairs.csv')
        if n==10:use.add('figures/statistical-pairs.csv')
    return use


def check(name,data,path):
    original=path.read_bytes()
    if original==data:return True
    need(path.suffix=='.csv',f'unexpected difference in {name}')
    a,b=[csv.reader(io.StringIO(z.decode('utf8')))for z in (original,data)]
    need(next(a)==next(b),name+' header')
    for no,(left,right)in enumerate(zip(a,b,strict=True),start=2):
        for i,(x,y)in enumerate(zip(left,right,strict=True)):
            if x==y:continue
            # Count fields and labels must match, including their signs.
            if not any(k in (x+y).lower() for k in '.e'):
                raise ValueError((name,no,i,x,y))
            u,v=float(x),float(y)
            need(isfinite(u)and isfinite(v)and isclose(u,v,abs_tol=1.e-8,rel_tol=1.e-10),
                 f'{name} row {no} column {i+1}')
    return False


def one(p,n,dest,updates=False):
    if n is not None:need(n in numbers(p),'no such simulation figure in this paper')
    ids=list(numbers(p))if n is None else [n]
    names=sorted(set.union(*(select(p,i)for i in ids)))
    with numerical_build() as tried:
        result=rebuild(p)
        supplied=set()
        if updates:
            from refinements import expanded
            additions,supplied=expanded(p,ROOT/'origins'/SETS[p][0],n)
            need(not result.keys()&additions.keys(),'overlapping products')
            names=sorted(set(names)|set(additions))
            result.update(additions)
    records=[]
    for name in names:
        data=result[name].encode('utf8')
        ref=ROOT/'origins'/SETS[p][0]/name
        exact=check(name,data,ref)
        records.append(dict(path=name,bytes=len(data),identical=exact,sha256=hashlib.sha256(data).hexdigest()))
        if updates:
            records[-1]['source']='supplied table' if name in supplied else 'generated'
    if dest is not None:
        folder=dest
        for r in records:
            out=folder/r['path']
            out.parent.mkdir(exist_ok=True,parents=True)
            with out.open('xb')as f:f.write(result[r['path']].encode('utf8'))
        with (folder/'index.json').open('x',encoding='utf8',newline='\n')as fp:
            json.dump(dict(paper=p,figures=ids,generated=records,
                           python_graphics_opens_during_generation=len(tried)),fp,indent=2)
            fp.write('\n')
    print(p,len(ids),'figure numbers,',len(names)-len(supplied),'regenerated files,',len(supplied),'source tables,',
          sum(z['identical']for z in records),'byte-identical',flush=True)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--paper',choices=ORDER)
    cli.add_argument('--updates',action='store_true',help='include revised designs, bounds and selected sensitivity studies')
    cli.add_argument('--figure',type=int,help='one figure number. Requires --paper')
    cli.add_argument('--output',type=Path,help='write a new directory outside replay/')
    args=cli.parse_args()
    if not __debug__:raise RuntimeError('Use standard Python with checks enabled.')
    if args.figure is not None:
        if not args.paper:cli.error('--figure requires --paper')
        if args.figure not in numbers(args.paper):cli.error('no such simulation figure')
    root=args.output
    if root is not None:
        root=root.resolve()
        if root.exists()or root.is_relative_to(ROOT):cli.error('choose a fresh directory outside replay/')
        root.mkdir(parents=True)
    if args.paper:
        one(args.paper,args.figure,root,args.updates)
    else:
        # Use a fresh module namespace for each package.
        for p in ORDER:
            arg=[sys.executable,'-B',str(Path(__file__).resolve()),'--paper',p]
            if args.updates:arg.append('--updates')
            if root is not None:arg.extend(['--output',str(root/p)])
            subprocess.run(arg,check=True)


if __name__=='__main__':main()
