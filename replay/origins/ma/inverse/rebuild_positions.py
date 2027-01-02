"""Rebuild the equal-power supplement in a separate directory.

'saved' starts with the slow Figure 7 layouts. 'array' starts only from
geometry and uses neither fast fading nor the saved designs. 'report' joins
the two experiments with the independently generated sampling controls.
'window' and 'multi' read geometry alone. 'compare' joins their results
with the new paired.csv. 'all' performs all six steps in sequence.
"""
import argparse
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from sweep import run,LEVELS,SEARCH,MA,require
from frame import run_case


def check_folder(folder):
    folder=folder.resolve()
    require(folder!=HERE and HERE not in folder.parents,'choose a separate output directory')
    folder.mkdir(parents=True,exist_ok=True)
    return folder


def store(path,records):
    path.parent.mkdir(exist_ok=True)
    payload=records if isinstance(records,str)else json.dumps(
        records,allow_nan=False,separators=(',',':'))+'\n'
    with path.open('x',encoding='utf8',newline='')as f:
        f.write(payload)


def build(step,directory,first,stop,root=MA):
    folder=check_folder(directory)
    if step=='all':
        require(first==0 and stop is None,'use the individual steps to split ranges')
        for key in ('saved','array','report','window','multi','compare'):
            build(key,folder,0,None,root)
        return
    if step=='window':
        from window_rates import run as reference
        stop=2 if stop is None else stop
        require(0<=first<stop<=2,'two banks of 50 layouts each')
        for i in range(first,stop):
            name=['reference-window.json','reference-other.json'][i]
            store(folder/name,reference(root,50*i))
            print(step,i,name,flush=True)
        return
    if step=='multi':
        from start_search import run as search
        stop=100 if stop is None else stop
        for item in search(first,stop,root):
            j=item['layout']
            store(folder/'multi'/f'start-{j:02d}.json',item)
            print(step,j,flush=True)
        return
    if step=='compare':
        from multi_report import tables
        from multi_charts import make
        require(first==0 and stop is None,'compare all layouts')
        for name,value in tables(root,folder).items():
            store(folder/name,value)
        for name,value in make(folder).items():
            store(folder/name,value)
        return
    if step=='report':
        from comparison import products
        from gains import make
        require(first==0 and stop is None,'report covers every layout and level')
        for name,value in products(root,folder,True).items():
            store(folder/name,value)
        for name,value in make(folder).items():
            store(folder/name,value)
        return
    count={'saved':len(LEVELS),'array':50}[step]
    stop=count if stop is None else stop
    require(0<=first<stop<=count,'zero-based half-open range')
    if step=='array':
        geometry=json.loads((root/'inputs/geometry.json').read_bytes())
    for j in range(first,stop):
        key='results/level'if step=='saved'else 'frame/layout'
        path=folder/(key+f'-{j:02d}.json')
        if path.exists():raise FileExistsError(path)
        values=run(LEVELS[j],0,50,SEARCH,root)if step=='saved'else run_case(geometry,j)
        store(path,values)
        print(step,j,path.name,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('step',choices=('saved','array','report','window','multi','compare','all'))
    parser.add_argument('directory',type=Path)
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--stop',type=int)
    a=parser.parse_args()
    build(a.step,a.directory,a.first,a.stop)
