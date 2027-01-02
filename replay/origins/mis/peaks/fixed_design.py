"""Two stages of fixed-schedule phase search with an optional KKT polish."""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from peak_model import need,read
from floor_steps import guarded
from exchange_step import prepare,solve as working_set
from tangent_step import solve as tangent
from equalize import refine


def polish(z):
    if z['test']['gradient']>=.0005 or z['test']['slack']>=1.e-6:
        z['polish']='far_from_stationary'
        return None
    try:
        other=refine(z,45,1.e-8)
    except (np.linalg.LinAlgError,ValueError)as e:
        z['polish']=str(e)
        return None
    if other['reason']=='first_order'and other['test']['gradient']<z['test']['gradient']:
        z['polish']='first_order'
        return other
    z['polish']='declined'
    return None


def design(source,tag,first,second,protected=False,wall=None):
    """Start from a full design or an archived first-stage endpoint."""
    begin=perf_counter()
    need(first>=0 and second>=1,'phase iteration budget')
    if first:
        if protected:
            warm=guarded(source,first,'sector',wall)
        else:
            warm=working_set(prepare(source),first,wall)
            warm['warm']=source.name
    else:
        need(not protected,'a saved endpoint already fixes its own power constraints')
        warm=read(source)
    packet={'warm':warm}
    remaining=None if wall is None else wall-(perf_counter()-begin)
    if remaining is not None and remaining<1.:return packet
    z=tangent(warm,second,remaining)
    z['warm']=tag+'-warm.json'
    packet['second']=z
    candidate=polish(z)
    if candidate is not None:packet['fixed']=candidate
    return packet


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('tag',choices=('grid','move','sector','flooranalytic','floor851'))
    p.add_argument('--first',type=int,default=0,help='zero reads an archived first-stage endpoint')
    p.add_argument('--second',type=int,default=700)
    p.add_argument('--protected',action='store_true')
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    states=design(a.source,a.tag,a.first,a.second,a.protected)
    if a.output:a.output.mkdir(parents=True,exist_ok=False)
    for stage,q in states.items():
        print(stage,q['reason'],q['point']['min_db'],q['dense']['min_db'],
              q['test']['gradient'],q['test']['slack'])
        if a.output:
            with (a.output/f'{a.tag}-{stage}.json').open('x',encoding='utf8')as f:
                json.dump(q,f,allow_nan=False,separators=(',',':'))
                f.write('\n')
