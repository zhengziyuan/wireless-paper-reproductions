"""A separate reading of the range experiment with both limits equal to r.

The six paths behind the rotation figures use the limits in their legend.
Here we vary the common Euler half-width at both ends. Two variants permit
comparison with the user-tap-only control at every plotted angle.
"""
from dataclasses import replace
import numpy as np
from channels import inputs,need
from model import Scene
from plan import layout,GROUPS
from link_control import KEYS as GATED
from experiments import ALL_SEEDS,BLOCKS,JOINT,optimize,refine,record,fields

GRID = tuple(GROUPS['range'][1])
FAMILY = ('enabled','user_off')


def setup(r):
    items,names = layout()
    base = items[names['range',r,'BS/90']]
    return replace(base,ris=r)


def previous(r,mode):
    """Return the code and index of an exact duplicate, if present."""
    if mode=='enabled':
        entries = layout()[0]
        item = setup(r)
        if item in entries:
            return 'scores',entries.index(item)
    elif mode=='user_off':
        if r in (0,90):
            s='Fix+None'if r==0 else 'Rot+None'
            return 'gates',GATED.index(('power2',30,s))
    else:
        raise ValueError('angle variant')
    return None


ADDED = tuple((r,mode)for mode in FAMILY for r in GRID if previous(r,mode) is None)


def problem(index,ids=ALL_SEEDS):
    r,mode=ADDED[index]
    z=setup(r)
    draws=inputs(z.m,z.k,ids)
    if mode=='user_off':
        draws['ru_gain'][:]=0.
    x=Scene(draws,z.shape,z.b,z.power,z.rho,(r,r))
    return x,z,mode


def trial(index,ids=ALL_SEEDS):
    x,z,mode=problem(index,ids)
    state,a,_=optimize(x,BLOCKS)
    (w,t,r),b,_=refine(x,state,JOINT)
    tail=[2] if mode=='user_off' else []
    return dict(id=600+index,config=np.asarray(z.vector()+tail,float),
                w=w,phase=t,angle=r,scale_checks=b['scale_checks'],records=record(x.seed,a,b))


def compare(raw,gates,extra):
    from comparison import paired,scores
    items,names=layout()
    source=dict(scores=raw,gates=gates,equal=extra)
    out=[]
    for r in GRID:
        values={}
        refs=[]
        for mode in FAMILY:
            old=previous(r,mode)
            origin,i=old if old else ('equal',ADDED.index((r,mode)))
            row=source[origin][i]
            values[mode]=scores(row,10.,'joint')
            refs.append(dict(variant=mode,source=origin,id=i,
                  means=values[mode].mean(1).tolist(),se=(values[mode].std(1,ddof=1)/10.).tolist(),
                  stops=int(row['joint_stop'].sum())))
        direct=names['range',r,'BS/no RIS']
        values['absent']=scores(raw[direct],10.,'joint')
        refs.append(dict(variant='absent',source='scores',id=direct,
             means=values['absent'].mean(1).tolist(),se=(values['absent'].std(1,ddof=1)/10.).tolist(),
             stops=int(raw[direct]['joint_stop'].sum())))
        anchors={s:scores(raw[names['range',r,s]],10.,'joint') for s in ('BS/0','RIS/0')}
        out.append(dict(degrees=r,records=refs,
          enabled_minus_user_off=paired(values['enabled'][0]-values['user_off'][0]),
          user_off_minus_absent=paired(values['user_off'][0]-values['absent'][0]),
          enabled_minus_bs_only=paired(values['enabled'][0]-anchors['BS/0'][0]),
          enabled_minus_ris_only=paired(values['enabled'][0]-anchors['RIS/0'][0])))
    need(len(ADDED)==17 and len(extra)==len(ADDED),'all common widths')
    return out


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('index',type=int,choices=range(len(ADDED)))
    p.add_argument('--seeds',type=int,nargs='+')
    q=p.parse_args()
    v=trial(q.index,q.seeds or ALL_SEEDS)
    row=fields(v['records'])
    print(ADDED[q.index],v['config'],row['utility'].mean(),row['joint_stop'].sum())
