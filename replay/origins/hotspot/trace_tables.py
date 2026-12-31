"""Read saved MATLAB line data as numerical records without opening a figure in MATLAB."""
from io import BytesIO
from scipy.io import loadmat
import numpy as np


def lines(obj):
    if isinstance(obj,dict):
        if obj.get('type') in ('graph2d.lineseries','line'):
            p=obj['properties']
            if 'YData' in p:
                y=np.asarray(p['YData'],float).ravel()
                x=np.asarray(p.get('XData',np.arange(1,len(y)+1)),float).ravel()
                if len(x)!=len(y)or not np.all(np.isfinite(x+y)):
                    raise ValueError('series length or missing point')
                yield [x.tolist(),y.tolist()]
        yield from lines(obj.get('children'))
    elif isinstance(obj,list):
        for v in obj:yield from lines(v)


def recover(b):
    raw=loadmat(BytesIO(b),variable_names=['hgS_070000'],simplify_cells=True)
    return list(lines(raw['hgS_070000']))
