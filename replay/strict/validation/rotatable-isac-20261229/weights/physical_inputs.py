"""Build the small set of propagation directions used in the MATLAB checks."""
import numpy as np
from banks import raw
from checks import read,need,scenario


def describes(root):
    settings=read(root/'fixed/summary.json')['settings']
    need(len(settings)==20,'settings')
    out=[]
    for j,s in enumerate(settings):
        dims,k,b,p=scenario(j)
        need((list(dims),k,b,p)==(s['shape'],s['users'],s['b'],s['power']),'scenario')
        if 0<j<10:continue
        cells=[]
        for i in range(100):
            q=raw(k,dims,i)
            cells.append(dict(channel=i,directions=q['bu'].tolist(),
                              real=q['bu_gain'].real.tolist(),imag=q['bu_gain'].imag.tolist()))
        out.append(dict(index=j,shape=list(dims),users=k,cells=cells))
    need(len(out)==11,'distinct banks')
    return out


def verify(root):
    groups=describes(root.parent)
    for family in groups:
        group=read(root/'paths'/f"panel-{family['index']:02d}.json")
        for name in ('index','shape','users'):need(group[name]==family[name],name)
        for a,b in zip(family['cells'],group['cells'],strict=True):
            need(a['channel']==b['channel'],'channel')
            for key in ('directions','real','imag'):
                x,y=np.asarray(a[key]),np.asarray(b[key])
                need(x.shape==y.shape and np.max(abs(x-y))<1.e-12,key)
