"""Crosswalk the first preprint to named geometric inputs, keeping different versions separate."""
import math
from coordinates import require,PANELS,WORST,NAMES

def point(fig,label,x):
    x=int(x)
    a=e=2
    d=30
    if fig in (4,5):
        m,n,d=10,int(label),x
    elif fig in (6,7):
        m,n=x,x+int(label)
    elif fig in (8,9):
        m,n=x,int(label)
    elif fig in (10,11):
        m=20
        n,a=map(int,label.split('/'))
        e=x
    else:
        raise ValueError('v1 sweep')
    return dict(ms1=[m,m],ms2=[n,n],Kphi=a,Ktheta=e,power_dbm=d)


def mappings(refs,settings):
    rows=[]
    used=[]
    for fig in range(4,12):
        tab=refs['figures'][str(fig)]
        require([s['label']for s in tab['series']]==PANELS[fig][-1],'curve order')
        for line in tab['series']:
            label=line['label']
            if label in WORST:continue
            for x,v in zip(line['x'],line['y'],strict=True):
                p=point(fig,label,x)
                if p not in used:used.append(p)
                ix=settings['points'].index(p) if p in settings['points']else None
                same=[j for f,j,k in settings['lookup']if k==ix and f==fig+3]
                require(len(same)<=1,'unique label')
                rows.append(dict(figure=fig,label=label,x=x,reading=v,key=used.index(p),prior=ix,
                                 same_point=same[0]if same else None))
    require(len(rows)==212 and len(used)==len({tuple((p['ms1'][0],p['ms2'][0],p['power_dbm'],p['Kphi'],p['Ktheta']))for p in used}),'design count')
    return rows,used


def envelopes(refs):
    out=[]
    for fig in (5,7,11):
        plots=refs['figures']
        lines=plots[str(fig-1)]['series']
        lower=plots[str(fig)]['series'][-1]
        require(lower['label']=='lower envelope','legend')
        for i,(x,y)in enumerate(zip(lower['x'],lower['y'],strict=True)):
            require(all(v['x'][i]==x for v in lines),'envelope axis')
            empirical=min(v['y'][i]for v in lines)
            out.append(dict(figure=fig,x=x,reading=y,minimum=empirical,error=y-empirical))
    require(len(out)==17,'control count')
    return out

def additional(refs,settings):
    rows,points=mappings(refs,settings)
    subset=[dict(key=v['key'],**points[v['key']])for v in rows
            if v['figure']in (5,7,11) and v['prior']is None]
    require(len(subset)==len({r['key']for r in subset})==58,'additional closed settings')
    return subset

