"""Bound the continuous sidelobe supremum for each retained 60 x 60 design.

This is a diagnostic for a *fixed* scheduled pattern. Reassigning targets
after seeing a new grid would conflate pointing loss with grid refinement.
"""
import json
import numpy as np
from aperture import need,read,HERE,unpack
from sensing import targets,DECLARED,PITCH
from contrast import SCENE,EPS
from comm_report import table

LIMIT=1.e-3      # dB width for 10 log10(|F|^4)
GUARD=1.e-8      # additive voltage allowance in the upper bound
OFFSETS=(np.arange(20.)-9.5)*(2*np.pi*PITCH)
ROWS,COLS=np.meshgrid(OFFSETS,OFFSETS,indexing='ij')
LOC=np.column_stack([ROWS.ravel(),COLS.ravel()])
LENGTH=np.linalg.norm(LOC,axis=1)
B1=LENGTH.sum()
B2=LENGTH@LENGTH


def rectangles(az,polar):
    """Pairwise interior-disjoint closed boxes. Include one-sided limits."""
    l,r=max(0.,az-22.5),min(90.,az+22.5)
    d,u=max(30.,polar-10.),min(70.,polar+10.)
    boxes=np.array([[0.,30.,l,70.],[r,30.,90.,70.],[l,30.,r,d],[l,u,r,70.]])
    boxes=boxes[np.all(boxes[:,:2]<boxes[:,2:],axis=1)]
    need(len(boxes)>0,'nonempty sector')
    return np.deg2rad(boxes)


def gradient(angles,v):
    a,t=angles.T
    e=np.column_stack([np.cos(a),np.sin(a)])
    s,c=np.sin(t)[:,None],np.cos(t)[:,None]
    z=np.exp(1j*((s*e)@LOC.T))*v
    gx,gy=(1j*(z@LOC)).T
    return z.sum(axis=1),np.column_stack([s[:,0]*(e[:,0]*gy-e[:,1]*gx),
                                          c[:,0]*(e[:,0]*gx+e[:,1]*gy)])


def evaluate(plan,v):
    center=.5*(plan[:,2:]+plan[:,:2])
    half=.5*(plan[:,2:]-plan[:,:2])
    z,J=gradient(center,v)
    # Along a linear interpolation in the two polar coordinates the
    # direction speed is <= max(ha,ht). Its acceleration norm is bounded
    # by (ha+ht)^2. Use the triangle inequality on the complex remainder.
    rem=.5*(B2*half.max(axis=1)**2+B1*half.sum(axis=1)**2)
    step=J*half
    affine=np.maximum.reduce([abs(z+i*step[:,0]+j*step[:,1])for i in (-1,1)for j in (-1,1)])
    ub=np.minimum(400.,affine+rem)+GUARD
    low=abs(z)
    need(np.all(ub>=low-GUARD),'angular bound')
    return center,low,ub


def branch(v,point,seed,limit=LIMIT):
    boxes=rectangles(*point)
    lower=0.;where=None
    for z in np.deg2rad(np.asarray(seed)):
        m=float(abs(gradient(z[None],v)[0][0]))
        if m>lower:lower=m;where=z
    need(lower>0.,'sidelobe witness')
    upper=lower;count=0;path=[]
    for depth in range(56):
        count+=len(boxes)
        need(count<=2000000,'box budget')
        chunks=[evaluate(boxes[i:i+1024],v)for i in range(0,len(boxes),1024)]
        centers,low,high=map(np.concatenate,zip(*chunks))
        j=int(low.argmax())
        if low[j]>lower:lower=float(low[j]);where=centers[j]
        if depth>=35:
            # The supremum can lie on an edge of the excluded guard.
            # Sample the corners of the remaining most promising cells.
            # This changes the lower witness only. The Taylor enclosure,
            # bisection, width criterion and box limit stay unchanged.
            active=boxes[np.argsort(high)[-128:]]
            corners=np.unique(np.vstack([active[:,[a,b]]for a in (0,2)for b in (1,3)]),axis=0)
            more=abs(gradient(corners,v)[0])
            j=int(more.argmax())
            if more[j]>lower:lower=float(more[j]);where=corners[j]
        keep=high>lower*10.**(limit/40.)
        if not keep.all():upper=max(upper,float(max(high[~keep])))
        path.append([depth,len(boxes),int(sum(keep)),lower,max(upper,float(high.max()))])
        if not keep.any():break
        core=boxes[keep]
        edge=centers[keep]
        aa=core.copy();bb=core.copy()
        # Both length and directional scale affect curvature. Bisection
        # of the longer side prevents increasingly elongated cells.
        axis=np.argmax(core[:,2:]-core[:,:2],axis=1)
        item=np.arange(len(aa))
        aa[item,axis+2]=edge[item,axis]
        bb[item,axis]=edge[item,axis]
        boxes=np.vstack((aa,bb))
    else:raise ValueError('angular depth')
    upper=max(upper,lower)
    need(40*np.log10(upper/lower)<=limit+1.e-10 and
        abs(abs(gradient(where[None],v)[0][0])-lower)<1.e-9,'width or witness')
    angles=np.rad2deg(where)
    need(any(abs(angles-point)>=np.array([22.5,10.])-1.e-9),'outside guard')
    return lower,upper,angles.tolist(),count,path


def design(q):
    ph=unpack(q['phi']).reshape((20,20));th=unpack(q['theta']).reshape((16,16))
    target=targets(SCENE)
    values=[];traces=[]
    for j,pos in enumerate(q['point']['slots']):
        i,k=divmod(pos,5)
        w=ph.copy()
        w[i:i+16,k:k+16]*=th
        v=w.ravel()
        pt=target[j]
        seeds=[q[z]['rival_angles'][j]for z in ('point','dense')]
        low,high,angle,count,path=branch(v,pt,seeds)
        signal=float(DECLARED*abs(gradient(np.deg2rad(pt[None]),v)[0][0])**4)
        need(abs(signal-q['point']['desired'][j])<1.e-8,'target power')
        db=lambda z:float(10.*np.log10(signal/(DECLARED*z**4+EPS)))
        grid=float(10.*np.log10(q['point']['ratio'][j]))
        dense=float(10.*np.log10(q['dense']['ratio'][j]))
        need(db(high)<=db(low)<=min(grid,dense)+1.e-7,'sample inclusion')
        values.append(dict(code=q['code'],inner=q['inner'],cycles=q['cycles'],target=j,offset=pos,
             azimuth=pt[0],polar=pt[1],grid_db=grid,dense_db=dense,lower_db=db(high),upper_db=db(low),
             rival_azimuth=angle[0],rival_polar=angle[1],rival_amplitude=low,bound=high,boxes=count))
        traces.append(path)
    return values,traces


def analyze(folder=HERE/'contrast'):
    entries=[];details={};reports=[]
    for f in sorted(folder.glob('path-*.json')):
        q=read(f)
        v,trace=design(q)
        details[f.stem]=trace
        entries+=v
        r={k:min(t[k]for t in v)for k in ('grid_db','dense_db','lower_db','upper_db')}
        reports.append(dict(file=f.stem,boxes=sum(t['boxes']for t in v),**r))
    need(len(entries)>0,'evidence')
    return table(entries),reports,details


if __name__=='__main__':
    from compare import tabular
    values,summary,parts=analyze()
    tabular(values,HERE/'sidelobe-sector.csv')
    for r in summary:print(r)
