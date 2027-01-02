"""A finer fixed-design sector audit for the linear-ratio slack diagnostic.

Use high-precision voltages at all stored active rays, ordinary precision
with explicit allowances on subdivided boxes, and a separate affine
Taylor bound valid on each entire box. Angles are in degrees on disk.
"""
from decimal import Decimal as D,localcontext
from math import factorial
import numpy as np
from peak_check import DIRECTIONS,ETA,DB,FLOOR,array,parse,require,angles_valid

PI=D('3.141592653589793238462643383279502884197169399375105820974944592307816')
RAD=np.pi/180.
LINE=(2.*np.pi/3.)*(np.arange(20.)-9.5)
UNIT=np.array([1.+0j,1j,-1.+0j,-1j])
COS=[(-1.)**k/factorial(2*k)for k in range(10)]
SIN=[(-1.)**k/factorial(2*k+1)for k in range(10)]
OBS=2.e-11
VOLT=5.e-10
DERIV=3.e-8
DB_PAD=1.e-11
WIDTH=1.25e-9
LEVEL=1.35e-9


def multiply(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c


def high_angle(x):
    half=PI/D(2)
    n=int((x/half).to_integral_value())
    u=x-D(n)*half
    require(abs(u)<D('.8'),'quadrant')
    a=b=D(1)
    c=d=u
    t=-u*u
    for j in range(1,21):
        a*=t/D(2*j*(2*j-1));b+=a
        c*=t/D(2*j*(2*j+1));d+=c
    return ((b,d),(-d,b),(-b,-d),(d,-b))[n%4]


def line(coordinate):
    # Half-integer locations from -9.5 to +9.5 wavelengths of pitch.
    step=PI*coordinate/D(3)
    first=high_angle(-D(19)*step)
    diff=high_angle(D(2)*step)
    values=[first]
    for _ in range(19):values.append(multiply(values[-1],diff))
    return values


def high_field(w,point):
    """Decimal evaluation, with angles and saved coefficients as input."""
    with localcontext()as ctx:
        ctx.prec=52
        az,polar=[D.from_float(float(a))*PI/D(180)for a in point]
        c,s=high_angle(az)
        u=high_angle(polar)[1]
        X=line(c*u);Y=line(s*u)
        real=imag=D(0)
        for x,row in zip(X,w,strict=True):
            a=b=D(0)
            for y,z in zip(Y,row,strict=True):
                p,q=multiply(y,z)
                a+=p;b+=q
            p,q=multiply(x,(a,b))
            real+=p;imag+=q
        return float((real*real+imag*imag).sqrt())


def exact_cells(v):
    require(np.max(abs(abs(v)-1.))<2.e-14,'saved aperture magnitudes')
    return [[(D.from_float(float(z.real)),D.from_float(float(z.imag)))for z in row]for row in v]


def cis(x):
    k=np.rint(x*(2./np.pi))
    u=x-k*(np.pi/2.)
    require(float(np.max(abs(u)))<.8,'trigonometric reduction')
    q=u*u
    c=COS[-1];s=SIN[-1]
    for j in range(len(COS)-2,-1,-1):
        c=COS[j]+q*c
        s=SIN[j]+q*s
    return UNIT[k.astype(int)%4]*(c+1j*u*s)


def voltage(xy,A):
    # Separate array factors require only 40 trigonometric evaluations
    # per center, independent of the number of active rival directions.
    az,pol=cis(xy*RAD).T
    ux=az.real*pol.imag
    uy=az.imag*pol.imag
    X=cis(ux[:,None]*LINE)
    Y=cis(uy[:,None]*LINE)
    row=X*(Y@A.T)
    col=Y*(X@A)
    value=row.sum(axis=1)
    gx=1j*(row@LINE)
    gy=1j*(col@LINE)
    da=ux*gy-uy*gx
    dp=pol.real*(az.real*gx+az.imag*gy)
    return value,da,dp


def mod(z):
    return np.sqrt(z.real*z.real+z.imag*z.imag)


def bound(boxes,v):
    center=(boxes[:,:2]+boxes[:,2:])*.5
    half=(boxes[:,2:]-boxes[:,:2])*(.5*RAD)
    f,u,h=voltage(center,v)
    a=u*half[:,0];b=h*half[:,1]
    top=np.maximum.reduce([mod(f+i*a+j*b)for i in (-1.,1.)for j in (-1.,1.)])
    curvature=.5*(117000.*half.max(axis=1)**2+6900.*half.sum(axis=1)**2)
    upper=top+curvature+VOLT+DERIV*half.sum(axis=1)
    return center,mod(f),upper


def sector(point):
    # Dyadic degree endpoints keep all bisection coordinates exact.
    a,p=point
    l,r=max(0.,a-22.5),min(90.,a+22.5)
    d,u=max(30.,p-10.),min(70.,p+10.)
    raw=np.array([[0.,30.,l,70.],[r,30.,90.,70.],[l,30.,r,d],[l,u,r,70.]])
    return raw[np.all(raw[:,:2]<raw[:,2:],axis=1)]


def snap(angle,allowed):
    q=np.clip(angle,allowed[:,:2],allowed[:,2:])
    gap=np.max(abs(q-angle),axis=1)
    require(min(gap)<1.e-8,'one-sided competitor')
    return q[np.argmin(gap)]


def enclose(v,point,angles,slot,k):
    cells=exact_cells(v)
    boxes=sector(point)
    signal=high_field(cells,point)
    coords=np.vstack([snap(t,boxes)for t in angles])
    high=np.array([high_field(cells,pt)for pt in coords])
    computed=mod(voltage(coords,v)[0])
    check=float(np.max(abs(computed-high)))
    require(check<VOLT,'active voltage cross-check')
    i=int(high.argmax());witness=coords[i]
    lower=float(high[i])-OBS
    top=lower
    count=0
    for depth in range(68):
        count+=len(boxes)
        require(count<=2000000,'fine angular box budget')
        pieces=[bound(boxes[j:j+2048],v)for j in range(0,len(boxes),2048)]
        centers,middle,maximum=map(np.concatenate,zip(*pieces))
        j=int(middle.argmax())
        if middle[j]-VOLT>lower:
            x=high_field(cells,centers[j])-OBS
            if x>lower:witness=centers[j];lower=x
        keep=maximum>lower*10.**(WIDTH/40.)
        if not keep.all():top=max(top,float(max(maximum[~keep])))
        if not keep.any():break
        core=boxes[keep]
        split=centers[keep]
        index=np.arange(len(core))
        axis=(core[:,2]-core[:,0]<core[:,3]-core[:,1]).astype(int)
        left=core.copy();right=core.copy()
        left[index,axis+2]=split[index,axis]
        right[index,axis]=split[index,axis]
        boxes=np.vstack((left,right))
    else:raise ValueError('fine angular depth')
    top=max(top,lower)
    def score(V,S):return float(10.*np.log10((ETA*S**4)/(ETA*V**4+FLOOR)))
    low=score(top,signal-OBS)-DB_PAD
    hi=score(lower,signal+OBS)+DB_PAD
    require(angles_valid(witness,point)and 0.<=hi-low<=LEVEL,'fine physical enclosure')
    return dict(target=k,slot=slot,angle=witness.tolist(),amplitude=lower,bound=top,
                desired=float(ETA*signal**4),lower_db=low,upper_db=hi,
                boxes=count,depth=depth,observed_signal=signal,field_error=check),high


def audit(q):
    slots=q['point']['slots']
    phi=parse(q['phi']);theta=parse(q['theta'])
    test=q['test']
    require(q['mode']=='sector'and 'floor'in test,'protected continuous design')
    floor=test['floor']
    base=np.asarray(floor['minimum']);beta=np.asarray(floor['multipliers'])
    rows=[];values=[];mass=[]
    for k,point in enumerate(DIRECTIONS):
        local=[v for v in test['active']if v['target']==k]
        require(len(local)>0,'each scheduled target has an active competitor')
        angles=[v['angles']for v in local]+[q[z]['rival_angles'][k]for z in ('point','dense')]
        entry,samples=enclose(array(phi,theta,slots[k]),point,angles,slots[k],k)
        signal=entry['observed_signal']
        # Use the most conservative log-ratio term for each active inequality.
        highest=(ETA*(signal+OBS)**4)/(ETA*(samples[:len(local)]-OBS)**4+FLOOR)
        mass.extend([v['weight']for v in local])
        values.extend(highest.tolist())
        rows.append(entry)
    low=min(v['lower_db']for v in rows)
    high=min(v['upper_db']for v in rows)
    P=ETA*(np.array([v['observed_signal']for v in rows])+OBS)**4
    power=float(beta@np.log(P/base))
    w=np.array(mass);w/=w.sum()
    R=np.array(values)
    slack_log=float(w@(np.log(R)-low/DB)+power+1.e-11)
    # The linear-ratio multiplier conversion uses the conservative upper
    # ratios for normalization. For the actual numerator bound, each fixed
    # direction is evaluated again, allowing for the voltage uncertainty.
    b=w/R
    scaled=1./b.sum()
    upper=float((b*scaled)@(R-10.**(low/10.))+scaled*power+3.e-8)
    return dict(lower_db=low,upper_db=high,width=LEVEL,peaks=rows,
        box_budget=sum(v['boxes']for v in rows),upper_log_slack=slack_log,
        upper_linear_slack=upper,maximum_field_error=max(v['field_error']for v in rows),
        voltage_allowance=VOLT,observed_allowance=OBS,derivative_allowance=DERIV,
        db_pad=DB_PAD,maximum_depth=max(v['depth']for v in rows))


def upgrade(q,ordinary,archived=None):
    """Retain the ordinary check and contrast it with a tighter interval."""
    from peak_check import matrix,derivative
    z=audit(q)if archived is None else archived
    phi=parse(q['phi']);theta=parse(q['theta'])
    slots=q['point']['slots']
    require(len(z['peaks'])==9 and z['width']==LEVEL,'fine sector report')
    require(z['maximum_field_error']<VOLT and z['voltage_allowance']==VOLT and
            z['observed_allowance']==OBS and z['derivative_allowance']==DERIV and
            z['db_pad']==DB_PAD,'fine numerical parameters')
    for k,(t,s)in enumerate(zip(z['peaks'],ordinary['peaks'],strict=True)):
        require(s['slot']==t['slot']==slots[k] and t['target']==k and
                t['lower_db']<=s['upper_db']+1.e-9 and t['upper_db']>=s['lower_db']-1.e-9,
                'both angular intervals agree')
        p=np.array(t['angle'])
        v=array(phi,theta,slots[k]).ravel()
        main,other=abs(matrix(np.array([DIRECTIONS[k],p]))@v)
        require(angles_valid(p,DIRECTIONS[k]) and abs(other-t['amplitude']-OBS)<1.e-9 and
                abs(main-t['observed_signal'])<1.e-9 and t['bound']>=t['amplitude'],
                'fine-sector witness')
        low=10.*np.log10(ETA*(t['observed_signal']-OBS)**4/(ETA*t['bound']**4+FLOOR))-DB_PAD
        high=10.*np.log10(ETA*(t['observed_signal']+OBS)**4/(ETA*t['amplitude']**4+FLOOR))+DB_PAD
        require(abs(t['lower_db']-low)<1.e-11 and abs(t['upper_db']-high)<1.e-11
                and 0.<=high-low<=LEVEL,'fine-sector levels')
    require(z['lower_db']==min(p['lower_db']for p in z['peaks']) and
            z['upper_db']==min(p['upper_db']for p in z['peaks']),'worst angular intervals')
    cert=derivative(phi,theta,slots,q['test'],'sector',z['lower_db']/DB)
    require(cert['linear_slack']<=z['upper_linear_slack']+1.e-8 and
            cert['slack']<=z['upper_log_slack']+1.e-10,'conservative active slack')
    cert['log_pass']=bool(cert['log_pass']and z['upper_log_slack']<1.e-6)
    cert['linear_pass']=bool(cert['linear_pass']and z['upper_linear_slack']<1.e-6)
    keys=('peaks','lower_db','upper_db','box_budget','width','certificate')
    standard={k:ordinary[k]for k in keys}
    tight={k:z[k]for k in ('peaks','lower_db','upper_db','box_budget','width','upper_log_slack',
             'upper_linear_slack','maximum_field_error','voltage_allowance','observed_allowance',
             'derivative_allowance','db_pad','maximum_depth')}
    return dict({**ordinary,**tight},standard=standard,certificate=cert)


if __name__=='__main__':
    import argparse
    from peak_report import read
    from peak_check import check
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('file',nargs='+')
    a=p.parse_args()
    for f in a.file:
        from pathlib import Path
        q=read(Path(f))
        z=upgrade(q,check(q,2.5e-6))
        print(f,z['lower_db'],z['upper_db'],z['upper_log_slack'],z['upper_linear_slack'],
              z['certificate'])
