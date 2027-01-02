"""One common extra phase on the finite moving layer.

An exact separation of the rectangular chirp gives two fields per
target and stop. Bound all phase offsets by subdivision of the circle.
Only the two geometry catalogues are read to solve the full sweep.
"""
from pathlib import Path
import argparse
import csv
import io
import json
import numpy as np

HERE = Path(__file__).resolve().parent
CAT = HERE.parents[2] / 'strict/validation/mis-sensing-closed-20261229'
LAWS = dict(single_PRI=10.**(-73.88/10.), archive=(.04*.0016)**2/.001)
TOL_DB = 2.e-6
ROUND = 1.e-9               # numerical guard in voltage, not interval arithmetic


def require(test, message):
    if not test:
        raise ValueError(message)


def settings(root=CAT):
    points = json.loads((root/'settings.json').read_bytes())['points']
    extra = json.loads((root/'preprint/additional.json').read_bytes())
    require(len(points)==92 and len(extra)==58, 'settings')
    return points+[{k:x for k,x in t.items() if k!='key'} for t in extra]


def geometry(case):
    m,n = case['ms1'][0],case['ms2'][0]
    require(case['ms1']==[m,m] and case['ms2']==[n,n] and 0<n<m,
            'square layers and nonzero travel required')
    q = m-n
    def sample(lower, upper, count):
        return np.linspace(lower, upper, count) if count>1 else [(lower+upper)/2.]
    A = sample(0, 90, case['Kphi'])
    B = sample(30, 70, case['Ktheta'])
    polar = np.deg2rad(np.repeat(B,len(A)))
    az = np.deg2rad(np.tile(A,len(B)))
    directions = np.stack((np.cos(az),np.sin(az)),axis=1)*np.sin(polar[:,None])
    indices = np.floor(directions*q+.5+1.e-13).astype(int)
    formula = (q+1)*indices[:,0]+indices[:,1]
    shifts = np.indices((q+1,q+1)).reshape(2,-1).T
    return m,n,directions,shifts,formula


def components(case):
    m,n,d,s,formula = geometry(case)
    # In one dimension there are three finite sums. Take tensor products
    # BEFORE subtracting the field of the covered part of the first layer.
    q=m-n
    a=np.pi/(3*q)
    r=np.arange(m)
    first=np.exp(1j*((2*np.pi/3.)*d[:,:,None]*r-a*r*r))
    window=np.lib.stride_tricks.sliding_window_view(first,n,axis=-1)
    chirp=np.exp(1j*a*np.arange(n)**2)
    whole=np.prod(first.sum(axis=-1),axis=1)
    def pair(z):
        return z[:,0,s[:,0]]*z[:,1,s[:,1]]
    U=whole[:,None]-pair(window.sum(axis=-1))
    V=pair(window@chirp)
    return U,V,formula


def direct(case):
    """Check both coefficients independently by summing real apertures."""
    m,n,d,s,formula=geometry(case)
    k=np.arange(m)
    r,c=np.meshgrid(k,k,indexing='ij')
    A=np.exp((2j*np.pi/3.)*(d[:,0,None,None]*r+d[:,1,None,None]*c))
    alpha=np.pi/(3*(m-n))
    B=A*np.exp(-1j*alpha*(r*r+c*c))
    z=np.arange(n)
    T=np.exp(1j*alpha*(z[:,None]**2+z[None,:]**2))
    u,v=[],[]
    for i,j in s:
        W=B.copy()
        v.append((W[:,i:i+n,j:j+n]*T).sum(axis=(1,2)))
        W[:,i:i+n,j:j+n]=0
        u.append(W.sum(axis=(1,2)))
    return np.stack(u,axis=1),np.stack(v,axis=1),formula


class Offset:
    def __init__(self,parts,case,scale,choice):
        U,V,formula=parts
        self.k=U.shape[0]
        self.ext=1.-np.eye(self.k)
        self.eta=LAWS[scale]*10.**((case['power_dbm']-30.)/10.)
        if choice=='round':
            slots=np.unique(formula)
            self.allow=slots[None,:]==formula[:,None]
        else:
            require(choice=='scan','choice')
            slots=np.arange(U.shape[1])
            self.allow=np.ones_like(U,dtype=bool)
        self.slots=slots
        self.U=U[:,slots]
        self.V=V[:,slots]
        a,b=abs(self.U)+ROUND,abs(self.V)+ROUND
        # |E''| / 8 from the first and second Fourier harmonics.
        self.curv=self.eta*((a*a+b*b)*a*b/2.+a*a*b*b)
        self.extra=self.ext@self.curv

    def voltage(self,theta):
        return abs(self.U+np.exp(1j*np.asarray(theta)[...,None,None])*self.V)

    def evaluate(self,theta):
        x=self.voltage(theta)
        e=self.eta*x**4
        g=e/(1.+self.ext@e)
        g=np.where(self.allow,g,-1.)
        return g.max(axis=-1).min(axis=-1), self.slots[g.argmax(axis=-1)]

    def lower(self,theta):
        x=self.voltage(theta)
        e=self.eta*np.maximum(x-ROUND,0.)**4
        total=1.+self.ext@(self.eta*(x+ROUND)**4)
        return float(np.where(self.allow,e/total,-1.).max(axis=1).min())*(1.-1.e-12)

    def gaps(self,theta,t):
        x=self.voltage(theta)
        pos=self.eta*(x+ROUND)**4*(1.+1.e-12)
        neg=self.eta*np.maximum(x-ROUND,0.)**4*(1.-1.e-12)
        return pos-t*(1.+self.ext@neg)*(1.-1.e-12)

    def surviving(self,K,t):
        # For all angles in this arc, at least one target cannot meet t
        # if the upper bound is strictly negative in every permitted slot.
        a,b=K[:,0],K[:,1]
        hi=np.maximum(self.gaps(a,t),self.gaps(b,t))
        hi+=(b-a)[:,None,None]**2*(self.curv+t*self.extra)
        blocked=np.where(self.allow,hi<0.,True).all(axis=2).any(axis=1)
        return K[~blocked]

    def maximize(self):
        edges=np.linspace(0.,2.*np.pi,65)
        theta=edges[:-1]
        arcs=np.stack((theta,edges[1:]),axis=1)
        top=lower=-1.
        scored=0
        for depth in range(32):
            scores,_=self.evaluate(theta)
            scored+=len(scores)
            j=int(np.argmax(scores))
            candidate=float(theta[j])
            trial=self.lower(candidate)
            if trial>lower:
                angle=candidate
                top=float(scores[j])
                lower=trial
            cap=lower*10.**(TOL_DB/10.)
            require(0.<lower<=top<cap,'bracket')
            rest=self.surviving(arcs,cap)
            if not len(rest):break
            require(len(rest)<10000,'check envelope precision')
            theta=rest.mean(axis=1)
            arcs=np.r_[np.stack((rest[:,0],theta),axis=1),np.stack((theta,rest[:,1]),axis=1)]
        else:
            raise ValueError('unresolved arc')
        original,first=self.evaluate(0.)
        _,slots=self.evaluate(angle)
        return dict(angle_rad=angle,initial=float(original),start=first.tolist(),
                    achieved=top,slots=slots.tolist(),lower=lower,upper=cap,
                    levels=depth+1,evaluations=scored)

    def check(self,item):
        """Exclude a fixed upper threshold from all arcs, independently
        of the sequence of improving lower points in the search."""
        angle=item['angle_rad']
        low,high=item['lower'],item['upper']
        s0,idx0=self.evaluate(0.)
        s,idx=self.evaluate(angle)
        require(0.<=angle<2.*np.pi and 0.<low<s<high and
                10.*np.log10(high/low)<=TOL_DB+1.e-12,'replayed bounds')
        require(np.allclose([s0,s],[item['initial'],item['achieved']],atol=0.,rtol=3.e-10),
                'replayed powers')
        for a,z in [(0.,item['start']),(angle,item['slots'])]:
            v=self.voltage(a)
            e=self.eta*v**4
            y=e/(1.+self.ext@e)
            g=np.where(self.allow,y,-1.)
            where=np.searchsorted(self.slots,z)
            require(len(z)==self.k and np.array_equal(self.slots[where],z)
                    and np.allclose(g.max(axis=1),g[np.arange(self.k),where],atol=0.,rtol=1.e-9),
                    'replayed schedule, allowing ties')
        require(s+1.e-9*max(s,s0)>=s0,'baseline')
        arcs=np.array([[0.,2.*np.pi]])
        count=0
        for _ in range(42):
            count+=len(arcs)
            rest=self.surviving(arcs,high)
            if not len(rest):return count
            require(len(rest)<10000,'unresolved precision')
            t=rest.mean(axis=1)
            arcs=np.r_[np.stack((rest[:,0],t),axis=1),np.stack((t,rest[:,1]),axis=1)]
        raise ValueError('upper exclusion incomplete')


def solve(case,index):
    parts=components(case)
    return [dict(index=index,law=g,choice=h,**Offset(parts,case,g,h).maximize())
            for g in LAWS for h in ('round','scan')]


def sweep(cases):
    return [r for j,case in enumerate(cases) if case['ms1']!=case['ms2']
            for r in solve(case,j)]


def verify(cases,all_rows):
    count=0
    total=0
    fields=0
    out=[]
    maxerr=0.
    db=lambda q:float(10.*np.log10(q))
    for j,case in enumerate(cases):
        if case['ms1']==case['ms2']:continue
        direct_parts=direct(case)
        basic=components(case)
        maxerr=max(maxerr,*[float(np.max(abs(u-v))) for u,v in zip(direct_parts,basic,strict=True)])
        fields+=basic[0].size
        for scale in LAWS:
            for mode in ('round','scan'):
                item=all_rows[count]
                require((item['index'],item['law'],item['choice'])==(j,scale,mode),'row key')
                checked=Offset(direct_parts,case,scale,mode).check(item)
                total+=checked
                out.append(dict(index=j,source='revised' if j<92 else 'extension',law=scale,choice=mode,
                    m=case['ms1'][0],n=case['ms2'][0],azimuths=case['Kphi'],polar=case['Ktheta'],
                    dBm=case['power_dbm'],phase_rad=item['angle_rad'],start_dB=db(item['initial']),
                    achieved_dB=db(item['achieved']),gain_dB=db(item['achieved']/item['initial']),
                    lower_dB=db(item['lower']),upper_dB=db(item['upper']),
                    changes=sum(a!=b for a,b in zip(item['start'],item['slots'],strict=True)),
                    tested=item['evaluations'],arcs=checked))
                count+=1
            restricted,free=all_rows[count-2:count]
            require(restricted['lower']<free['upper'] and
                    restricted['initial']<=free['initial']*(1.+1.e-10),'unrestricted stops')
    require(maxerr<ROUND/10. and len(all_rows)==count,'geometry or count')
    buf=io.StringIO()
    writer=csv.DictWriter(buf,fieldnames=list(out[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(out)
    return dict(count=count,checked_arcs=total,fields=fields,max_voltage_error=maxerr),buf.getvalue()


def review(root,folder=HERE):
    cases=settings(root)
    records=json.loads((folder/'phase-offset.json').read_bytes())
    meta,data=verify(cases,records)
    old=list(csv.DictReader((folder/'phase-offset.csv').open(encoding='utf8')))
    new=list(csv.DictReader(io.StringIO(data)))
    for a,b in zip(old,new,strict=True):
        require(a.keys()==b.keys(),'columns')
        for k in a:
            if k=='arcs':continue       # subdivisions can differ with rounding
            require(a[k]==b[k] or abs(float(a[k])-float(b[k]))<1.e-9,k)
    return meta


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,help='fresh folder for the 592 optimizations')
    p.add_argument('--check',type=Path,default=HERE,help='compare an existing result pair')
    a=p.parse_args()
    if a.output:
        cases=settings()
        records=sweep(cases)
        meta,tab=verify(cases,records)
        a.output.mkdir(parents=True)
        (a.output/'phase-offset.json').write_bytes((json.dumps(records,allow_nan=False,separators=(',',':'))+'\n').encode())
        (a.output/'phase-offset.csv').write_bytes(tab.encode())
        print(meta)
    else:
        print(review(CAT,a.check))

