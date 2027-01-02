"""Continuous pitch check for simultaneous +3 dB statistical protection.

At each node we attempt to extend either a fixed feasible downlink or a
separating dual inequality over the full interval. An interpolation bound
controls the smooth, Hermitian channel matrices between sampled endpoints.
Unresolved transition bands are recorded explicitly.
"""
from functools import lru_cache
import argparse
import csv
import io
import json
from pathlib import Path
import math

import numpy as np
from scipy.special import jv
from spacing import need,HERE,HIGH,P,geometry,NOMINAL,PITCHES,adj,bracket,audit,protected
from protected_frontier import residual

F=HIGH/(1.+HIGH)
GUARD=1.e-9
# Three micrometres on the pitch axis. This is a numerical localization
# target. It makes no statement about mechanical implementation precision.
MAX_DEPTH=13
MAX_MESH=18


class Field:
    def __init__(self):
        cfg=geometry(NOMINAL)
        p=cfg['params']
        loc=cfg['locations']
        a=np.asarray(loc['pos_array'])
        need(np.all(a[:,2]==550000.)and
             np.array_equal(np.ravel(loc['bore_sight']),[0.,0.,-1.]),'common nadir')
        y=np.asarray(loc['pos_user'][:15])
        self.centres=a[:,:2]/.2
        self.xy=y[:,:2]
        self.height=(a[0,2]-y[:,2])[:,None]
        self.k=2.*np.pi/p['lambda_c']
        self.c=np.pi*p['D']/p['lambda_c']
        self.scale=p['lambda_c']/(4.*np.pi)*np.sqrt(p['G_R']/(p['k_b']*p['B_u']*p['T_cs']))
        self.d0=np.sqrt((self.xy*self.xy).sum(1,keepdims=True)+self.height**2)
        self.M=self.envelope()

    def envelope(self):
        """Bound the operator norm of each covariance's second derivative per metre squared."""
        b=np.linalg.norm(self.centres,axis=1)
        r=np.linalg.norm(self.xy,axis=1)[:,None]
        need(np.all(r>b)and np.all(self.height>0.),'range')
        r0=r+b
        r1=b
        r2=b*b/(r-b)
        u0=1./self.height
        d1=r0*r1*u0
        d2=b*b*u0
        u1=d1*u0**2
        u2=d2*u0**2+2*d1**2*u0**3
        need(np.max((self.c*r0*u0)**2)<8.,'positive voltage by alternating series')
        z1=self.c*(r1*u0+r0*u1)
        z2=self.c*(r2*u0+2*r1*u1+r0*u2)
        # The voltage pattern and its first two derivatives in z have
        # absolute value at most one. See the positive integral in METHOD.md.
        a0=np.broadcast_to(self.scale*u0,z1.shape)
        a1=self.scale*(u1+u0*z1)
        a2=self.scale*(u2+2*u1*z1+u0*(z1**2+z2))
        h1=a1+self.k*d1*a0
        h2=a2+2*self.k*d1*a1+(self.k*d2+(self.k*d1)**2)*a0
        def length(x):return np.linalg.norm(x,axis=1)
        los=(length(a0)*length(h2)+length(h1)**2)*100.
        scatter=(a0*a2+a1*a1).max(1)
        return 1.000001*2.*(los+scatter)/101.

    @lru_cache(maxsize=128)
    def __call__(self,mm):
        need(100.<=mm<=1000.,'continuous spacing domain')
        off=self.centres[None,:,:]*(mm/1000.)
        r=self.xy[:,None,:]-off
        horizontal=np.sum(r*r,axis=-1)
        d=np.sqrt(horizontal+self.height**2)
        z=self.c*np.sqrt(horizontal)/d
        a=(self.scale/d)*(.5*jv(1,z)/z+36*jv(3,z)/z**3)
        # A common receiver phase cancels in every covariance. Evaluate
        # d-d0 via the squared-range difference around the array centre.
        extra=np.sum(off*(off-2*self.xy[:,None,:]),axis=-1)/(d+self.d0)
        h=np.sqrt(100./101.)*a*np.exp(-1j*self.k*extra)
        return h.conj()[:,:,None]*h[:,None,:]+(a*a/101.)[:,:,None]*np.eye(16)


def proof(field,t):
    """A witness is fixed while checking both ends and all chords between."""
    a,b=t['left'],t['right']
    mode=t['status']
    need(100.<=a<b<=1000. and mode in ('yes','no'),'proof cell')
    p=np.asarray(t['prices'])
    need(min(p)>0 and p.shape==(15,)and abs(sum(p)-1.)<1.e-12,'dual weights')
    p=p/p.sum()
    if mode=='yes':
        q=np.asarray(t['shares'])
        need(min(q)>0 and q.shape==(15,)and abs(sum(q)-1.)<1.e-12,'beam powers')
        C=field((a+b)/2)
        # Regenerate directions from the saved positive weights. No
        # continuous optimizer is called while checking the witness.
        _,_,(_,_,V,_,_)=residual(C,1./P,np.log(p[:-1]/p[-1]))
        W=V*np.sqrt(q)
        W/=np.linalg.norm(W)
        u=np.sum(abs(W)**2,axis=0)
        slope=((1.-F)*u+F*(1.-u))*field.M
        def gap(C):
            g=(W.conj()*(C@W)).sum(1).real
            return np.diag(g)-F*(1./P+g.sum(1))
    else:
        slope=F*(p@field.M)+p*field.M
        def gap(C):
            S=(p[:,None,None]*C).sum(0)+np.eye(16)/P
            A=F*S-p[:,None,None]*C
            return np.linalg.eigvalsh((A+adj(A))*.5)[:,0]

    def chord(l,h,u,v,depth):
        y=np.minimum(u,v)
        if min(y)<=GUARD:return None
        margin=float(min(y-slope*((h-l)/1000.)**2/8.))
        if margin>GUARD:return (1,margin)
        if depth==MAX_MESH:return None
        m=(l+h)/2.
        w=gap(field(m))
        low=chord(l,m,u,w,depth+1)
        if low is None:return None
        high=chord(m,h,w,v,depth+1)
        if high is None:return None
        return low[0]+high[0],min(low[1],high[1])
    return chord(a,b,gap(field(a)),gap(field(b)),0)


def partition(field,a,b,depth=0):
    C=field((a+b)/2.)
    z=bracket(C,P,tight=True)
    audit(C,z)
    t=dict(left=a,right=b,status='unknown',chords=0,margin=0.)
    if z['lower']>HIGH or z['upper']<HIGH:
        entry=dict(t,status='yes'if z['lower']>HIGH else 'no',prices=z['prices'])
        if entry['status']=='yes':entry['shares']=z['shares']
        cert=proof(field,entry)
        if cert is not None:
            entry['chords'],entry['margin']=cert
            yield entry
            return
    if depth==MAX_DEPTH:
        yield t
        return
    m=(a+b)/2.
    yield from partition(field,a,m,depth+1)
    yield from partition(field,m,b,depth+1)


def review(field,records,first=0,last=36):
    """Check abutting coverage, one-sided status and every interpolation margin."""
    end=PITCHES[first]
    groups=[]
    for t in records:
        a,b=t['left'],t['right']
        need(a==end and b>a and end>=PITCHES[first] and b<=PITCHES[last],'coverage')
        end=b
        state=t['status']
        if state=='unknown':
            need(b-a==25./(2**MAX_DEPTH) and t['chords']==0 and t['margin']==0.,'transition width')
        else:
            check=proof(field,t)
            need(check is not None and t['margin']>GUARD and t['chords']>0,'positive margin')
            need(abs(t['margin']-check[1])<1.e-8 and check[0]==t['chords'],'interval reconstruction')
        if not groups or groups[-1]['status']!=state:
            if groups:need('unknown'in (state,groups[-1]['status']),'conflicting boundary')
            groups.append(dict(left_mm=a,right_mm=b,status=state,chords=t['chords'],leaves=1))
        else:
            groups[-1]['right_mm']=b
            groups[-1]['chords']+=t['chords']
            groups[-1]['leaves']+=1
    need(end==PITCHES[last],'closed interval')
    return groups


def sample_test(field,points=PITCHES):
    """Compare direct and range-reduced channel formulae on the wavelength grid."""
    err=[]
    for mm in points:
        C,_=protected(mm)
        diff=float(np.max(abs(field(mm)-C)))
        need(diff<2.e-7,'range-reduced covariance')
        err.append(diff)
    return max(err)


def records(folder):
    for a in PITCHES[:-1]:
        yield from json.loads((folder/f'cells-{a:04d}.json').read_bytes())


def table(rows):
    stream=io.StringIO()
    w=csv.DictWriter(stream,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    destination=args.output or HERE
    base=Field()
    print('Largest covariance difference',sample_test(base))
    if args.output:
        destination.mkdir(parents=True)
        for left in PITCHES[:-1]:
            block=list(partition(base,left,left+25))
            path=destination/f'cells-{left:04d}.json'
            with path.open('x',encoding='utf8')as f:
                json.dump(block,f,allow_nan=False,separators=(',',':'))
            print('Left endpoint (mm)',left,'cells',len(block),flush=True)
    report=review(base,records(destination))
    data=table(report)
    text=destination/'intervals.csv'
    if args.output:text.write_text(data,encoding='utf8')
    else:need(text.read_text('utf8')==data,'continuous classification')
    print(data)
