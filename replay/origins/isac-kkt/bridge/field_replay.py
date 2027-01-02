"""Independent forward scoring from the numerical input table.

Construct the two global arrays explicitly. No Scene, aperture cache,
beam update or solver metric enters these scores.
"""
from dataclasses import dataclass

import numpy as np

from bridge_model import PRIMARY, DRAWS, need, CASES, controls

K = 2
GRID = [(az,el) for az in range(-180,181,36) for el in range(-45,46,18)]
WANTED = np.array([int(q in ((36,27),(144,9))) for q in GRID])
WAVE = .1
CARRIER = 2*np.pi/WAVE


def vectors(bearing,height):
    c = np.cos(height)
    return np.stack((c*np.cos(bearing),c*np.sin(bearing),np.sin(height)),axis=-1)


def paths(x):
    return vectors((2*x[...,0]-1)*np.pi,(2*x[...,1]-1)*(np.pi/3))


def rotation(angle):
    n = len(angle)
    q = np.broadcast_to(np.eye(3),(n,3,3))
    for j,alpha in enumerate(angle.T):
        a,b = (j+1)%3,(j+2)%3
        v = np.tile(np.eye(3),(n,1,1))
        v[:,a,a] = v[:,b,b] = np.cos(alpha)
        v[:,a,b],v[:,b,a] = -np.sin(alpha),np.sin(alpha)
        q = q@v
    return q


def array(sample,side,angle,b,mirror):
    n,pitch = len(sample),(2 if side==0 else 6)
    cells = np.array([[x,y,0] for y in range(pitch) for x in range(pitch)],float)
    cells[:,:2] -= (pitch-1)/2
    center = np.array([10.*side,0.,0.])
    Q = rotation(angle)
    pos = (WAVE/2)*cells@Q.swapaxes(1,2)+center
    # Raw columns 17..32 and 33..48 each describe two users with two taps.
    info = sample[:,17+16*side:33+16*side].reshape(n,2,8)
    u = paths(info[:,:,:4].reshape(n,4,2))
    gain = (info[:,:,4:6]+1j*info[:,:,6:])*(.05 if not side else .005)
    sensor = vectors(*np.radians(np.array(GRID)).T)
    sensor = np.broadcast_to(sensor,(n,len(sensor),3))
    cross = paths(sample[:,49:57].reshape(n,2,2,2)[:,:,side])
    if side and mirror:
        cross[:,:,:2] *= -1
    dirs = np.concatenate((u,sensor,cross),axis=1)
    z = np.einsum('nij,nj->ni',dirs,Q[:,:,2])
    amplitude = np.where(z>0,np.sqrt(2*(b+1))*(z if b else 1.),0.)
    response = amplitude[:,None,:]*np.exp(1j*CARRIER*(pos@dirs.swapaxes(1,2)))
    users = (response[:,:,:4].reshape(n,pitch**2,2,2)*gain[:,None,:,:]).sum(3)
    cols = np.concatenate((users,response[:,:,4:-2]),axis=2)
    return cols,response[:,:,-2:],z,CARRIER*(cross@center)


@dataclass
class Arrays:
    h: np.ndarray
    g: np.ndarray
    b: np.ndarray
    d: np.ndarray
    gain: np.ndarray
    bs: np.ndarray
    ris: np.ndarray
    center: np.ndarray

    def parts(self,sign):
        weight = self.gain
        if sign=='C':
            weight = weight*np.exp(-2j*self.center)
        if sign=='off':
            weight = weight*0.
        e = self.d.conj() if sign=='H' else self.d
        return (self.b*weight[:,None,:])[:,:,:,None]*e.swapaxes(1,2)[:,None,:,:]

    def bridge(self,sign):
        return self.parts(sign).sum(2)

    def field(self,sign,phase):
        return self.h+(self.bridge(sign)*phase[:,None,:])@self.g

    def visible(self):
        return (self.bs[:,-2:]>0)&(self.ris[:,-2:]>0)


def bank(ids=DRAWS):
    raw = np.loadtxt(PRIMARY/'draws/m4k2.csv',delimiter=',')
    need(raw.shape==(100,61) and np.array_equal(raw[:,0],DRAWS),'channel data')
    return raw[np.asarray(ids)-1]


def arrays(raw,angles,b,mirror=False):
    h,B,z,_ = array(raw,0,angles[:,:3],b,False)
    g,D,q,base = array(raw,1,angles[:,3:],b,mirror)
    tap = .05*(raw[:,57:59]+1j*raw[:,59:61])
    return Arrays(h,g,B,D,tap,z,q,base)


def score(w,f):
    energy = np.abs(f.conj().swapaxes(1,2)@w)**2
    signal = np.stack((energy[:,0,0],energy[:,1,1]),axis=1)
    noise = np.stack((energy[:,0,1:].sum(1),energy[:,1,0]+energy[:,1,2:].sum(1)),axis=1)+.001
    rate = np.log2(1.+signal/noise).sum(1)
    pattern = energy[:,2:].sum(2)
    total = (pattern*pattern).sum(1)
    overlap = pattern@WANTED
    inv = np.divide(overlap,total,out=np.zeros_like(total),where=total>0.)
    nmse = ((pattern*inv[:,None]-WANTED)**2).sum(1)/2.
    good = (overlap>1.e-14)&(total>1.e-20)&(inv>0.)
    # The limiting error at zero overlap cannot supply a feasible design.
    return dict(rate=rate,nmse=nmse,utility=rate-10.*nmse,guard=good,
                overlap=overlap,inv=inv,finite=overlap>0.,pattern=pattern)


def metrics(a,sign,w,p):
    return score(w,a.field(sign,p))


def discrepancy(left,right,p,q):
    gap = left*p[:,None,:]-right*q[:,None,:]
    return np.linalg.norm(gap,axis=(1,2))


def reflected(a,sign,p):
    return (a.bridge(sign)*p[:,None,:])@a.g


def field_floor(source,target,g,p):
    """Dual witness against *all* passive rephasings, for a fixed pose.

    z is only a trial vector. The final inequality uses A^H z explicitly
    and does not depend on rank decisions or a converged least-squares fit.
    The domain |q_i|<=1 includes every allowed unit-modulus command.
    """
    y = (source*p[None,:]@g).ravel()
    A = (target[:,None,:]*g.T[None,:,:]).reshape(len(y),-1)
    scale = np.linalg.norm(y)
    if scale==0:
        return 0.,0.
    candidate = np.linalg.lstsq(A,y,rcond=1.e-10)[0]
    z = y-A@candidate
    size = np.linalg.norm(z)
    if size<scale*1.e-10:
        return 0.,scale
    z /= size
    residual = np.vdot(z,y).real-abs(A.conj().T@z).sum()
    return max(0.,float(residual)),scale


def verify_endpoint(obj):
    case = CASES[obj['number']]
    need(obj['version']==1 and obj['case']==case.title and obj['setup']==case.point.vector(),
         'case configuration')
    ids = obj['seeds']
    need(tuple(ids)==DRAWS,'ordered paired draws')
    raw = bank(ids)
    w,p,r = controls(obj)
    need(len(w)==len(ids),'full state count')
    a = arrays(raw,r,case.b,case.mirror)
    info = metrics(a,case.sign,w,p)
    need(np.all(info['guard']),'strict overlap guard')
    limits = np.radians(np.repeat([case.point.bs,case.point.ris or 0],3))
    error = dict(power=float(abs((abs(w)**2).sum((1,2))-1.).max()),
                 modulus=float(abs(abs(p)-1.).max()),
                 angle=float(np.maximum(abs(r)-limits,0.).max()))
    need(max(error.values())<1.e-9,'physical feasibility')
    for key in ('utility','rate','nmse','overlap','inv'):
        diff = abs(info[key]-obj['end'][key])
        if key in ('overlap','inv'):
            diff /= np.maximum(1.,abs(info[key]))
        error[key] = float(diff.max())
    need(max(error.values())<1.e-7,'independent physical check')
    e = obj['end']
    m = np.maximum.reduce([e['precoder'],e['phases'],e['rotation']])
    need(np.isfinite(m).all() and np.array_equal(m<=1.e-5,
         np.array(obj['trust']['reason'])=='residual'),'solver status')
    stages = [np.array(arr) for arr in (obj['ao']['first'],obj['ao']['seeded'],
              obj['ao']['utility'],obj['joint']['utility'],e['utility'])]
    need(min(float(np.min(x-y)) for x,y in zip(stages[1:],stages)) >= -1.e-8,
         'stage progression')
    return case,(w,p,r),a,info,error
