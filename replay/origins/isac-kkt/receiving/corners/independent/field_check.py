"""Independent receiver-side contraction and direct Cartesian derivatives.

The MATLAB routine propagates fields to each destination before applying W.
Here the two-hop link is combined through a two-row matrix at the receiver.
Only the raw input loader and its high-precision side test are shared.
"""
import math
import numpy as np

from angle_inputs import bearings,check_signs,require


def panel(packet,j):
    cfg = packet['cfg']
    k = int(cfg[2])
    raw = packet['sample']
    shape = (6,6) if j else tuple(map(int,cfg[:2]))
    m,n = shape
    row = np.tile(np.arange(m)-(m-1)/2,n)
    col = np.repeat(np.arange(n)-(n-1)/2,m)
    angles = [tuple(map(float,bearings(raw,k,j,i))) for i in range(2*k+68)]
    a,e = (np.asarray(angles)*np.pi).T
    rays = np.column_stack((np.cos(a)*np.cos(e),np.sin(a)*np.cos(e),np.sin(e)))
    gains = raw[8*j*k:8*(j+1)*k].reshape(k,8)
    taps = (gains[:,4:6]-1j*gains[:,6:])/(200 if j else 20)
    return rays,taps,row,col


def basis(r):
    (sx,sy,sz),(cx,cy,cz) = np.sin(r),np.cos(r)
    a = np.array([cy,sx*sy,-cx*sy])
    b = np.array([0.,cx,sx])
    n = np.array([sy,-sx*cy,cx*cy])
    x,y = cz*a+sz*b,cz*b-sz*a
    db = np.array([0.,-sx,cx])
    return x,y,n,((cz*sy*b+sz*db,cz*db-sz*sy*b,-cy*b),
                  (-cz*n,sz*n,a),(y,-x,np.zeros(3)))


def response(row,r,exponent,j,derivatives,signs):
    rays,taps,u,v = row
    k = len(taps)
    x,y,n,slopes = basis(r)
    c = rays@n
    pos = c>0.
    for key,value in signs.items():
        if key[0]==j+1:
            pos[key[1]-1] = value
    peak = math.sqrt(2*(1+exponent))
    gain = np.maximum(0.,c) if exponent else pos
    phase = np.outer(rays@x,u)+np.outer(rays@y,v)+200*j*rays[:,0,None]
    wave = peak*np.exp(-1j*np.pi*phase)

    def collect(z):
        users = np.einsum('kp,kpm->km',taps,z[:2*k].reshape(k,2,-1))
        return np.vstack((users,z[2*k:-2])),z[-2:]

    fields = [collect(wave*gain[:,None])]
    edges = []
    if derivatives:
        jac = []
        for dx,dy,dn in slopes:
            dc = rays@dn
            jac.append(dc)
            speed = np.outer(rays@dx,u)+np.outer(rays@dy,v)
            dg = dc*pos if exponent else np.zeros_like(dc)
            fields.append(collect(wave*(dg[:,None]-1j*np.pi*speed*gain[:,None])))
        for t in np.flatnonzero(abs(c)<=2.e-6):
            edges.append([j+1,t+1,c[t],pos[t],*(a[t] for a in jac)])
    return fields,c,pos,edges


def receiver(packet,geometry,r,signs=None):
    """F maps transmitted streams to received amplitudes, Y=F@W."""
    cfg = packet['cfg']
    k = int(cfg[2])
    rho = cfg[5]
    w = packet['w']
    enabled = cfg[7]>=0
    want = signs is not None
    panels = [response(row,r[3*j:3*j+3],int(cfg[3]),j,want,signs or {})
              for j,row in enumerate(geometry)]
    bs = panels[0][0]
    F,H = bs[0]
    if enabled:
        ris = panels[1][0]
        R,L = ris[0]
        tail = packet['sample'][-4:]
        beta = (tail[:2]-1j*tail[-2:])/20
        Rphi = R*packet['phase'].conj()
        S = Rphi@L.conj().T
        T = beta[:,None]*H
        F = F+S@T
    y = F@w
    power = y.real**2+y.imag**2
    p = power[k:].sum(axis=1)
    d = np.zeros(66)
    d[[40,57]] = 1.
    A,B = d@p,p@p
    inv = A/B if B>1.e-20 else 0.
    nmse = 1.-.5*A*inv
    # Include every stream in each user's total received power.
    signal = np.diag(power[:k])
    total = power[:k].sum(axis=1)+.001
    noise = total-signal
    rate = np.log2(total/noise).sum()
    c = np.concatenate([z[1] for z in panels])
    positive = np.concatenate([z[2] for z in panels])
    out = dict(rate=rate,nmse=nmse,utility=rate-rho*nmse,inv=inv,overlap=A,square=B,
               cosine=min(abs(c)),rays=c,signs=positive)
    if not want:
        return out

    # d(rate)/d|y|^2 by differentiation of log(total)-log(interference).
    cost = np.zeros_like(power)
    cost[:k] = (1./total-1./noise)[:,None]/np.log(2.)
    cost[np.arange(k),np.arange(k)] += 1./noise/np.log(2.)
    cost[k:] = (rho*inv*(d-inv*p))[:,None]
    floor = np.zeros_like(power)
    floor[k:] = d[:,None]
    turns = []
    for dF,dH in bs[1:]:
        turns.append((dF+S@(beta[:,None]*dH) if enabled else dF)@w)
    if enabled:
        for dR,dL in ris[1:]:
            dS = (dR*packet['phase'].conj())@L.conj().T+Rphi@dL.conj().T
            turns.append((dS@T)@w)
    def gradient(coeff):
        gy = 2.*y*coeff
        beam = (F.conj().T@gy)*math.sqrt(10.**((cfg[4]-30.)/10.))
        raw = np.vstack((beam.real,beam.imag)).ravel(order='F')
        phi = []
        if enabled:
            incoming = L.conj().T@(T@w)
            phi = np.einsum('qs,qr,rs->r',gy.conj(),Rphi,incoming).imag/6
        axes = np.zeros(6)
        axes[:len(turns)] = [np.vdot(gy,d).real for d in turns]
        return np.r_[raw,phi,axes]
    g = gradient(cost)
    v = np.vstack((w.real,w.imag)).ravel(order='F')/np.linalg.norm(w)
    beam = g[:len(v)]
    out.update(v=v,gradient=g,targetGradient=gradient(floor),
               phase_residual=np.linalg.norm(g[len(v):-6]),
               w_residual=np.linalg.norm(beam-v*max(0.,v@beam)),
               edges=np.array([e for p in panels for e in p[3]]).reshape(-1,7))
    return out


class Replay:
    """Check all applied controls and both signs of both coordinate tests."""
    def __init__(self):
        self.errors = {}
        self.border = 0
        self.unresolved = 0
        self.attempts = 0
        self.states = 0
        self.valid = 0
        self.bridge = None

    def close(self,name,x,y,eps=1.e-7,relative=False):
        a,b = np.asarray(x,float),np.asarray(y,float)
        require(a.shape==b.shape,name+' shape')
        if not a.size:
            return
        gap = abs(a-b)
        if relative:
            gap = gap/np.maximum(np.maximum(abs(a),abs(b)),1.e-26)
        err = float(np.max(gap))
        require(err<eps,f"{name} mismatch {err} in control {self.states}")
        self.errors[name] = max(self.errors.get(name,0.),err)

    def validate(self,packet,row,probes,prices,contacts,proof):
        i = packet['number']
        self.states += 1
        require(i==self.states,'consecutive replay')
        cfg,r = packet['cfg'],packet['angles']
        k = int(cfg[2])
        geometry = [panel(packet,j) for j in range(1+int(cfg[7]>=0))]
        lim = np.repeat(np.maximum(cfg[6:8],0.),3)*(np.pi/180)
        signed = check_signs(packet['sample'],cfg,r)
        signs = {(int(j),int(t)):d>0. for j,t,d in signed}
        require(signs=={(int(a['panel']),int(a['column'])):bool(int(a['sign'])) for a in contacts},
                'high-precision center orientations')
        center = receiver(packet,geometry,r,signs)
        for name in ('rate','nmse','utility','cosine','square','overlap','inv',
                     'w_residual','phase_residual'):
            scale = name in ('inv','overlap','square')
            self.close(name,center[name],row[name],1.e-6 if scale else 1.e-7,scale)
        self.close('angles',center['gradient'][-6:],[row['derivative_'+str(j)] for j in range(1,7)])
        require(center['overlap']>1.e-14 and center['square']>1.e-20 and
                (cfg[3] or center['cosine']>1.e-9),'accepted center')
        if cfg[7]<0:
            a = float(min(abs(center['rays'][2*k+66:])))
            self.bridge = a if self.bridge is None else min(a,self.bridge)
        self.check_normals(center,r,lim,prices,proof)
        for p in probes:
            self.attempts += 1
            index = int(p['axis'])
            d = abs(index)-1
            mag = 2.e-7 if p['test']=='micro' else np.pi/18000.
            x = r.copy()
            x[d] = np.clip(r[d]+np.sign(index)*mag,-lim[d],lim[d])
            trial = receiver(packet,geometry,x)
            self.close('probe_cosine',trial['cosine'],p['min_abs_cosine'],1.e-14)
            self.close('probe_overlap',trial['overlap'],p['overlap'],1.e-6,True)
            moved = x[d]!=r[d]
            valid = bool(moved and trial['overlap']>1.e-14 and trial['square']>1.e-20 and
                         (cfg[3] or trial['cosine']>1.e-9))
            require(valid==bool(int(p['valid'])),f'probe admission for {i}')
            if valid:
                self.valid += 1
                self.close('valid_change',trial['utility']-center['utility'],p['utility_change'],1.e-8)
                # An almost tangent unused ray may carry a numerically unstable
                # side label. A crossing must agree when it is unambiguous.
                changed = center['signs']!=trial['signs']
                ambiguous = abs(trial['rays'])<=4.e-15
                if np.any(ambiguous) and not np.any(changed & ~ambiguous):
                    self.border += 1
                    self.unresolved += int(bool(np.any(changed))!=bool(int(p['switch'])))
                else:
                    require(bool(np.any(changed))==bool(int(p['switch'])),'probe crossing')

    def check_normals(self,center,r,lim,prices,proof):
        expected = {}
        for j,t,c,pos,*dc in center['edges']:
            j,t = int(j),int(t)
            if lim[3*j-3]:
                expected[j,t] = ((1.-2.*pos)*np.array(dc),c)
        for k in np.flatnonzero((lim>0.) & (abs(r)>=lim)):
            wall = np.sign(r[k])
            expected[1+k//3,-1-k%3] = (np.eye(3)[k%3]*wall,wall)
        require(len(prices)==len(expected),'all visible-side normals')
        for p in prices:
            normal,value = expected.pop((int(p['panel']),int(p['column'])))
            self.close('normals',normal,[p['nx'],p['ny'],p['nz']],1.e-14)
            self.close('offsets',value,p['cosine_or_wall'],1.e-14)
        if proof:
            self.close('angles_center',r,proof['angles'],1.e-16)
            self.close('limits',lim,proof['limits'],1.e-16)
            self.close('edges',center['edges'],np.asarray(proof['edges']).reshape(-1,7),1.e-14)
            for key in ('gradient','v','targetGradient'):
                if key in proof:
                    self.close(key,center[key],proof[key])

    def result(self):
        return dict(states=self.states,attempts=self.attempts,valid=self.valid,
                    possible_contact_switches=self.border,ambiguous_switch_disagreements=self.unresolved,
                    min_unused_bridge_cosine=self.bridge,maximum_errors=self.errors)
