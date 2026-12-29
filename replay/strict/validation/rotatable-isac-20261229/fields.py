"""Independent fixed-state ISAC fields in a rotated local frame.

The local direction is R^T d. Euler derivatives use world-space rotation
axes and cross products. Back-face samples retain the zero-gain branch.
No optimizer, cached response or historical derivative is called here.
"""
import math
from pathlib import Path
import json
import numpy as np

HERE=Path(__file__).resolve().parent
SCHEMES=('Rot-BS & Rot-RIS','Rot-BS & Fix-RIS','Fix-BS & Rot-RIS',
         'Fix-BS & Fix-RIS','Rot-BS & No-RIS','Fix-BS & No-RIS')


def need(ok,what):
    if not ok:
        raise ValueError(what)


def load(name):
    return json.loads((HERE/name).read_text('utf8'))


def unpack(state):
    return (np.array(state['w_re'])+1j*np.array(state['w_im']),
            (np.array(state['theta_re'])+1j*np.array(state['theta_im'])).ravel(),
            np.asarray(state['rotation']).ravel())


def limits(name):
    need(name in SCHEMES,'scheme')
    return np.repeat([name.startswith('Rot-BS'),name.endswith('Rot-RIS')],3)*math.pi/2


def frame(angles):
    a,b,c=angles
    x,y,z=np.cos([a,b,c])
    u,v,w=np.sin([a,b,c])
    # Columns for Rx Ry Rz and generator axes for x, y, z in the world frame.
    rot=np.array([[y*z,-y*w,v],
                  [x*w+u*v*z,x*z-u*v*w,-u*y],
                  [u*w-x*v*z,u*z+x*v*w,x*y]])
    axes=np.array([[1.,0.,0.],[0.,x,u],rot[:,2]])
    return rot,axes


def manifold(c,side,angle,d):
    rot,axes=frame(angle)
    site=np.asarray(c[side+'_center'])
    aperture=np.asarray(c[side+'_coordinates'])
    dirs=np.asarray(d).reshape((-1,3))
    local=dirs@rot
    # An increment of the array is an inverse increment of all world directions.
    dlocal=np.cross(dirs[:,None,:],axes[None,:,:])@rot
    phase=(aperture@local.T+(dirs@site)[None,:])*(2*math.pi/c['wavelength'])
    dphase=np.einsum('nv,djv->ndj',aperture,dlocal)*(2*math.pi/c['wavelength'])
    scale=c['maximum_gain']**.5
    exponent=c['directivity_exponent']/2
    mask=local[:,2]>0
    gain=np.zeros(len(dirs))
    gain[mask]=scale*local[mask,2]**exponent
    derivative=np.zeros((len(dirs),3))
    if exponent:
        derivative[mask]=exponent*gain[mask,None]/local[mask,2,None]*dlocal[mask,:,2]
    osc=np.exp(1j*phase)
    resp=osc*gain
    grad=osc[:,:,None]*derivative[None,:,:]+1j*resp[:,:,None]*dphase
    return resp,grad,local[:,2]


def paths(c,r,ris=True):
    k=len(c['noise'])
    p=c['paths_per_link']
    a=len(c['desired_pattern'])
    q=k*p
    def response(side,starts,ends,cross,angle):
        direct=np.array(c[starts+'_directions']).reshape(-1,3)
        dirs=np.vstack((direct,c[ends+'_directions'],c[cross+'_directions']))
        coeff=np.asarray(c[starts+'_gain_re'])+1j*np.asarray(c[starts+'_gain_im'])
        v,d,margin=manifold(c,side,angle,dirs)
        factors=np.zeros((q+a,k+a),complex)
        factors[np.arange(q),np.arange(q)//p]=coeff.ravel()
        factors[q:,k:]=np.eye(a)
        return (v[:,:q+a]@factors,np.einsum('hij,il->hlj',d[:,:q+a],factors),
                v[:,q+a:],d[:,q+a:],margin)

    h,dh,b,db,tb=response('bs','bu','bt','br',r[:3])
    g,dg,v,dv,tr=response('ris','ru','rt','rb',r[3:])
    taps=np.asarray(c['br_gain_re'])+1j*np.asarray(c['br_gain_im'])
    if not ris:
        taps=np.zeros_like(taps)
    link=(b*taps)@v.conj().T
    dl=np.concatenate((np.einsum('mpj,p,np->mnj',db,taps,v.conj()),
                       np.einsum('mp,p,npj->mnj',b,taps,dv.conj())),axis=2)
    return h,dh,g,dg,link,dl,np.r_[tb,tr]


def effective(base,theta):
    h,dh,g,dg,b,db,_=base
    cascade=g*theta[:,None]
    field=h+b@cascade
    deriv=np.einsum('mni,nl->mli',db,cascade)
    deriv[:,:,:3]+=dh
    deriv[:,:,3:]+=np.einsum('mn,n,nli->mli',b,theta,dg)
    return field,deriv


def evaluate(c,name,state,iota=None,base=None):
    w,t,r=unpack(state)
    k=len(c['noise'])
    pd=np.asarray(c['desired_pattern'])
    need(w.shape==(len(c['bs_coordinates']),k+len(c['bs_coordinates'])) and
         t.shape==(len(c['ris_coordinates']),) and r.shape==(6,), 'state dimensions')
    if base is None:
        base=paths(c,r,'No-RIS' not in name)
    f,jac=effective(base,t)
    y=f.conj().T@w
    p=y.real*y.real+y.imag*y.imag
    off=p[:k].copy()
    signal=off.diagonal().copy()
    np.fill_diagonal(off,0.)
    interference=off.sum(axis=1)+np.asarray(c['noise'])
    sinr=signal/interference
    rate=np.log1p(sinr).sum()/math.log(2)
    pattern=p[k:].sum(axis=1)
    if iota is None:
        overlap=pattern@pd
        need(overlap>c['iota_denominator_epsilon'],'undefined amplitude, zero overlap')
        iota=(pattern@pattern)/overlap
    need(np.isfinite(iota) and iota>0,'amplitude')
    residual=pattern/iota-pd
    energy=pd@pd
    nmse=(residual@residual)/energy
    utility=rate-c['rho']*nmse
    # Derivatives with respect to stream powers. Omitting the desired stream
    # before summing avoids subtraction in both the SINR and its derivative.
    z=1/(math.log(2)*(interference+signal))
    weights=np.empty_like(p)
    weights[:k]=(-sinr*z)[:,None]
    np.fill_diagonal(weights[:k],z)
    weights[k:]=(-2*c['rho']*residual/(energy*iota))[:,None]
    dy=2*y*weights
    gw=f@dy
    gf=w@dy.conj().T
    gt=np.sum((base[4].conj().T@gf)*base[2].conj(),axis=1)
    angle=np.imag(t.conj()*gt)
    gr=np.einsum('ml,mli->i',gf.conj(),jac).real
    return dict(utility=float(utility),rate=float(rate),nmse=float(nmse),
                iota=float(iota),pattern=pattern,sinr=sinr,interference=interference,
                field=f,gw=gw,gt=gt,angle=angle,gr=gr)


def endpoint(c,name,state):
    w,t,r=unpack(state)
    limit=limits(name)
    out=evaluate(c,name,state)
    power=float(np.vdot(w,w).real)
    unit=float(max(abs(abs(t)-1)))
    violation=float(np.maximum(abs(r)-limit,0.).max())
    need(power<=c['power']+1e-7 and unit<=1e-7 and violation<=1e-7,'physical constraint')
    err={}
    for k in ['utility','rate','nmse','pattern','sinr','iota']:
        x,y=np.asarray(state[k]),np.asarray(out[k])
        need(x.shape==y.shape and np.isfinite(x).all() and np.isfinite(y).all(),('field',k))
        err[k]=float(np.max(abs(x-y)/np.maximum(1,abs(x))))
    need(max(err.values())<1e-7,'saved fields')
    # This is a final joint diagnostic, with iota recomputed. An inner block
    # can satisfy its own stopping rule before the other blocks are updated.
    grad=out['gr'].copy()
    grad[(r>=limit)&(grad>0)]=0
    grad[(r<=-limit)&(grad<0)]=0
    pg=float(np.linalg.norm(grad))
    rcg=None if 'No-RIS' in name else float(np.linalg.norm(out['angle'])/np.sqrt(len(t)))
    gw=out['gw']
    mu=max(0.,float(np.vdot(w,gw).real/(2*power)))
    fw=float(np.linalg.norm(gw-2*mu*w))
    return dict(power=power,unit_error=unit,box_error=violation,
                max_scaled_field_error=max(err.values()),rate=out['rate'],nmse=out['nmse'],
                utility=out['utility'],rotation_pg=pg,phase_rms=rcg,
                w_radial_fit=mu,w_tangent_residual=fw,power_complementarity=abs(mu*(c['power']-power)))


def replay(values):
    scenes=values['scenes']
    slots=values['slots']
    need(set(scenes)=={'014','045','145','159'} and len(slots)==30,'coverage')
    required={(case,lane,s) for case in scenes for lane in (('python','matlab') if case=='014' else ('python',))
              for s in SCHEMES}
    rows=[]
    for slot in slots:
        c,lane,name=slot['case'],slot['lane'],slot['scheme']
        need((c,lane,name) in required and slot['ordinal']==SCHEMES.index(name)+1,'mismatched slot')
        required.remove((c,lane,name))
        need(slot['returned']==(slot['state'] is not None),'state availability')
        need(slot['source'] in values['sources'],'unknown source')
        row={k:slot[k] for k in ('case','lane','scheme','ordinal','returned')}
        flags=slot['stored_controls']
        if slot['returned']:
            need(type(flags['full_converged']) is bool and
                 flags['full_converged']==(flags['converged'] and flags['inner_all_converged']),'stored stop')
            row.update(endpoint(scenes[c],name,slot['state']))
        else:
            need(flags['full_converged'] is None,'no state')
        row['stored_full_stop']=flags['full_converged']
        rows.append(row)
    need(not required,'missing evidence')
    return rows


if __name__=='__main__':
    rows=replay(load('endpoints.json'))
    print('ISAC endpoint slots',len(rows),'states',sum(r['returned'] for r in rows),
          'stored complete stops',sum(r['stored_full_stop'] is True for r in rows))
