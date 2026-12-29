"""Independent reconstruction for two selected MIS sensing states and one cap control.

Coordinate order is row-major for the two apertures and for all 25 shifts.
Angles are in degrees. The field maps have axes (target, elevation, azimuth).
"""
from pathlib import Path
import json
import math
import numpy as np
from census import HEADER, load, require

HERE = Path(__file__).resolve().parent
TARGET_EL = np.repeat([30.,50.,70.], 3)
TARGET_AZ = np.tile([0.,45.,90.], 3)
BETA2 = 10.**(-73.88 / 10.)
NOISE = 1.
SHIFT = np.arange(25)
R, C = np.divmod(SHIFT, 5)
IX = ((R[:,None,None]+np.arange(16)[None,:,None])*20
      + C[:,None,None]+np.arange(16)[None,None,:]).reshape(25,256)
SETTINGS = dict(reference_echo_db=-73.88, reference_echo_unit='inverse_watt',
    reference_echo_noise_domain='raw_per_PRI', effective_reference_gain_factor=1,
    power_dbm=30, spacing_over_wavelength=1/3, incidence_direction_cosines=[0,0],
    rcg_max_iterations=4000, outer_iterations=30, feasibility_tolerance=1e-6, number_of_starts=6000)


def close(a,b,name,tol=2e-9):
    a,b = np.asarray(a),np.asarray(b)
    require(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all()
            and np.max(np.abs(a-b)/(1+np.abs(b)))<=tol, 'numerical mismatch: '+name)


def responses(el,az):
    elevation,azimuth = np.deg2rad(el),np.deg2rad(az)
    w = 2j*np.pi/3*np.sin(elevation)[...,None]
    x = np.exp(w*np.cos(azimuth)[...,None]*np.arange(20))
    y = np.exp(w*np.sin(azimuth)[...,None]*np.arange(20))
    return x,y


def aperture(z):
    def vec(key,n):
        p = z['state'][key]
        v = np.asarray(p['real'])+1j*np.asarray(p['imag'])
        require(v.shape==(n,) and np.isfinite(v).all() and np.max(abs(abs(v)-1))<=32*np.finfo(float).eps,
                'invalid phase')
        return v
    phi,theta = vec('phi',400),vec('theta',256)
    panel = np.broadcast_to(phi,(25,400)).copy()
    panel[SHIFT[:,None],IX] *= theta
    X = np.asarray(z['state']['X'])
    require(X.shape==(9,25) and np.min(X)>=-32*np.finfo(float).eps
        and np.max(abs(X.sum(1)-1))<=32*np.finfo(float).eps,'invalid simplex')
    col = X.argmax(1)
    require(np.array_equal(np.eye(25)[col],z['metrics']['binary_schedule']), 'column tie or schedule mismatch')
    return panel,X,col


def projection(v):
    order = np.sort(v,axis=1)[:,::-1]
    thresholds = (np.cumsum(order,axis=1)-1) / np.arange(1,26)
    return np.maximum(v-np.max(thresholds,axis=1,keepdims=True),0.)


def evaluate(z):
    """Compute the relaxed Lagrangian gradient directly in angle coordinates."""
    panel,X,col = aperture(z)
    lam = np.asarray(z['metrics']['multipliers'])
    eta = z['state']['eta']
    require(lam.shape==(9,) and np.isfinite(lam).all() and np.isfinite(eta),'invalid dual or eta')
    x,y = responses(TARGET_EL,TARGET_AZ)
    steering = (x[:,:,None]*y[:,None,:]).reshape(9,400)
    terms = steering[:,None,:]*panel[None,:,:]
    field = terms.sum(2)
    power = abs(field)**2
    echo = BETA2*power**2
    interference = np.ones((9,9))-np.eye(9)
    den = NOISE + interference@echo
    ratio = echo/den
    q = eta - (X*ratio).sum(1)
    binary = ratio[np.arange(9),col]
    metric = dict(eta=eta,min_relaxed_metric=float(eta-max(q)),min_binary_metric=float(min(binary)),
                  maximum_constraint=float(max(q)))
    for k,v in metric.items():
        close(v,z['metrics'][k],k)
    # The derivative of the echo w.r.t. the angle of an aperture term
    # is -4 beta^2 |field|^2 Im(conj(field)*term). A second-layer
    # angle contributes to the same term at its shifted location.
    d_echo = (-4*BETA2*power[:,:,None])*np.imag(np.conj(field[:,:,None])*terms)
    d_ratio = (d_echo - ratio[:,:,None]*np.einsum('ik,kup->iup',interference,d_echo))/den[:,:,None]
    g = -np.einsum('i,iu,iup->up',lam,X,d_ratio)
    d_phi = np.sum(g,axis=0)
    d_theta = np.sum(g[SHIFT[:,None],IX],axis=0)
    d_X = X-projection(X+lam[:,None]*ratio)
    g_eta = math.fsum(lam)-1
    stationarity = float(np.linalg.norm(np.r_[d_phi,d_theta,d_X.ravel(),g_eta]))
    kkt = dict(stationarity=stationarity,primal=max(0.,float(max(q))),
               dual=max(0.,float(-min(lam))),complementarity=float(max(abs(lam*q))))
    return dict(**metric,**kkt,placements_one_based=(col+1).tolist(),
                by_target=binary.tolist(),denominators=den[np.arange(9),col].tolist())


def patterns(z,info):
    """Compute every point without allocating a 32851 x 400 steering matrix."""
    panel,_,col = aperture(z)
    el,az = np.meshgrid(np.arange(91),np.arange(-180,181),indexing='ij')
    x,y = responses(el.ravel(),az.ravel())
    raw = []
    for surface in panel[col]:
        field = np.sum((x@surface.reshape(20,20))*y,axis=1)
        raw.append(abs(field.reshape(91,361))**2)
    raw = np.asarray(raw)
    gain = raw/np.max(raw,axis=(1,2),keepdims=True)
    sinr = BETA2*raw**2/np.asarray(info['denominators'])[:,None,None]
    close(sinr[np.arange(9),TARGET_EL.astype(int),TARGET_AZ.astype(int)+180],
          info['by_target'],'grid on targets')
    require(np.min(gain)>=0 and np.max(gain)<=1 and np.isfinite(sinr).all(),'nonfinite or out-of-range pattern')
    return gain,sinr


def verify_state(z,row):
    info = evaluate(z)
    record = dict(zip(HEADER,row,strict=True))
    require(z['original_start']==record['start'] and int(z['combined'])==record['combined']
            and int(z['final_kkt'])==record['kkt'],'ID and gates')
    for key,src in [('stationarity','stationarity'),('primal','primal'),('dual','dual'),
                    ('complementarity','complementarity'),('eta','eta'),
                    ('min_relaxed_metric','relaxed'),('min_binary_metric','binary')]:
        close(info[key],record[src],key,2e-11)
    passed = info['stationarity']<record['epsilon'] and max(info[key] for key in ('primal','dual','complementarity'))<=1e-6
    require(passed==z['final_kkt'],'independent final certificate')
    steps = z['history']
    require(len(steps)==record['inner_stops']==30,'missing stop')
    require(all(s['step']==i and len(s['q'])==9 and 0<=s['stored_entries']<=4000
                and 0<s['tolerance'] and s['norm']>=0 for i,s in enumerate(steps,1)), 'history')
    close(steps[-1]['eta'],info['eta'],'history eta')
    close(max(steps[-1]['q']),info['maximum_constraint'],'history feasibility')
    caps = [s['step'] for s in steps if s['reason']=='iteration_cap']
    require(len(caps)==record['cap_exits'] and all(steps[i-1]['stored_entries']==4000 for i in caps),'cap count')
    require(all(s['norm']<=s['tolerance'] for s in steps)==z['all_inner'],'stop tolerance')
    failures = [s['step'] for s in steps if s['reason'] not in ('iteration_cap','gradient_tolerance')]
    require(len(failures)==z['inner_failure_exits'],'inner failure count')
    info['cap_steps'] = caps
    info['missed_inner_tests'] = [s['step'] for s in steps if s['norm']>s['tolerance']]
    return info


def verify(folder=HERE):
    data = json.loads((folder/'selections.json').read_text('utf8'))
    require(data['settings']==SETTINGS,'changed physical settings')
    rows = {l:load(l,folder) for l in ('python','matlab')}
    expected = json.loads((folder/'fields.json').read_text('utf8'))
    for key,lang in [('851','python'),('3072','matlab'),('5455','matlab')]:
        z = data['states'][key]
        require(z['language']==lang,'selection language')
        info = verify_state(z,rows[lang][int(key)-1])
        if key!='5455':
            gain,sinr = patterns(z,info)
            info.update(gain_sum=gain.sum((1,2)).tolist(),sinr_sum=sinr.sum((1,2)).tolist(),
                        peak_sinr=sinr.max((1,2)).tolist())
        require(set(info)==set(expected['results'][key]),'result keys')
        for k,v in info.items():
            old = expected['results'][key][k]
            if k in ('cap_steps','missed_inner_tests','placements_one_based'):
                require(v==old,'discrete field: '+k)
            else:
                close(v,old,k)
        print(lang, key, 'min binary SINR',round(info['min_binary_metric'],7),'cap steps',info['cap_steps'],
              'missed inner tests',info['missed_inner_tests'])
    return True


if __name__=='__main__':
    verify()
