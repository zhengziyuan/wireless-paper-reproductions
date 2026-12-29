"""Independent checks for the finite-Rician Figure 10 reconstruction.

No design solver, geometry module, numerical integration routine from the
optimizer or reference curve is imported. The geometry is a reconstruction.
"""
import hashlib
import math
import numpy as np
from scipy.special import j1, jv, roots_legendre


def require(p, msg):
    if not p:
        raise ValueError(msg)


def check_close(a, b, name, atol=1e-11, rtol=1e-11):
    a, b = np.asarray(a), np.asarray(b)
    require(a.shape == b.shape and np.all(np.isfinite(a)) and np.all(np.isfinite(b)),
            name+' shape or finite domain')
    err = float(np.max(np.abs(a-b), initial=0.))
    require(np.allclose(a,b,rtol=rtol,atol=atol), f'{name} mismatch {err:g}')
    return err


def coordinates(u):
    if u == 1:
        hu = np.zeros((1,2))
    else:
        hu = np.array([(10*math.cos(i*math.tau/u),10*math.sin(i*math.tau/u)) for i in range(u)])
    feeds = np.array([(i*25000.,j*25000.) for i in (-3,-1,1,3) for j in (-3,-1,1,3)])
    order = np.argsort(np.sum(feeds**2,axis=1),kind='stable')
    return hu, feeds[order[u:]], feeds


def declared_moments(u, satellite_db):
    """Reconstruct amplitudes by range and feed offset without a channel sampler."""
    hu, nh, feeds = coordinates(u)
    ris = np.array([400.,0.])
    lam = 299792458./12e9
    thermal = 1.380649e-23*235.3*2e8
    area = 2.8
    passive = 4*math.pi*area/(lam*lam)
    k = 10.**(satellite_db/10)
    def link(points, gain):
        delta = np.asarray(points)[:,None,:]-feeds
        spacing = np.hypot(delta[:,:,0],delta[:,:,1])
        arg = (.5*math.pi/lam)*spacing/np.hypot(550000.,spacing)
        amplitude = np.ones_like(arg)
        nonzero = arg>1e-8
        z = arg[nonzero]
        amplitude[nonzero] = np.abs(.5*j1(z)/z + 36*jv(3,z)/z**3)
        distance = np.sqrt(550000.**2+np.sum(points**2,axis=1)).reshape(-1,1)
        rms = amplitude*math.sqrt(1e5*gain/thermal)*lam/(4*math.pi*distance)
        variance = rms**2/(1+k)
        return np.sqrt(k*variance)*np.exp(-1j*math.tau*distance/lam),variance
    dm,dv = link(hu,1.)
    nm,nv = link(nh,1.)
    gm,gv = link(ris[None,:],passive)
    xy = np.array([(r,c) for r in range(-2,3) for c in range(-2,3)])*math.sqrt(area)
    offset = hu-ris
    length = np.hypot(offset[:,0],offset[:,1])[:,None]
    phase_range = length+(offset@xy.T)/length
    var = area/(8*math.pi*400**2)
    rm = math.sqrt(var)*np.exp(-1j*math.tau*phase_range/lam)
    return dict(direct_mean=dm,direct_variance=dv,nhu_mean=nm,nhu_variance=nv,
                matrix_mean=gm.repeat(25,axis=0),matrix_variance=gv.repeat(25,axis=0),
                ground_mean=rm,ground_variance=np.full((u,25),var))


def draw(x,rng):
    """Draw in the declared order. Keep one shared satellite matrix across HUs."""
    def normal(name, row=None):
        mu,v = x[name+'_mean'], x[name+'_variance']
        if row is not None:
            mu,v = mu[row],v[row]
        real = rng.standard_normal(mu.shape)
        imag = rng.standard_normal(mu.shape)
        return mu + np.sqrt(v/2.)*(real+1j*imag)
    d,n,g = normal('direct'),normal('nhu'),normal('matrix')
    r = np.stack([normal('ground',i) for i in range(d.shape[0])])
    return d,n,r,g,np.exp(1j*math.tau*rng.random(25))


def validate_scenario(f, before, after, u, beta, seed=3309957):
    expected = declared_moments(u,beta)
    hu,nh,_ = coordinates(u)
    require(set(f)=={'geometry','noise','power','direct','nhu','cascade','phi0',
                     'mean_inputs','nhu_target'},'unexpected scenario fields')
    require(f['noise']==1 and f['power']==100 and
            f['geometry']['common_ground_pathloss_distance_m']==400,'power, noise or range')
    check_close(f['geometry']['hu_xy_m'], hu, 'HU')
    check_close(f['geometry']['nhu_xy_m'], nh, 'NHU')
    check_close(f['geometry']['ris_xy_m'], [400.,0.], 'RIS')
    check_close(f['nhu_target'], np.full(16-u,10**.3), 'NHU target')
    obs = f['mean_inputs']
    require(set(expected)==set(obs), 'missing channel moments')
    # Carrier phases involve ranges of more than 20 million wavelengths.
    errors={k:check_close(obs[k],v,k,atol=2e-13,rtol=4e-10) for k,v in expected.items()}
    rng = np.random.default_rng(seed)
    require(rng.bit_generator.state == before, 'wrong starting RNG')
    d,n,r,g,phase = draw(obs,rng)
    checks={'direct':d,'nhu':n,'cascade':np.einsum('um,mn->umn',r,g),'phi0':phase}
    random_errors={k:check_close(f[k],v,k,atol=2e-14,rtol=2e-14) for k,v in checks.items()}
    require(rng.bit_generator.state == after, 'wrong ending RNG')
    return dict(moment_max_abs=errors, sample_max_abs=random_errors, rng_checked=True,
                author_coordinates_recovered=False)


def reference_phases(phi0, u, seed=3309957):
    starts=[np.asarray(phi0)]
    for s in range(1,u+1):
        angles=[]
        for i in range(25):
            raw=hashlib.sha256(('%d:3309957:%d:100000:%d:%d'%(seed,u,s,i)).encode()).digest()
            angles.append((int.from_bytes(raw[:7],'big')>>4) / float(1<<52))
        starts.append(np.exp(1j*math.tau*np.array(angles)))
    return starts


def quadrature(mean, variance, n):
    """Piecewise Gauss-Legendre on the original Laplace half-line.

    For nonnegative t, the omitted matrix from t to infinity is PSD with
    trace E[exp(-t ||h||^2)]. This gives a direct finite tail bound. Compare
    two polynomial orders to diagnose the remaining discretization error.
    """
    m = np.asarray(mean,complex)
    var = np.asarray(variance,float)
    require(var.shape==m.shape and m.ndim==1 and np.min(var)>=0, 'invalid diagonal')
    energy = np.abs(m)**2
    norm = float((energy+var).sum())
    require(norm>0 and np.isfinite(norm),'zero channel')
    z,w = roots_legendre(n)
    upper = 1./norm
    lower = 0.
    result = np.zeros((len(m),len(m)),complex)
    for _ in range(72):
        t = (lower+(upper-lower)*(1+z)/2)[:,None]
        den = 1+t*var
        transform = np.prod(np.exp(-energy*t/den)/den,axis=1)
        weights = transform*w*((upper-lower)/2)
        means = m/den
        result += (means.T*weights)@means.conj()
        result[np.diag_indices(len(m))] += weights@(var/den)
        tail = float(np.prod(np.exp(-energy*upper/(1+var*upper))/(1+var*upper)))
        if tail < 2e-15:
            return result, tail
        lower,upper = upper,upper*2
    raise ArithmeticError('tail not certified')


def validate_projector(mean, variance, observed, diag):
    require(observed.shape==(len(mean),len(mean)), 'projection dimensions')
    herm = check_close(observed,observed.conj().T,'Hermitian',1e-13,0.)
    eig = np.linalg.eigvalsh(observed)
    require(eig[0]>=-5e-12 and eig[-1]<=1+5e-12, 'projection PSD or upper bound')
    tr = float(abs(np.trace(observed)-1))
    require(tr<=1e-11,'trace condition')
    if np.max(variance)>0:
        require(diag['method']=='quad_vec' and diag['quad_vec_epsabs']==diag['quad_vec_epsrel']==1e-11
                and diag['quad_vec_status']=='not_exposed_by_original_call'
                and diag['original_trace_check_passed'] is True
                and 0<=diag['quad_vec_error_estimate']<=1e-11
                and abs(diag['original_trace_residual']-tr)<=1e-13,
                'quadrature diagnostic inconsistent')
    lo,_=quadrature(mean,variance,20)
    hi,tail=quadrature(mean,variance,40)
    change=check_close(lo,hi,'integration order',2e-12,0)
    error=check_close(observed,hi,'independent integration',2e-12,0)
    return dict(hermitian_max_abs=herm, min_eigenvalue=float(eig[0]),
                max_eigenvalue=float(eig[-1]),trace_residual=tr,
                tail_bound=tail,order_delta=change,independent_max_abs=error)


def square(projectors):
    total = np.sum(projectors,axis=0)
    # E[(I-sum h h^H / ||h||^2)^2] with independent user rows.
    a = np.eye(total.shape[0])-total
    return a@a+sum(p-p@p for p in projectors)


def direct_power(x, phi, beams, no_ris):
    """Evaluate received power per stream without constructing a covariance matrix."""
    W = np.asarray(beams)
    d = x['direct_mean']
    abs_w2 = np.abs(W)**2
    noise_contribution = x['direct_variance']@abs_w2
    field = d@W
    if not no_ris:
        g = x['matrix_mean']@W
        h = x['ground_mean']*phi
        field = field + h@g
        noise_contribution += x['ground_variance']@np.abs(g)**2
        noise_contribution += (np.abs(h)**2+x['ground_variance'])@(x['matrix_variance']@abs_w2)
    hu = np.abs(field)**2+noise_contribution
    nhu = np.abs(x['nhu_mean']@W)**2+x['nhu_variance']@abs_w2
    return np.vstack([hu,nhu])


def metrics(received, u):
    wanted=np.diag(received)
    interference=received.copy()
    np.fill_diagonal(interference,0.)
    ratio=wanted/(interference.sum(1)+1.)
    return ratio, float(np.log1p(ratio[:u]).sum()/math.log(2.))


def complex_state(d):
    z=np.array(d['real'])+1j*np.array(d['imag'])
    require(np.all(np.isfinite(z)),'invalid complex field')
    return z


def validate_start(x, record, name, sid, phases):
    require(record['scheme']==name and record['start_id']==sid and record['executed'] is True,
            'wrong start')
    if 'exception' in record:
        require(not any(v is True for v in record['checks'].values()),'failure certified')
        return {'exception':record.get('exception_type'), 'checked':False}
    u=len(phases)-1
    result={}
    for k in ('initial','final'):
        st=record[k+'_state']
        W=complex_state(st['W'])
        phi=complex_state(st['phi'])
        require(W.shape==(16,16) and phi.shape==(25,), 'invalid state dimensions')
        if k=='initial':
            check_close(phi,phases[sid],'starting phase',2e-14,0)
        else:
            require(st['no_ris'] is (name=='NoRIS'), 'scheme identity')
        rp=direct_power(x,phi,W,name=='NoRIS')
        sinr,value=metrics(rp,u)
        power=float(np.vdot(W,W).real)
        er=float(np.max(np.abs(np.abs(phi)**2-1)))
        e=record['evaluation'] if k=='final' else record['initial_feasibility_proof']['evaluation']
        ds=check_close(e['sinr'],sinr,'SINR',1e-10,1e-10)
        dv=check_close(e['hu_sum_rate'],value,'rate',1e-10,1e-10)
        dp=check_close(e['total_power'],power,'power',1e-10,1e-12)
        slack=float(np.min(sinr[u:])-10**.3)
        feasible=power<=100*(1+1e-5) and slack>=-1e-5 and (name=='NoRIS' or er<=1e-12)
        result[k]=dict(power=power,rate=value,min_nhu_sinr_margin=slack,phase_error=er,
                       sinr_max_abs=ds,rate_error=dv,power_error=dp,physical=bool(feasible))
    require(result['initial']['physical'],'infeasible initializer')
    require(record['checks']['physical_constraint_pass']==result['final']['physical'],'physical gate mismatch')
    return result
