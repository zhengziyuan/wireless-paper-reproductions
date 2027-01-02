"""Independent stream and direct-field check for the nine-target MIS experiment."""
import hashlib
import numpy as np

M = 2147483647
MULTIPLIER = 16807
SEED = 241219071
SKIP = 9 * 25
SIZE = 400 + 256
COEFFICIENT = {'single':10.**(-73.88/10.), 'archive':(.04*.0016)**2/.001}


def require(ok, label):
    if not ok:
        raise ValueError(label)


def stream(first, stop):
    """Advance each scalar, including the unused legacy placement entries."""
    require(0 <= first < stop <= 6000 and stop-first <= 32, 'stream interval')
    row_length = SKIP + SIZE
    state = SEED * pow(MULTIPLIER, row_length*first, M) % M
    raw = np.empty((stop-first, row_length), dtype='<u4')
    for row in raw:
        for j in range(row_length):
            state = MULTIPLIER * state % M
            row[j] = state
    digest = hashlib.sha256(raw.tobytes()).hexdigest()
    return (raw[:,SKIP:].astype(float)/M)*(2.*np.pi), digest


def steering():
    x,y = np.indices((20,20))
    A = []
    for polar in (30.,50.,70.):
        for az in (0.,45.,90.):
            c,s = np.cos(np.deg2rad(az)),np.sin(np.deg2rad(az))
            phase = (2.*np.pi/3.)*np.sin(np.deg2rad(polar))*(c*x+s*y)
            A.append(np.exp(1j*phase).ravel())
    return np.column_stack(A)


def fields(angles, retain=False):
    """Form the physical panel at each integer offset without steering ramps."""
    count = len(angles)
    require(angles.shape == (count,SIZE) and np.isfinite(angles).all(), '656 phases')
    z = np.exp(1j*angles)
    base = z[:,:400].reshape(count,20,20)
    cover = z[:,400:].reshape(count,16,16)
    basis = steering()
    response = np.empty((count,9,25),complex)
    if retain:
        panels = np.empty((count,25,400),complex)
    for i in range(5):
        for j in range(5):
            panel = base.copy()
            panel[:,i:i+16,j:j+16] *= cover
            response[:,:,5*i+j] = panel.reshape(count,400)@basis
            if retain:
                panels[:,5*i+j] = panel.reshape(count,400)
    return (response,panels,basis) if retain else response


def log_sinr(response, law):
    power = COEFFICIENT[law]*abs(response)**4
    other = np.empty_like(power)
    for i in range(9):
        other[:,i,:] = np.sum(np.delete(power,i,axis=1),axis=1)
    return np.log(np.maximum(power,1.e-300)) - np.log1p(other)


def check(j, packets, stream_check=None):
    """Check both trial lists, each initial score, and each retained phase state."""
    first = 32*j
    stop = min(6000,first+32)
    x,digest = stream(first,stop)
    require([r['law'] for r in packets]==list(COEFFICIENT),'paired coefficient order')
    if stream_check is not None:
        require(np.array_equal(stream_check,x), 'jump-ahead and serial streams')
    raw = fields(x)
    discrepancy = 0.
    for row in packets:
        law = row['law']
        require((row['first'],row['stop'],row['outer'],row['inner'])==(first,stop,30,8),
                'same work at each start')
        scores = np.array(row['raw'],float)
        require(np.array_equal(scores[:,0],np.arange(first,stop)) and
                np.isfinite(scores).all(),'contiguous finite starts')
        direct = log_sinr(raw,law).max(axis=2).min(axis=1)
        i = np.argmax(scores[:,3])
        require(i+first==row['winner'] and np.all(scores[:,3]>=scores[:,1]-1.e-9),
                'screening winner and incumbent improvement')
        angles = np.array([row['phases'],row['last']])
        s = log_sinr(fields(angles),law).max(axis=2).min(axis=1)
        discrepancy = max(discrepancy,float(np.max(abs(scores[:,1]-direct))),
                          abs(float(s[0])-row['peak']),abs(float(s[0]-scores[i,3])),
                          abs(float(s[1]-scores[i,2])))
    require(discrepancy<1.e-8,'direct-field log SINR at each initial point and two block stages')
    return digest,discrepancy


def residuals(law, angles, slots, weights, score, gradient, slack):
    """Check an endpoint by accumulating an adjoint for each of the 25 shifts.

    Returns max absolute errors of minimum log SINR, weighted phase-gradient
    norm, weighted slack and chosen-versus-best log SINR, in that order.
    """
    count = len(angles)
    require(0 < count <= 32 and slots.shape == weights.shape == (count,9), 'physical batch')
    require(score.shape == gradient.shape == slack.shape == (count,), 'one record per design')
    require(np.isin(slots,np.arange(25)).all(), 'integer shift')
    require(weights.min()>=-1.e-11 and max(abs(weights.sum(axis=1)-1))<1.e-9, 'simplex')
    F,panels,A = fields(angles,retain=True)
    L = log_sinr(F,law)
    chosen = np.take_along_axis(L,slots.astype(int)[:,:,None],axis=2)[:,:,0]
    low = chosen.min(axis=1)
    kappa = COEFFICIENT[law]
    p = kappa * abs(F)**4
    mask = slots[:,:,None] == np.arange(25)
    require(np.min(p[mask])>1.e-300, 'nonzero desired power')
    other = 1.-np.eye(9)
    den = 1. + other@p
    w = mask * weights[:,:,None]
    # For each power p[j,s], combine the desired and all interference
    # sensitivities over targets using shift s, including any shared shifts.
    beta = np.divide(w,p,out=np.zeros_like(w),where=mask) - other@(w/den)
    u = (beta * (kappa*abs(F)**2) * F.conj()).transpose(0,2,1) @ A.T
    g = -4. * np.imag(panels * u)
    layer = np.zeros((count,16,16))
    for s in range(25):
        i,j = divmod(s,5)
        layer += g[:,s].reshape(count,20,20)[:,i:i+16,j:j+16]
    derivative = np.column_stack((g.sum(axis=1),layer.reshape(count,256)))
    norm = np.linalg.norm(derivative,axis=1)
    gap = np.sum(weights * (chosen-low[:,None]),axis=1)
    errors = np.array([np.max(abs(low-score)), np.max(abs(norm-gradient)),
                       np.max(abs(gap-slack)), np.max(abs(L.max(axis=2)-chosen))])
    require(np.all(errors<1.e-7), 'minimum, phase gradient, slack, discrete optimality')
    return errors


def serial_digests():
    """One uninterrupted stream to cross-check block jump-ahead calculations."""
    state = SEED
    for first in range(0,6000,32):
        n = min(32,6000-first)*(SKIP+SIZE)
        data = np.empty(n,dtype='<u4')
        for k in range(n):
            state = state * MULTIPLIER % M
            data[k] = state
        yield hashlib.sha256(data.tobytes()).hexdigest()
