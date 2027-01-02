"""Three numerical boundary cases for A11 and A14."""
import json
import numpy as np
from strong import singular
from limits import second,coefficients,require


def steering(e):
    return np.array([[1.,1.,1.]]*2+[[1.,np.exp(1j*e),-1.]]*2)


def run():
    e=1.e-6
    a=steering(e)
    eta=np.ones(3)
    flags,scaled,lower=singular(4,a,eta)
    rho=abs(np.expm1(1j*e))**2/8.
    exact=2./(np.log(2.)*rho)
    require(np.all(flags) and rho<1.e-11 and abs(scaled[2]/exact-1.)<1.e-7,
            'small resolved component')
    require(abs(lower[2]/scaled[2]-.5)<1.e-12,'scaled inverse formula')
    flags0,limit,_=singular(4,steering(0.),eta)
    require(flags0.tolist()==[True,True,False] and limit[2]>0.,'exact deletion')
    try:
        singular(4,steering(3.e-11),eta)
    except ValueError as exc:
        require('unresolved' in str(exc)or 'ambiguous'in str(exc),'specific diagnostic')
    else:
        raise ValueError('close projection was treated as resolved')
    rate,gram=second(2,2.*np.eye(2),np.ones(2))
    require(gram is None and min(rate)>0.,'square channel')
    q=np.array([1.e-11,1.e-14])
    v,h=coefficients(6,q)
    error=max(abs(np.r_[v/q,h/(q*q)]*np.log(2.)-1.))
    require(error<2.e-10 and min(h)>0.,'SNR boundary layer')
    return dict(rho=rho,relative=abs(float(scaled[2]/exact)-1),limit_at_zero=float(limit[2]),
                square_return=gram,scaled_moment_error=float(error))


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
