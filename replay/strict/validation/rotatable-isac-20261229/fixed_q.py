"""Independent replay of the positive-shift rank-one subproblem in case 014."""
from mpmath import mp
from fields import load, need


def replay(a,digits=80):
    with mp.workdps(digits):
        def array(key):
            b=a[key]
            return mp.matrix(b['real'])+mp.j*mp.matrix(b['imag'])
        fc,w,ga,q,p=map(array,('fc','w','ga','q','p'))
        mu=list(map(mp.mpf,a['mu']))
        eta=[mp.mpc(*z) for z in a['eta']]
        coeff=mp.mpf(a['rho'])/(2*mp.mpf(a['den']))
        alpha=coeff*mp.fsum(map(mp.mpf,a['lip']))
        Q=alpha*mp.eye(fc.rows)
        B=alpha*w-coeff*ga
        for k in range(fc.cols):
            col=fc[:,k]
            Q+=(1+mu[k])*abs(eta[k])**2/mp.log(2)*(col*col.H)
            B[:,k]+=(1+mu[k])*eta[k]/mp.log(2)*col

        # The legacy EIGH used only the lower triangle and real diagonal.
        lower=mp.matrix(q.rows)
        for r in range(q.rows):
            lower[r,r]=q[r,r].real
            for s in range(r):
                lower[r,s]=q[r,s]
                lower[s,r]=mp.conj(q[r,s])
        low=mp.eighe(lower,eigvals_only=True)[0]
        eigen=mp.eighe(Q,eigvals_only=True)
        need(low<0<alpha and eigen[0]>0,'sign classification')
        need(max(abs(eigen[k]/alpha-1) for k in range(3))<mp.mpf('1e-50'),'rank-one shift')
        # Solve exactly the saved-coefficient expression. No diagonal loading,
        # reinitialization or accepted beam update is introduced.
        inverse=mp.inverse(Q)
        power=mp.norm(inverse*B)**2
        other=mp.norm(inverse*p)**2
        cap=mp.mpf(a['budget'])
        need(power<cap<other,'power comparison')
        need(abs(power-mp.mpf(a['expected_power']))<mp.mpf('1e-45'),'structured power')
        need(abs(other-mp.mpf(a['expected_dense_p_power']))<mp.mpf('1e-45'),'dense P power')
        need(abs(low-mp.mpf(a['expected_low']))<mp.mpf('1e-45'),'lower eigenvalue')
        return dict(digits=digits,lower_eigenvalue=float(low),sensing_shift=float(alpha),
                    structured_power=float(power),dense_p_power=float(other),cap=float(cap),
                    structured_residual=float(mp.norm(Q*(inverse*B)-B)),original_failed=True)


if __name__=='__main__':
    for precision in (80,100):
        print(replay(load('qcqp014.json'),precision))
