"""Continue an admissible chain when a full policy iteration stalls."""
from policies import (np,adj,POWER,search,setup,solve,data,test_map,array,fields,adaptive,
                     prices,certify_step,diag_majorant,review,need)


def damp(y,p,U,C,D,A,tau):
    # The previous price remains valid for phases reaching the threshold.
    # Try moving a short distance towards the fixed-design price. A failure
    # only rejects the step. No monotonicity of the search test is required.
    for j in range(2,19):
        beta=2.**-j
        new=y+beta*(p-y)
        S,L,H=data(new,C,D,tau)
        proof=certify_step(H,A,L,U)
        if proof is not None:
            return dict(prices=new.tolist(),tests=proof,fraction=beta)
    return None


def continue_search(case,gap,steps,initial=None):
    if initial is None:initial=search(case,gap,steps=0)
    z,tau,C,D,A=setup(case,True)
    sol=solve(case,True)
    x=array(sol['phase'])
    ystar,_=prices(C,fields(z,x)[-1],tau)
    x0=np.r_[1.,x.conj()]
    k=initial['threshold']
    rows=initial['trials'].copy()
    y=np.array(rows[-1]['prices'])
    terminal='limit'
    for _ in range(len(rows)-1,steps):
        S,L,H=data(y,C,D,tau)
        U=test_map(A,S,L,D,k)
        if np.linalg.eigvalsh(U)[-1]*len(U)<1.:
            terminal='phase'
            break
        add=adaptive(C,D,A,tau,U,ystar,x0,steps=16)
        if not add or POWER-sum(add['prices'])>=L-1.e-9:
            add=damp(y,ystar,U,C,D,A,tau)
        if not add:
            terminal='stall'
            break
        y=np.array(add['prices'])
        rows.append(add)
        if POWER-y.sum()<POWER-ystar.sum()+1.e-8:
            terminal='prices'
            break
    S,L,H=data(y,C,D,tau)
    a,d,_=diag_majorant(A,S,L,D)
    return dict(case=case,ris=True,path='damped',lower=initial['lower'],trials=rows,goal=gap,
                threshold=k,cap=a,upper=float(np.log2(1.+max(a,k))),diag=d.tolist(),terminal=terminal)
