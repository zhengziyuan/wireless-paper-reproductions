"""Numerical checks of the legacy subproblems. CVXPY is optional."""
from paired_ao import *


def directional(x,W,u,a,scalar=False):
    f=Passive(x,W,u,scalar)
    val,g=f.fg(a)
    if not scalar:
        need(abs(val+point(x,W,u,a)[1])<2.e-8,'moment convention')
    errors=[]
    for step in 1.e-4*np.eye(len(a)):
        fp=f.fg(a+step)[0]
        fm=f.fg(a-step)[0]
        errors.append(abs(fp-fm-2.*g@step)/2.e-4)
    return max(errors)


def cone(problem):
    """Real SOCP primal with a geometric mean of positive log arguments.

    Explicit real and imaginary blocks avoid one auxiliary cone per complex
    scalar. The geometric mean preserves the optimizer of a sum of logs.
    """
    import cvxpy as cp
    b=problem.b
    # Real part stacked on the imaginary part.
    X=cp.Variable((32,16))
    T=cp.Variable(nonneg=True)
    C=[cp.SOC(T,cp.vec(X,order='F')),T<=5.]
    k=problem.k
    for i in range(k):
        h=problem.h[i]
        real=np.r_[h.real,h.imag]@X[:,i]
        imag=np.r_[-h.imag,h.real]@X[:,i]
        scale=np.sqrt(1.+2.*b)
        c=cp.hstack([np.sqrt(2.*b)*T,np.sqrt(3.)*X[:,i],np.sqrt(problem.c[i])])/scale
        C.extend([imag==0,cp.SOC(real,c)])
    levels=cp.Variable(problem.u,nonneg=True)
    for i in range(problem.u):
        complement=[j for j in range(16)if j!=k+i]
        A=np.linalg.cholesky(problem.R[i]).conj().T
        transform=np.block([[A.real,-A.imag],[A.imag,A.real]])
        a=problem.a[i]
        scale=problem.t0[i]
        bound=scale*(1.-problem.z[i]+2.*np.r_[a.real,a.imag]@X[:,k+i])-levels[i]
        w=np.sqrt(scale*problem.z[i])*cp.vec(transform@X[:,complement],order='F')
        # 4 ||w||^2 + (bound-1)^2 <= (bound+1)^2
        C.append(cp.SOC(bound+1.,cp.hstack([2.*w,bound-1.])))
    objective=levels[0] if problem.u==1 else cp.geo_mean(levels)
    model=cp.Problem(cp.Maximize(objective),C)
    model.solve(solver='CLARABEL',max_iter=300,tol_gap_abs=1.e-9,tol_gap_rel=1.e-9,tol_feas=1.e-9)
    need(model.status in ('optimal','optimal_inaccurate'),'cone solve')
    B=X.value[:16]+1j*X.value[16:]
    scores=[]
    for i in range(problem.u):
        power=(B.conj()*(problem.R[i]@B)).sum(axis=0).real
        power[k+i]=0.
        scores.append(1.+2.*np.vdot(problem.a[i],B[:,k+i]).real-problem.z[i]*(1.+power.sum()))
    need(min(scores)>0.,'domain')
    val=float(np.log2(scores).sum())
    residual=max(np.max(abs(c.violation()))for c in C)
    return dict(status=model.status,value=val,residual=float(residual),
        lifted=float(np.log2(levels.value/problem.t0).sum()),iterations=int(model.solver_stats.num_iters))


def test_one(scene,db,compare=False):
    u=scene['U']
    x=physical(scene,db,reflected=.04)
    theta,_=initial_angles(db,u,0,1)
    R=moment(x,u,theta)
    W=initialization(x,u)
    p=Surrogate(x,R,W)
    df,dH=finite_step(p,np.r_[.8*p.t0,.072])
    V,z,info=p.step()
    errors=[directional(x,V,u,theta,s)for s in [True,False]]
    out=dict(U=u,db=db,first=z,phase=errors,gradient=df,hessian=dH)
    if compare:
        out['cvx']=cone(p)
        out['difference']=abs(z['after']-out['cvx']['value'])
    return out


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--cones',action='store_true')
    for scene in json.loads((ROOT/'scenes.json').read_text()):
        for db in (0,10,20):
            opt=test_one(scene,db,arg.parse_args().cones)
            print(json.dumps(opt))
