"""Optional local controls for fresh solves and the serial C helper."""
from fixed_ao import setup,solve,bisect,np,HERE
from reference import original
from bisection import compiled


def verify_dual(lib):
    random=np.random.default_rng(24431)
    results=[]
    for n in range(4,9):
        shape=4096,n
        a=10.**random.uniform(-6,10,shape)
        e=10.**random.uniform(-13,12,shape)
        a.sort(axis=1)
        e[::13]=0.
        p=random.uniform(.3,2.7,shape[0])
        p[1::2]=(e[1::2]/(a[1::2]+1.)**2).sum(axis=1)+1e-15
        y,u=bisect(a,e,p)
        z,v=lib(a,e,p)
        if not (np.array_equal(y,z)and np.array_equal(u,v)):
            raise ValueError('Native dual results differ from NumPy. Use the pure Python path.')
        results.append(dict(m=n,cases=len(y),hits=int((y>0).sum()),iterations=int(v.sum())))
    return results


def verify_solver(root,dual):
    data=[setup(i,root)for i in range(2)]
    rows=solve(data,dual)
    def gap(x,y,keys):
        return max(float(np.max(abs(np.subtract(x[k],y[k]))/np.maximum(1,abs(np.asarray(y[k])))))for k in keys)
    results=[]
    for g,r in zip(data,rows,strict=True):
        b=original(g['index'],root)
        assert abs(g['w']-(np.array(b['initial_re'])+1j*np.array(b['initial_im']))).max()<=1.e-12
        assert r['full']==b['full'] and r['iterations']==b['iterations']
        d=gap(r,b,['sinr','iota','w_re','w_im','rate','nmse','objective'])
        e=0
        for x,y in zip(r['blocks'],b['blocks'],strict=True):
            assert all(x[k]==y[k] for k in ['iterations','termination','converged'])
            e=max(e,gap(x,y,['start','end','min_change','relative_objective','relative_step','peak_power','amplitude']))
        assert d<1.e-7 and e<1.e-7,(d,e)
        results.append([d,e])
    return results


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use standard Python to retain assertions')
    import argparse
    from pathlib import Path
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library',type=Path,help='locally compiled optional native search')
    parser.add_argument('--solver',action='store_true',help='also rerun both scalar controls using the root project')
    opt=parser.parse_args()
    if not (opt.solver or opt.library):parser.error('choose a check')
    search=bisect
    if opt.library:
        search=compiled(opt.library)
        print(verify_dual(search))
    if opt.solver:
        print(verify_solver(HERE.parents[4]/'strict'/'rotatable-isac',search))
