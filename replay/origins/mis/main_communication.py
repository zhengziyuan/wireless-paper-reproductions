"""Recover the complete communications panels from independently verified states."""
import csv
import io
import math
from itertools import product
import numpy as np
from aperture import HERE,need,read,unpack,pack
from comm_grid import load,key
from compare import tabular


def axes(*,legacy=False):
    """Prescribe integer dimensions without any saved figure tables."""
    # The legacy index already transposed panel 7 for the other steering law.
    for f,m in [(7,[1,2]if legacy else [2,1]),(8,[2,2])]:
        yield f,0,m,[1,1],4,0
    j=0
    for d,k in product([6,8,10],[8,16,32]):
        for h,w in product(range(1,d+1),repeat=2):
            yield 9,j,[d,d],[h,w],k,0
            j+=1
    j=0
    for d,k in product([8,10,12],[8,16,32]):
        for r in range(d//2+1):
            for i in [1,2]:
                yield 10,j,[d,d-r][::3-2*i],[2*r,d//2][::3-2*i],k,i
                j+=1
    for j,(k,t,d)in enumerate(product(range(2,17,2),range(2),[6,4,2])):
        yield 11,j,([1,64],[8,8])[t],([1,d*d],[d,d])[t],k,0


def integer_check(root):
    """Optional mapping check. The series builder does not call this function."""
    pts=read(root/'configurations.json')
    actual=[(r['figure'],r['point'],r['first'],r['second'],r['K'],r['scheme'])for r in pts]
    need(list(axes(legacy=True))==actual,'integer axis map')
    need(list(axes())[0]==(7,0,[2,1],[1,1],4,0) and list(axes())[1:]==actual[1:],
         'restore source dimensions only for Fig. 7')
    return len(actual)


def array(m,n,ph,th):
    """Explicit sliding; axes are row and column in that order."""
    r,c=m;u,v=n
    need(len(ph)==r*c and len(th)==u*v,'phase dimensions')
    need(max(abs(abs(np.r_[ph,th])-1.))<2.e-7,'unit modulus')
    W=ph.reshape(r,c)
    A=[]
    if not u*v:return ph.reshape(1,-1)
    for i,j in product(range(r+1-u),range(c+1-v)):
        w=W.copy()
        w[i:i+u,j:j+v]*=th.reshape(u,v)
        A.append(w.ravel())
    return np.asarray(A)


def power(m,n,z,az):
    r,c=m
    u,v=np.indices((r,c)).reshape(2,-1)
    a=np.radians(np.array(az))[:,None]
    G=np.exp(1j*math.pi/math.sqrt(2.)*(np.sin(a)*u+np.cos(a)*v))
    W=array(m,n,unpack(z['phi']),unpack(z['theta']))
    return .01*abs(G@W.T)**2


def validate(z):
    need(np.asarray(z['per_user']).shape==(z['users'],),'one scheduled value per user')
    az=np.linspace(-60.,60.,z['users'])
    w=power(z['first'],z['second'],z,az)
    check=np.max(w,axis=1)
    need(np.max(abs(check-z['per_user']))<2.e-8 and abs(min(check)-z['score'])<2.e-8,
             'each scheduled user and physical minimum')
    return w.shape[1]


def validate_native(code,previous,updated,positions):
    """Require a continuation of this exact geometry, not just a valid score."""
    for v in (previous,updated):
        need(code==v['code']==key(v['first'],v['second'],v['users']),'continuation identity')
        need(all(v[t]==previous[t]for t in ('first','second','users')),'changed aperture')
    need(previous['screening']['count']==6000 and updated['screening']['count']==0,
         'continuation has no new screen')
    need(abs(previous['score']-updated['screening']['best'])<=1.e-10,'continuation origin')
    need(validate(updated)==positions,'continuation stop count')
    need(updated['score']>=previous['score']-1.e-8 and updated['certificate']['passed'],
         'regression or incomplete continuation')
    return updated


def candidates(root,*,patterns_only=False):
    state={}
    for group in ('fixed','users','splits','map'):
        a=load(group,root/'communications')
        b=load(group,root/'independent'/'states')
        need(a.keys()==b.keys() and not state.keys()&a.keys(),'single paired record')
        for code in sorted(a):
            p=a[code];m=b[code]
            for z in (p,m):
                need(code==key(z['first'],z['second'],z['users']),'code')
            n=validate(p)
            need(n==validate(m) and code==m['code'],'independent shape')
            state[code]=dict(positions=n,python=p,matlab=m)
    need(len(state)==(6 if patterns_only else 859),'coverage')
    from certify_static import verified,verify
    if patterns_only:
        codes={key(m,[0,0],4)for m in ([2,1],[1,2],[2,2])}
        need(set(state)==codes|{key(m,[1,1],4)for m in ([2,1],[1,2],[2,2])},
             'pattern configurations')
        old=read(root/'independent'/'fixed-bounds.json')
        data=read(root/'diagonal-prices.json')
        upper={k:verify(k,data[k],old[k])for k in codes}
    else:
        upper=verified(root)
    need(len(upper)==(3 if patterns_only else 127),'stationary spectral bounds')
    # Keep the first-pass records intact. Import the targeted additional
    # iterations only for the configurations that missed their first stop.
    metric=read(root/'independent'/'metric'/'cases.json')
    missing={k for k,v in state.items() if not v['matlab']['certificate']['passed']}
    need(missing<=set(metric)<=set(state),'continuation index')
    for code,update in metric.items():
        initial=state[code]
        validate_native(code,initial['matlab'],update,initial['positions'])
    extra={r['law']:r for file in sorted((root/'continued').glob('comm-*.json'))for r in read(file)}
    for fp in sorted((root/'curvature').glob('comm-*.json')):
        for q in read(fp):
            code=q['law']
            need(q['start']==extra[code]['certificate']and not q['start']['passed']and
                 q['after']>=extra[code]['after']-1.e-8,'communication curvature')
            extra[code]=q
    for code,z in state.items():
        for impl in ('matlab','python'):
            q=z[impl]
            if q['certificate']['passed']:continue
            if impl=='matlab':
                new=metric[code]
            else:
                h=extra[code]
                a=np.array(h['x'])
                m,n=q['first'],q['second']
                first=math.prod(m)
                new=dict(q,phi=pack(np.exp(1j*a[:first])),theta=pack(np.exp(1j*a[first:])),
                         certificate=h['certificate'],score=h['after'])
                px=power(m,n,new,np.linspace(-60.,60.,q['users']))
                new['per_user']=px.max(axis=1).tolist()
                validate(new)
            need(new['score']>=q['score']-1.e-8,'continuation returns')
            z[impl]=new
    # Two distinct steering vectors allow an exact solution for both
    # the mobile and the stationary controls. Preserve both local scores.
    from two_rays import verified
    for code,z in verified(root).items():
        if patterns_only and code not in state:continue
        s=state[code]
        require_upper=max(s['python']['score'],s['matlab']['score'])
        need(s['positions']==validate(z) and z['score']>=require_upper-1.e-8,
             'path envelope bounds both optimizers')
        s['exact']=z
        if code in upper:
            need(z['score']<=upper[code]+1.e-8,'spectral certificate')
            upper[code]=z['score']
    return state,upper


def best(candidates):
    if 'exact'in candidates:
        return ('analytic',candidates['exact'])
    p,m=candidates['python'],candidates['matlab']
    # Apply one physical selection rule to both dynamic and fixed designs.
    # Close ties retain the first design for a stable orientation.
    need(m['certificate']['passed'],'independent stationary comparator')
    if not p['certificate']['passed'] or m['score']>p['score']+1.e-8:
        return ('matlab',m)
    return ('python',p)


def four_targets(s,base):
    """Tight covering-radius bounds on the phase circle for four distinct rays."""
    a,b=[math.pi*math.sin(math.radians(v))/math.sqrt(2.)for v in (20,60)]
    gaps=[b-a,2*a,b-a,2*math.pi-2*b]
    # Two centres must cover a pair at least min(gaps) apart. Adjacent
    # equal-sign pairs attain it. One centre covers the shortest enclosing arc.
    need(min(gaps)==b-a and max(gaps)==gaps[-1],'phase gap ordering')
    for group,radius in [(s,(b-a)/2),(base,b)]:
        bound=.04*math.cos(radius/2)**2
        for lang in ('python','matlab'):
            need(abs(group[lang]['score']-bound)<1.e-9,'four-target certificate')


def values(state,upper,*,axis_control=False,patterns_only=False):
    panels={7:[]} if axis_control else {i:[]for i in range(7,9 if patterns_only else 12)}
    for f,j,m,n,k,i in axes(legacy=axis_control):
        if f not in panels:break
        total=math.prod(m)+(math.prod(n)if f==10 else 0)
        size=math.isqrt(total)
        cm=key(m,n,k)
        cf=key(m,[0,0],k)
        ct=key([size,size],[0,0],k) if f==10 else cf
        s=state[cm];base=state[cf]
        name,z=best(s)
        origin,b=best(base)
        _,square=best(state[ct])
        x=z['score'];y=b['score'];t=square['score']
        need(x>=y-2.e-8 and max(y-upper[cf],t-upper[ct])<1.e-7,'embedded baseline and spectral check')
        need(0.<x<=.01*math.prod(m)**2+2.e-8,'physical ceiling')
        count=(m[0]-n[0]+1)*(m[1]-n[1]+1)if math.prod(n)else 1
        need(count==s['positions'],'placement count')
        if f<=8:
            if f==7 and not axis_control:four_targets(s,base)
            # The display grid includes all four user directions exactly.
            az=np.arange(-360,361,dtype=float)*.25
            beams=power(m,n,z,az)
            fixed=power(m,[0,0],b,az)[:,0]
            users=np.isin(az,[-60,-20,20,60])
            need(abs(min(beams[users].max(axis=1))-x)<1.e-8 and abs(min(fixed[users])-y)<1.e-8,'exact targets')
            for a,v,q,r in zip(az,beams,fixed,users,strict=True):
                vals={f'position_{h+1}':float(e)for h,e in enumerate(v)}
                panels[f].append(dict(azimuth_deg=float(a),**vals,static=float(q),target=bool(r),maximum=float(max(v)),
                                 mobile_source=name,fixed_source=origin,m_rows=m[0],m_cols=m[1],case=cm))
            continue
        panels[f].append(dict(point=j,K=k,m_rows=m[0],m_cols=m[1],n_rows=n[0],n_cols=n[1],
            split=i,mobile=math.prod(n),elements=math.prod(m)+math.prod(n),positions=count,case=cm,
            linear_snr=x,source=name,stopped=bool(z['certificate']['passed']),
            stationary=y,static_source=origin,stationary_ceiling=upper[cf],ratio=x/y,
            ratio_to_ceiling=x/upper[cf],square_control=t if f==10 else None,
            square_ceiling=upper[ct]if f==10 else None,python=s['python']['score'],matlab=s['matlab']['score'],
            py_fixed=base['python']['score'],mt_fixed=base['matlab']['score'],
            python_stop=bool(s['python']['certificate']['passed']),matlab_stop=bool(s['matlab']['certificate']['passed']),
            both_above_bound=min(s['python']['score'],s['matlab']['score'])>upper[cf]+1.e-6))
    need([len(x)for x in panels.values()]==[721,721,600,108,48][:len(panels)],'panel sizes')
    return panels


def csv_text(rows):
    out=io.StringIO(newline='')
    w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    for row in rows:w.writerow({k:str(round(a,9))if isinstance(a,float)else a for k,a in row.items()})
    return out.getvalue()


def tables(root=HERE,*,patterns_only=False):
    pair=candidates(root,patterns_only=patterns_only)
    out={f'comm-{i:02}.csv':csv_text(rows)for i,rows in values(*pair,patterns_only=patterns_only).items()}
    out['comm-07-axis.csv']=csv_text(values(*pair,axis_control=True)[7])
    return out


if __name__=='__main__':
    from aperture import COMM
    print('mapping',integer_check(COMM))
    for name,data in tables().items():
        tabular(data,HERE/'figures'/name)
        print(name,len(data))
