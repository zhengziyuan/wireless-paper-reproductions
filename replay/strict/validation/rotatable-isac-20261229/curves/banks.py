"""Independent compact representation of every array and propagation draw."""
import math
import numpy as np
from paper_axes import need
from fixed_sensing import WAVE

SEED=251220987
KIND=('bu','ru','br','rb')
SOURCES=('bu','ru','br')


def raw(k,shape,g):
    rng=np.random.default_rng(np.random.SeedSequence([SEED,k,*shape,g]))
    result={}
    for key in KIND:
        dims=(k,2)if key in ('bu','ru')else (2,)
        a=rng.uniform(-np.pi,np.pi,dims)
        e=rng.uniform(-np.pi/3,np.pi/3,dims)
        result[key]=np.stack([np.cos(e)*np.cos(a),np.cos(e)*np.sin(a),np.sin(e)],axis=-1)
    for key in SOURCES:
        dims=result[key].shape[:-1]
        result[key+'_gain']=rng.normal(size=dims)*math.sqrt(.5)+1j*rng.normal(size=dims)*math.sqrt(.5)
    return result


def grid(plan):
    targets={}
    for series in plan:
        for scene in series['original_case_settings']:
            k=scene['K']
            key=(*scene['bs_shape'],scene['b'],k)
            targets.setdefault(key,set()).add(scene['power'])
    need(len(targets)==12,'unique grids')
    return [(key,sorted(p))for key,p in targets.items()]


def scene_check(c):
    k=c['case_metadata']['K']
    r=c['case_metadata']['realization']
    a,b=c['case_metadata']['bs_shape']
    v=raw(k,(a,b),r)
    pos=[[(i-(a-1)/2)*WAVE/2,(j-(b-1)/2)*WAVE/2,0]for j in range(b)for i in range(a)]
    # The base config keeps its default shape. The call supplies its own aperture.
    need(pos==c['bs_coordinates'] and c['bs_center']==[0,0,0],'array aperture')
    for tag in KIND:
        need(np.array_equal(v[tag],c[tag+'_directions']),'directions')
    for tag in SOURCES:
        h=np.array(c[tag+'_gain_re'])+1j*np.array(c[tag+'_gain_im'])
        need(np.array_equal(v[tag+'_gain'],h),'path coefficients')
    need(c['noise']==[.001]*k and c['wavelength']==WAVE and c['paths_per_link']==2,'channel constants')
    return v


def direct(v,r,c,b):
    coords=np.array([(i-(r-1)/2,j-(c-1)/2)for j in range(c)for i in range(r)])
    t=v['bu']
    cos=t[:,:,2]
    pattern=np.sqrt(2*(b+1))*np.maximum(0.,cos)**(b/2)*(cos>0.)
    phi=np.pi*np.einsum('nf,kmf->knm',coords,t[:,:,:2])
    g=(v['bu_gain']*pattern)[:,None,:]
    return np.sum(g*np.exp(1j*phi),axis=2).T


def free_space(H,P):
    """Drop interference and optimize the power split in the relaxed channel."""
    norm2=np.sum(abs(H)**2,axis=0)/.001
    a=np.sort(1/norm2[norm2>0])
    if len(a)==0:return 0.
    mu=np.min((P+np.cumsum(a))/np.arange(1,1+len(a)))
    power=np.maximum(0.,mu-a)
    need(abs(power.sum()-P)<1.e-9,'water level')
    slope=1/(power+a)
    residue=P*slope.max()-slope@power
    need(-1.e-9<residue<1.e-9,'relaxed rate tangent')
    return float((np.log1p(power/a).sum()+max(0.,residue))/math.log(2.))


def disabled(v):
    b=v['br'][:,2]>0
    e=v['rb'][:,2]>0
    return [int(not b.any()),int(not (b&e).any()),int(np.count_nonzero(np.max(v['bu'][:,:,2],axis=1)<=0))]


def prepare(plan,check=None):
    entries=[];parts=[]
    for i,((r,c,b,k),powers)in enumerate(grid(plan)):
        data=[raw(k,(r,c),g)for g in range(100)]
        paths=[direct(v,r,c,b)for v in data]
        peak=0.
        if check:
            peak=max(check((r,c,b,k),g,F)for g,F in enumerate(paths))
            need(peak<1e-11,'direct response agreement')
        a=[[free_space(H,p+1e-7)for p in powers]for H in paths]
        mask=[disabled(v)for v in data]
        entry=dict(rows=r,cols=c,b=b,users=k,powers=powers,rates=a,activation=mask)
        entries.append(entry)
        parts.append(dict(**{tag:np.stack([w[tag]for w in data])for tag in ('bu','br','rb','bu_gain')},
                          **entry,field_error=peak))
    return entries,parts


def joined(rows,plan):
    need(len(rows)==12,'bank size')
    out={}
    for r,((a,b,n,k),powers)in zip(rows,grid(plan),strict=True):
        need([r[name]for name in ('rows','cols','b','users','powers')]==[a,b,n,k,powers],'grid association')
        rates=np.asarray(r['rates'])
        z=np.asarray(r['activation'])
        need(rates.shape==(100,len(powers)) and z.shape==(100,3)and np.isfinite(rates).all(),'size')
        need((rates>=0).all() and (np.diff(rates,axis=1)>=0).all(),'power sweep')
        need(np.all((z[:,0]<=z[:,1])&(z[:,1]<=1)&(z[:,0]>=0)) and np.all((z[:,2]>=0)&(z[:,2]<=k)),'erased links')
        need(np.array_equal(z[:,2]==k,rates[:,0]==0),'all users shadowed')
        out[(a,b,n,k)]=dict(fixed_bs=float(z[:,0].mean()),both_fixed=float(z[:,1].mean()),
                         direct_zero_count=int(z[:,2].sum()),bounds={p:float(np.mean(col))for p,col in zip(powers,rates.T,strict=True)})
    return out



def export_check(file,parts,limits):
    """MATLAB exchange. Excludes private metadata and solver histories."""
    from scipy.io import savemat
    def arrays(rows):
        return np.array([{k:np.asarray(v,dtype=np.complex128 if np.iscomplexobj(v)else float)
                for k,v in s.items()} for s in rows],dtype=object)
    with file.open('xb')as stream:
        savemat(stream,dict(families=arrays(parts),limits=arrays(limits)),oned_as='column')

