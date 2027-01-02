"""External coordinates, atan-free distances and direct sums for both plates."""
from check_words import (directions,steering,factor,ratio,original,discrete,
                         decode,response_bound,need,read,HERE,Path,indexed,unpack,SENSE)
from check_mobile import DB,np,math,incidence,array,ratios,price
from two_legs import paths,Curved,plane,GAINS
from independent_ris import support


def geometry(f,j,mode):
    xyz=[((r-4.5)/120.,(c-4.5)/120.,0.) for r in range(10)for c in range(10)]
    src=(-10.,0.,0.)
    rule=mode=='spread'
    def field(x,u):
        a=math.dist(src,x)
        b=math.dist(u,x)
        phi=math.tau*((10.-a)+(10.-b))/.025
        return complex(math.cos(phi),math.sin(phi))*(100./(a*b)if rule else 1.)
    A=[]
    for u,v in directions(f,j):
        target=10.*u,10.*v,10.*math.sqrt(1.-u*u-v*v)
        A.append([field(x,target) for x in xyz])
    return np.array(A)


def phase_distance(A,B):
    """Disregard a separate constant per target only."""
    C=A/B
    return float(np.max(abs(C/C[:,:1]-1.)))


def tests(config=SENSE):
    direct=far=tilt=amplitude=0.
    peaks=set()
    rng=np.random.default_rng(14052)
    for f,j,n,scene in indexed(config):
        D=steering(f,j,-1)
        E=steering(f,j,1)
        for mode in ('phase','spread'):
            A=paths(scene,mode)
            near=geometry(f,j,mode)
            direct=max(direct,float(np.max(abs(A-near))))
            tilt=max(tilt,phase_distance(near/abs(near),D))
            amplitude=max(amplitude,float(np.max(abs(near)-1.)),float(np.max(1.-abs(near))))
            remote=paths(scene,mode,1.e8)
            far=max(far,phase_distance(remote,D))
            need(phase_distance(remote,E)>1.7,'wrong sign must fail')
            v=Curved(scene,GAINS['archived'],mode)
            v.finite(rng.uniform(-math.pi,math.pi,v.size))
        if f==15:
            for H,h in ((D,70.),(E,100.)):
                val=response_bound(H[0],1)
                peak=abs(H[0]@support(H[0],1))
                peaks.add(round(val,7))
                need(abs(peak-h)+abs(val-h)<1.e-8,'binary scalar maximum')
    need(direct<1.e-10 and far<1.e-7 and .005<tilt<.12 and
         .003<amplitude<.015 and peaks=={70.,100.},'distance limits')
    return dict(direct=direct,far=far,tilt=tilt,spread=amplitude,peaks=sorted(peaks))


def check_mis(A,p,archived,r):
    cmd=incidence(archived['chosen']['x'],-1)
    raw=DB*np.log(ratios(A@array(cmd)[0].T,p).max(axis=1))
    attained=float(raw.min())
    need(abs(attained-r['old'])<1.e-7,'held command')
    x=np.array(r['x'])
    need(x.shape==(164,) and np.isfinite(x).all(),'phases')
    V,_=array(np.exp(1j*x))
    F=A@V.T
    score=r['metrics']
    best=np.log(ratios(F,p).max(axis=1))*DB
    t=np.array(score['schedule'])
    need(t.dtype.kind in 'iu' and t.shape==(len(A),) and min(t)>=0 and max(t)<9
         and list(t)==r['price']['schedule'],'offset')
    level,J,w,g,s=price(A,V,t,r['price'],p)
    need(max(abs(level*DB-best))<1.e-7 and max(abs(best-score['per_target']))<1.e-7 and
         abs(min(best)-score['worst'])<1.e-7 and attained<=min(best)+1.e-7,'MIS score')
    return dict(mis_fixed=attained,mis=float(min(best)),gradient=g,slack=s,
                passed=r['price']['passed'],offsets=len(set(t.tolist())))


def check_ris(A,p,t,w,full):
    i,b=t['target'],t['bits']
    y=ratio(A,w,p)
    need(abs(y-t['held'])<1.e-8,'RIS kept')
    r=t['initial']
    need((r['target'],r['bits'])==(i,b),'target')
    a,h=original(A,p,b,r)
    test=tried=0
    if b:
        a,h,changes,tried,open_sectors,test=discrete(A,p,b,r,t['improved'],full,a,h)
    else:
        need(t['improved'] is None,'continuous')
    kept=max(a,y)
    need(abs(a-t['fresh'])<1.e-8 and abs(kept-t['sinr'])<1.e-8 and
       abs(h-t['upper'])<1.e-8 and kept<=h+1.e-8,'RIS choices')
    return dict(target=i,bits=b,fixed=y,fresh=a,final=kept,upper=max(h,kept),tests=test,trials=tried)


def inspect(folder=HERE/'distances',source=HERE,config=SENSE,*,full=False,base=None):
    m,w=plane(source,config,base)
    from sphere_lists import verify as last_check
    extra=read(folder.parent/'sphere-last.json')
    more=last_check(extra,folder.parent,config,full)
    later={tuple(v['key']):v for v in extra}
    sample=indexed(config)
    records=[]
    words=[]
    for n in range(48):
        data=read(folder/('field-%02d.json'%n))
        mode=('phase','spread')[n//24]
        name=('archived','declared')[n//12%2]
        f,j,index,scene=sample[n%12]
        need([data[k]for k in ('id','mode','scale','figure','point','index','wavelength','radius')]==
                [n,mode,name,f,j,index,.025,10.],'field orientation')
        B=geometry(f,j,mode)
        p=factor(f,j,name)
        item=check_mis(B,p,m[name,index],data['mobile'])
        key=dict(id=n,mode=mode,scale=name,figure=f,point=j,index=index)
        # Match the arithmetic order of the search for comparisons exactly
        # on the cut. Direct coordinates above and the tests check the field.
        A=paths(scene,mode)
        need(abs(A-B).max()<1.e-10,'cartesian coordinates')
        per_case=[]
        for d in data['electronic']:
            i,b=d['target'],d['bits']
            R=A[[i]+[u for u in range(len(A))if u!=i]]
            r=check_ris(R,p,d,w[name,f,j,i,b],full)
            r['early_after']=r['final']
            r['early_upper']=r['upper']
            if (n,i,b)in later:
                z=later.pop((n,i,b))
                need(r['final']<=z['sinr']+1.e-8,'held word in full search')
                r['fresh']=z['sinr']
                r['final']=max(z['sinr'],r['fixed'])
                r['upper']=min(r['upper'],r['final']+2.e-10*(1.+r['final']))
                r['trials']+=z['trials']
            per_case.append(r)
            words.append(dict(**key,**r))
        need(len(per_case)==3*len(A),'number of rows')
        for b in (0,1,2):
            rows=[u for u in per_case if u['bits']==b]
            need([u['target'] for u in rows]==list(range(len(A))),'target coverage')
            for metric in ['fixed','fresh','final','upper']:
                item['b%d_%s'%(b,metric)]=DB*math.log(min(u[metric]for u in rows))
        records.append(dict(**key,**item))
    need(not later and len(words)==540,'all configurations')
    if full:print(more,'final sector evaluations')
    return records,words


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--folder',type=Path,default=HERE/'distances')
    cli.add_argument('--base',type=Path)
    cli.add_argument('--source',type=Path,default=HERE)
    cli.add_argument('--full',action='store_true')
    args=cli.parse_args()
    print(tests())
    r,e=inspect(args.folder,args.source,full=args.full,base=args.base)
    print(len(r),'MIS',len(e),'RIS',sum(x['tests']for x in e),'word evaluations')
