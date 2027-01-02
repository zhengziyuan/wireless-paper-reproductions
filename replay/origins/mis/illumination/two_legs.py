"""Check the incidence sign and sensitivity to wave curvature and 1/R spreading.

No range enters the planar reference designs. At 10 m use a centred
square, a fixed scalar power normalization and an ideal phase-only device.
The optional amplitude factor is one-way and is unity at the centre.
"""
from signed_paths import (np,math,need,read,HERE,Path,SENSE,GAINS,targets,level,
                          indexed,dump,controls,unpack,pack,response)
from independent_ris import solve_field,rays,PITCH
from mobile_finish import Echo,polish,adjust,select,score,stationarity
from projected import load,advance
from alphabet import alphabet
WAVELENGTH=.025
RADIUS=10.
K0=2.*math.pi/WAVELENGTH
DENSITY=('phase','spread')


def paths(scene,mode,radius=RADIUS):
    need(mode in DENSITY and scene['ms1']==[10,10],'path setting')
    xy=WAVELENGTH*PITCH*(np.indices((10,10)).reshape(2,100)-4.5)
    u=rays(*targets(scene).T)
    # Source at (-D,0,0), target at D*(ux,uy,uz). Compute the excess
    # length by rationalising D1-D and D2-D separately before summation.
    norm2=np.sum(xy**2,axis=0)
    def delta(projection):
        q=norm2+2.*radius*projection
        return q/(np.sqrt(radius**2+q)+radius)
    arrival=delta(xy[0])
    departure=delta(-u@xy)
    A=np.exp(-1j*K0*(arrival+departure))
    if mode=='spread':
        A*=radius**2/((radius+arrival)*(radius+departure))
    return A


class Curved(Echo):
    def __init__(self,scene,ref,mode):
        super().__init__(scene,ref)
        self.A=paths(scene,mode)

    def fields(self,phi,theta):
        # Shift separability is lost. Always rebuild the complete surface.
        need(phi.ndim==theta.ndim==1,'one setting')
        return self.A@self.full(phi,theta).T


def plane(folder,config=SENSE,base=None):
    mobile={}
    for k in range(7):
        rows=read(folder/'polish'/('group-%d.json'%k))
        for t in rows['results']:
            mobile[t['name'],t['index']]=t
    need(len(mobile)==24,'all MIS source pairs')
    fields={}
    words={tuple(row['key']):row for row in load(folder/'search')}
    for u in read(folder/'last.json'):
        key=tuple(u['key'])
        need(key in words and words[key]['sinr']<=u['sinr']+1.e-8,'final electronic control')
        words[key]=u
    for key,A,p,v in controls(base,config=config):
        name,sign,f,j,i,b=key
        if sign!=-1:continue
        w=alphabet(b)[words[key]['word']]if b else unpack(v['phase'])
        fields[name,f,j,i,b]=w
    need(len(fields)==270,'all corresponding RIS comparators')
    return mobile,fields


def mapped(t,reverse=False,exchange=False):
    angles=np.asarray(t['chosen']['x'])
    a=angles[:100].reshape(10,10)
    b=angles[100:].reshape(8,8)
    if reverse:
        a=-a[::-1,::-1]
        b=-b[::-1,::-1]
    if exchange:a,b=a.T,b.T
    row=np.repeat(np.arange(10.),10)
    return np.r_[a.ravel()+(2.*math.pi/3.)*row,b.ravel()]


def rephase(v,z,tag):
    after,log=polish(v,z)
    return after,dict(source=tag,**log)


def mobile_fit(v,t):
    """Try all planar symmetry copies, no planar symmetry in the objective."""
    x=mapped(t)
    level=score(v,x)
    states=[x]
    log=[dict(source='fixed',final=level)]
    for flag in range(4):
        old=mapped(t,flag&1,flag&2)
        z,item=rephase(v,old,'planar-%d'%flag)
        states.append(z)
        log.append(item)
    result=select(v,states,log,level)
    return result


def electrical(A,p,table):
    rows=[]
    for d in solve_field(A,p):
        i,b=d['target'],d['bits']
        R=np.vstack((A[i],np.delete(A,i,axis=0)))
        old=table[i,b]
        def value(y):
            e=p*abs(R@y)**4
            return float(e[0]/(1.+e[1:].sum()))
        fixed=value(old)
        if b:
            search=advance(R,p,d)
            fresh=search['sinr'];high=search['upper']
        else:
            search=None
            fresh=d['sinr'];high=d['upper']
        # If a budget leaves sectors open, the old design remains legal too.
        best=max(fresh,fixed)
        need(best<=high+1.e-8,'sphere upper bound')
        rows.append(dict(target=i,bits=b,held=fixed,fresh=fresh,sinr=best,
                         upper=max(high,best),initial=d,improved=search))
    return rows


def run(position,inputs,config=SENSE):
    sources,command=inputs
    mode=DENSITY[position//24]
    name=list(GAINS)[(position//12)%2]
    f,j,index,scene=indexed(config)[position%12]
    ref=GAINS[name]
    v=Curved(scene,ref,mode)
    t=sources[name,index]
    m=mobile_fit(v,t)
    table={(i,b):command[name,f,j,i,b]for i in range(v.k)for b in (0,1,2)}
    e=electrical(v.A,v.eta,table)
    return dict(id=position,figure=f,point=j,index=index,scale=name,mode=mode,
                wavelength=WAVELENGTH,radius=RADIUS,mobile=m,electronic=e)



def generate(folder,source=HERE,config=SENSE,begin=0,end=48,base=None):
    need(0<=begin<end<=48,'block')
    folder.mkdir(exist_ok=True,parents=True)
    z=plane(source,config,base)
    for n in range(begin,end):
        t=run(n,z,config)
        dump(folder/('field-%02d.json'%n),t)
        q=t['mobile']
        print(t['mode'],t['scale'],t['figure'],t['point'],q['old'],q['metrics']['worst'])


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--folder',type=Path,required=True)
    cli.add_argument('--base',type=Path)
    cli.add_argument('--source',type=Path,default=HERE)
    cli.add_argument('--begin',type=int,default=0)
    cli.add_argument('--end',type=int,default=48)
    args=cli.parse_args()
    generate(args.folder,args.source,begin=args.begin,end=args.end,base=args.base)
