"""Independent field evaluation and optional exhaustive sector verification.

Use explicit positions, a separate angular sweep for the support, and
a forward list of incremental fields instead of dictionaries of words.
"""
from signed_paths import (np,math,need,unpack,read,SENSE,HERE,slots,indexed,
                          GAINS,SIGNS,Path)
from projected import load

STEP=2.e-8


def directions(fig,j):
    if fig==15:
        pairs=[(x,t)for t in (30,70)for x in (0,90)]
    else:
        need(fig==16 and 0<=j<=5,'direction set')
        az=[45.]if j==0 else [90*i/j for i in range(j+1)]
        pairs=[(x,50)for x in az]
    return np.array([(math.sin(math.radians(t))*math.cos(math.radians(a)),
                      math.sin(math.radians(t))*math.sin(math.radians(a)))for a,t in pairs])


def factor(fig,j,name):
    dbm=15+3*j if fig==15 else 30
    a=4.096e-6 if name=='archived'else 10.**(-7.388)
    return a*10.**((dbm-30.)/10.)


def steering(fig,j,sign):
    coords=np.indices((10,10)).reshape(2,-1)
    return np.exp(2j*np.pi/3*((directions(fig,j)+[sign,0.])@coords))


def ratio(A,x,p):
    power=p*abs(A@x)**4
    return float(power[0]/(1.+math.fsum(power[1:])))


def roots(b):
    need(b in [1,2],'alphabet')
    return np.array([1.,-1.] if b==1 else [1.,1j,-1.,-1j],complex)


def response_bound(c,b):
    if not b:return math.fsum(abs(c))
    step=2.*math.pi/(2**b)
    base=c*np.exp(-1j*step*np.floor(np.angle(c)/step+.5))
    change=base[np.argsort(np.angle(base))]
    sums=base.sum()+np.r_[0,np.cumsum((np.exp(1j*step)-1.)*change)]
    return float(max(abs(sums)))


def original(A,p,b,r):
    x=unpack(r['phase'])
    need(x.shape==(100,)and max(abs(abs(x)-1.))<1.e-10,'unit modulus')
    if b:
        need(max(abs(x**(2**b)-1.))<1.e-9,'discrete code')
    y=ratio(A,x,p)
    w=unpack(r['weights'])
    h=response_bound(A[0]-w@A[1:],b)
    high=((p**.25*(h+1.e-8))**(4/3)+sum(abs(w)**(4/3)))**3
    need(abs(y-r['sinr'])<1.e-8 and abs(high-r['upper'])<1.e-8 and y<=high+1.e-8,
         'source controls and weights')
    return y,float(high)


def decode(digits,b):
    d=np.array(digits)
    need(d.shape==(100,)and d.dtype.kind in 'iu' and d.min()>=0 and d.max()<2**b,'phase word')
    return roots(b)[d]


def region_max(A,p,picked,options,allowance):
    """Independent list expansion on field differences, in spatial order."""
    y=(A@picked)[None,:]
    remaining=np.array([allowance])
    for i,alternatives in options:
        phase=np.array([z[0]for z in alternatives])
        loss=np.array([z[1]for z in alternatives])
        row,col=np.where(remaining[:,None]>=loss[None,:])
        need(len(row)<=2500000,'unexpected list width')
        y=y[row]+(phase[col]-picked[i])[:,None]*A[:,i]
        remaining=remaining[row]-loss[col]
    energy=p*abs(y)**4
    return len(y),float((energy[:,0]/(1.+energy[:,1:].sum(axis=1))).max())


def bounded(A,p,b,initial,price,record,direct):
    """Cover all possible phases of the residual or desired signal."""
    n=record['bins']
    need(n==96,'sector count')
    u=decode(record['word'],b)
    kept=ratio(A,u,p)
    need(abs(record['initial']-initial)<1.e-8 and
         abs(record['value']-kept)<1.e-8 and kept>=initial-1.e-8,'incumbent')
    alphabet=roots(b)
    h=2.*math.pi/len(alphabet)/n
    c=math.cos(h/2.)
    high=kept
    pending=set(record['unresolved'])
    need(len(pending)==len(record['unresolved']) and pending<=set(range(n)),'open sectors')
    if direct:
        need(len(record['sectors'])==n,'direct sectors')
    total=0
    for j in range(n):
        w=price
        if direct:
            d=record['sectors'][j]
            if d['price'] is not None:w=unpack(d['price'])
            need((j in pending)==(d['status']=='bounded'),'flag')
        g=(A[0]-w@A[1:])*np.exp(-1j*h*(j+.5))
        raw=(g[None,:]*alphabet[:,None]).real
        best=np.max(raw,axis=0)
        peak=math.fsum(best)
        fee=math.fsum(abs(w)**(4./3.))
        if j in pending:
            dmax=(max(0.,peak)+STEP)/(1. if direct else c)
            top=((p**.25*dmax)**(4./3.)+fee)**3
            high=max(high,top/(c**4 if direct else 1.))
            continue
        # A slightly narrower guard still includes all mathematical
        # contenders but tolerates an independent summation order.
        required=initial**(1./3.)*(c**(4./3.)if direct else 1.)-fee
        need(not direct or required>0.,'valid directional cutoff')
        cutoff=max(0.,required)**.75/p**.25*(1. if direct else c)
        room=peak-cutoff+1.e-8
        if room<0.:continue
        need(not direct or d['status']=='scored','nonempty direct region')
        word=alphabet[raw.argmax(axis=0)]
        ids,k=np.nonzero((best[None,:]-raw)<=room)
        options={}
        for i,col in zip(ids,k):
            options.setdefault(col,[]).append((alphabet[i],best[col]-raw[i,col]))
        count,optimum=region_max(A,p,word,[(i,s)for i,s in sorted(options.items())if len(s)>1],room)
        need(optimum<=kept+1.e-8,f'better admissible word {optimum} > {kept}')
        total+=count
    need(total<=record['trials'] and high<=record['upper']+1.e-8 and
         abs(high-record['upper'])<1.e-7*(1.+high),'envelope width')
    return kept,high,total


def discrete(A,p,b,r,item,full,y,high):
    x=decode(item['word'],b)
    val=ratio(A,x,p)
    need(abs(val-item['sinr'])<1.e-8 and val>=y-1.e-8 and
         abs(item['first']-y)<1.e-8,'actual endpoint')
    flips=int(min(np.sum(abs(x-a*unpack(r['phase']))>1.e-9)for a in roots(b)))
    need(flips==item['changes'],'alphabet distance')
    start=y
    count=checks=0
    for field in ['residual','desired']:
        e=item[field]
        if e is None:continue
        count+=e['trials']
        size=len(e['unresolved'])
        if full:
            start,estimate,recount=bounded(A,p,b,start,unpack(r['weights']),e,field=='desired')
            need(0.<=estimate<=e['upper']+1.e-8,'verified high')
            checks+=recount
        high=min(high,e['upper'])
    need(abs(item['upper']-high)<1.e-8 and val<=high+1.e-8,'final interval')
    return val,max(high,val),flips,count,size,checks


def verify(rows,config=SENSE,base=None,full=False):
    layouts=indexed(config)
    changes={tuple(v['key']):v for v in rows}
    need(len(changes)==len(rows)==540,'discrete coverage')
    result=[]
    for gain in GAINS:
        for sign in SIGNS:
            for t,(f,j,k,_)in zip(slots(base,sign,gain),layouts,strict=True):
                A=steering(f,j,sign)
                p=factor(f,j,gain)
                need((t['figure'],t['point'],t['index'],t['incidence'])==
                     (f,j,k,sign),'layout key')
                targets={(r['target'],r['bits']):r for r in t['values']}
                need(len(targets)==len(t['values'])==3*len(A),'all targets')
                for b in [1,2,0]:
                    for i in range(len(A)):
                        B=A[[i]+[t for t in range(len(A))if i!=t]]
                        r=targets[i,b]
                        y,high=original(B,p,b,r)
                        val=y;limit=high;test=attempts=0;open_cells=0;flips=0
                        if b:
                            item=changes.pop((gain,sign,f,j,i,b))
                            val,limit,flips,attempts,open_cells,test=discrete(B,p,b,r,item,full,y,high)
                        result.append(dict(scale=gain,incidence=sign,figure=f,point=j,target=i,
                           bits=b,before=y,holder=high,after=val,upper=max(limit,val),
                           flips=flips,scored=attempts,open_sectors=open_cells,verified=test))
    need(len(result)==810 and not changes,'all stored words used')
    return result


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--base',type=Path)
    cli.add_argument('--search',type=Path,default=HERE/'search')
    cli.add_argument('--full',action='store_true')
    opt=cli.parse_args()
    q=verify(load(opt.search),base=opt.base,full=opt.full)
    print(len(q),'controls and',sum(x['verified']for x in q),'verified word evaluations')
