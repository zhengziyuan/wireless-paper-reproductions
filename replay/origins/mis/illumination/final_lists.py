"""Finish open sectors with the improved floor and bounded-memory enumeration.

Every prefix kept here has at least one completion in the loss ball.
The final pool stores fields and two packed words instead of one row of
100 complex unit roots per candidate. Nothing is rounded to counts.
"""
from check_words import (steering,factor,ratio,decode,roots,need,np,math,HERE,Path,
                         read,unpack,verify)
from projected import load,classification
from signed_paths import dump
from alphabet import encode

BLOCK=48000


def blocks(A,reference,options,room):
    n=A.shape[1]
    unit=A@reference
    def extend(k,remaining,fields,code):
        if k==len(options):
            yield fields,code
            return
        idx,values,cost=options[k]
        branch,rank=np.nonzero(remaining[:,None]>=cost[None,:])
        change=((values-reference[idx])[:,None]*A[:,idx])
        for pos in range(0,len(branch),BLOCK):
            u=branch[pos:pos+BLOCK]
            c=rank[pos:pos+BLOCK]
            digits=code[u].copy()
            digits[:,k//32]|=c.astype(np.uint64)<<np.uint64(2*(k%32))
            yield from extend(k+1,remaining[u]-cost[c],fields[u]+change[c],digits)
    yield from extend(0,np.array([room]),unit[None,:],np.zeros((1,(len(options)+31)//32),np.uint64))


def decode_record(code,reference,options):
    z=reference.copy()
    for k,(idx,values,_) in enumerate(options):
        choice=(int(code[k//32])>>(2*(k%32)))&3
        z[idx]=values[choice]
    return z


def exhaust(A,p,bits,data):
    current=decode(data['word'],bits)
    floor=ratio(A,current,p)
    best=floor
    r=data['desired']
    need(bool(r and r['unresolved']),'expected unresolved direct sectors')
    n=r['bins']
    h=2.*math.pi/(n*2**bits)
    cosine=math.cos(h*.5)
    q=roots(bits)
    counts=[]
    for j in r['unresolved']:
        E=A*np.exp(-1j*(j+.5)*h)
        w=unpack(r['sectors'][j]['price'])
        _,_,room,ids,cost,order=classification(E,p,bits,floor,w,cosine)
        total=0
        if room>=0.:
            top=q[order[:,0]]
            options=[]
            for k in np.argsort(-cost[:,1],kind='stable'):
                idx=ids[k]
                mask=cost[k]<=room
                options.append((idx,q[order[idx,mask]],cost[k,mask]))
            for F,code in blocks(A,top,options,room):
                power=p*abs(F)**4
                val=power[:,0]/(1.+power[:,1:].sum(axis=1))
                i=int(val.argmax())
                total+=len(val)
                if val[i]>best+1.e-11:
                    candidate=decode_record(code[i],top,options)
                    actual=ratio(A,candidate,p)
                    need(abs(val[i]-actual)<1.e-8,'incremental summation')
                    if actual>best:current,best=candidate,actual
        counts.append([j,total])
    need(best<=data['upper']+1.e-8,'previous upper bound')
    return dict(key=data['key'],before=floor,sinr=best,word=encode(current,bits),
                counts=counts,trials=sum(t[1]for t in counts))


def fields(key):
    scale,sign,f,j,i,b=key
    A=steering(f,j,sign)
    p=factor(f,j,scale)
    return A[[i]+[t for t in range(len(A))if t!=i]],p,b


def unresolved(rows):
    return [k for k,t in enumerate(rows)if t['desired']and t['desired']['unresolved']]


def solve(rows):
    return [exhaust(*fields(rows[k]['key']),rows[k])for k in unresolved(rows)]


def recount(C,p,bits,first,t):
    # Direct projection with a separate ordering and the independent
    # forward field accumulator. Large regions are tiled by low-cost cells.
    from check_words import region_max
    q=roots(bits)
    z=decode(t['word'],bits)
    floor=ratio(C,decode(first['word'],bits),p)
    value=ratio(C,z,p)
    d=first['desired']
    h=2.*math.pi/(2**bits*d['bins'])
    factor=math.cos(h*.5)**(4./3.)
    numbers=dict(t['counts'])
    need(list(numbers)==d['unresolved'] and sum(numbers.values())==t['trials'],'sector coverage')
    checked=0
    for j in d['unresolved']:
        w=unpack(d['sectors'][j]['price'])
        cut=floor**(1./3.)*factor-math.fsum(abs(w)**(4./3.))
        need(cut>0.,'projection is necessary')
        R=np.exp(-1j*h*(j+.5))*(C[0]-w@C[1:])
        projections=(q[:,None]*R).real
        local=np.max(projections,axis=0)
        allowed=math.fsum(local)-cut**.75/p**.25+1.e-8
        if allowed<0.:continue
        start=q[np.argmax(projections,axis=0)]
        choices=[]
        for i,x in enumerate((local-projections).T):
            available=[(phase,loss)for phase,loss in zip(q,x)if loss<=allowed]
            if len(available)>1:choices.append((i,available))
        choices.sort(key=lambda z:sorted(v for _,v in z[1])[1])
        branch=0
        limit=numbers[j]
        jobs=[(start,allowed)]
        while choices and limit>350000*len(jobs)and branch<9:
            idx,opts=choices.pop(0)
            new=[]
            for beam,rem in jobs:
                for u,fee in opts:
                    if fee<=rem:
                        bg=beam.copy()
                        bg[idx]=u
                        new.append((bg,rem-fee))
            jobs=new
            branch+=1
        counted=0
        for beam,rem in jobs:
            size,maximum=region_max(C,p,beam,list(reversed(choices)),rem)
            need(maximum<=value+1.e-8,'missed direct winner')
            counted+=size
        need(counted<=limit,'unexpected sector population')
        checked+=counted
    return checked


def apply(rows,summary,proof,full=False):
    keys=unresolved(rows)
    by={tuple(t['key']):t for t in proof}
    need(len(by)==len(proof)==len(keys),'complete final block')
    out={tuple(t[k]for k in ['scale','incidence','figure','point','target','bits']):t for t in summary}
    for t in summary:
        t['early_open']=t['open_sectors']
        t['early_after']=t['after']
        t['early_upper']=t['upper']
        t['extra_flips']=0
    for number in keys:
        q=rows[number]
        key=tuple(q['key'])
        t=by.pop(key)
        r=out[key]
        A,p,b=fields(key)
        value=ratio(A,decode(t['word'],b),p)
        need(abs(value-t['sinr'])<1.e-8 and r['after']<=value+1.e-8 and
             abs(r['after']-t['before'])<1.e-8 and value<=r['upper']+1.e-8,'final levels')
        if full:r['verified']+=recount(A,p,b,q,t)
        from alphabet import count_changes
        r['extra_flips']=count_changes(decode(q['word'],b),decode(t['word'],b),b)
        r['scored']+=t['trials']
        r['after']=value
        r['upper']=min(value+2.e-10*(1.+value),max(value,r['upper']))
        r['open_sectors']=0
    need(not by,'all proofs checked')
    return summary



if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--search',type=Path,default=HERE/'search')
    cli.add_argument('--base',type=Path)
    cli.add_argument('--proof',type=Path,default=HERE/'last.json')
    cli.add_argument('--write',action='store_true')
    cli.add_argument('--full',action='store_true')
    args=cli.parse_args()
    rows=load(args.search)
    if args.write:
        result=solve(rows)
        dump(args.proof,result)
    else:result=read(args.proof)
    first=verify(rows,base=args.base,full=args.full)
    all_rows=apply(rows,first,result,args.full)
    print(len(result),'extended cases,',sum(q['scored']for q in all_rows),'word evaluations,',
          sum(q['verified']for q in all_rows),'independent evaluations')
