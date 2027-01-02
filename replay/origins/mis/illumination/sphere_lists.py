"""Complete any outstanding sector lists for spherical-wave hardware."""
from final_lists import exhaust,recount,ratio,decode,Path,read,need,dump
from two_legs import HERE,indexed,SENSE,paths,level,GAINS,np


def open_sets(home=HERE,config=SENSE):
    inputs=indexed(config)
    for n in range(48):
        t=read(home/'distances'/('field-%02d.json'%n))
        f,j,tag,scene=inputs[n%12]
        need(t['id']==n and t['index']==tag,'distance model')
        A=paths(scene,t['mode'])
        p=level(scene,GAINS[t['scale']])
        for u in t['electronic']:
            d=u['improved']
            if d and d['desired'] and d['desired']['unresolved']:
                i,b=u['target'],u['bits']
                B=np.vstack((A[i],np.delete(A,i,axis=0)))
                key=(n,i,b)
                yield key,B,p,b,dict(**d,key=list(key))


def solve(home=HERE,config=SENSE):
    return [exhaust(A,p,b,d)for key,A,p,b,d in open_sets(home,config)]


def verify(endpoint,home=HERE,config=SENSE,full=False):
    out={tuple(t['key']):t for t in endpoint}
    need(len(out)==len(endpoint),'duplicate index')
    count=total=0
    for key,A,p,b,d in open_sets(home,config):
        q=out[key]
        after=ratio(A,decode(q['word'],b),p)
        need(abs(after-q['sinr'])<1.e-8 and abs(d['sinr']-q['before'])<1.e-8 and
             d['sinr']<=after+1.e-8 and after<=d['upper']+1.e-8,'final values')
        for i in d['desired']['unresolved']:
            need(d['desired']['sectors'][i]['price'] is not None,'phase-sector weight')
        if full:total+=recount(A,p,b,d,q)
        count+=1
    need(count==len(endpoint),'all final records')
    return total



if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--home',type=Path,default=HERE)
    cli.add_argument('--write',action='store_true')
    cli.add_argument('--full',action='store_true')
    args=cli.parse_args()
    path=args.home/'sphere-last.json'
    if args.write:dump(path,solve(args.home))
    rows=read(path)
    print(len(rows),'final target controls,',verify(rows,args.home,full=args.full),
          'independent word evaluations')
