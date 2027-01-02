"""Every integral motion limit for a finite library of phase commands.

Solve a max-min resource recursion, then independently invert all its
distinct levels with the shortest-travel algorithm. No trajectory can
change the pair of phase commands between users.
"""
from visit_report import HOME, EPS, STAGES, load, read, inputs, table
from visit_model import Visit, np, need
from schedule import spread
from route import feasible, recover, geometry

OPTIONS=('main','static','B1','B2','B4')


def staircase(power):
    """Power from one fixed pattern, all limits from zero through saturation."""
    k,h,w=power.shape
    origin=(np.arange(h)[:,None]+np.arange(w))
    # An optimal free schedule exists with this cost or less. Cut off
    # allocations above the cost of independently taking a maximum.
    direct=np.argmax(power.reshape(k,-1),axis=1)
    a,b=np.divmod(np.r_[0,direct,0],w)
    top=int(abs(np.diff(a)).sum()+abs(np.diff(b)).sum())
    do=np.arange(top+1)
    cost=np.where(origin<=do[:,None,None],-power[0],np.inf)
    for cell in power[1:]:
        cost=np.maximum(spread(cost),-cell)
    left=do[:,None,None]-origin
    by_stop=cost[np.maximum(left,0),np.arange(h)[:,None],np.arange(w)]
    best=-np.min(np.where(left>=0,by_stop,np.inf),axis=(1,2))
    need((np.diff(best)>=0).all() and best[0]==power[:,0,0].min() and
         best[-1]==power.max((1,2)).min(),'floor range')
    need(top%2==0 and (best[0:-1:2]==best[1::2]).all(),'even length')
    # Every distinct optimum is attained at its threshold. A strictly
    # better power first becomes feasible at the next change, or never.
    at=np.r_[0,np.flatnonzero(np.diff(best)>0)+1]
    val=best[at]
    need((feasible(power,val)==at).all(),'inverse at all thresholds')
    nxt=feasible(power,np.nextafter(val,np.inf))
    need((nxt[:-1]==at[1:]).all() and nxt[-1]>top and nxt[-1]>=10000000,
         'no omitted earlier improvement')
    return best[:at[-1]+1:2]


def matrices(item,row,first):
    obj=Visit(item,first)
    angles=[obj.mobile,obj.fixed]+[np.array(t['x']) for t in row['levels']]
    return [.01*abs(obj.fields(*obj.angles(x))).reshape(obj.k,obj.h,obj.w)**2 for x in angles]


def at(scores,steps):
    return [float(scores[min(len(scores)-1,int(n)//2)])for n in steps]


def solve(item,row,first):
    scores=[staircase(power) for power in matrices(item,row,first)]
    trip=item['trip']
    maximum=max(len(y)for y in scores)
    values=np.stack([np.pad(y,(0,maximum-len(y)),mode='edge')for y in scores])
    best=values.max(0)
    choice=values.argmax(0)
    changes=np.r_[0,np.flatnonzero(np.diff(best)>0)+1]
    # Do not collapse close ties in the schedule. The reported threshold
    # counts use a separate common tolerance of one millionth in linear SNR.
    rows=[[2*int(i),OPTIONS[choice[i]],float(best[i])]for i in changes]
    def compare(a,b,msg):
        need(np.max(abs(np.array(a)-np.array(b)))<1.e-7,msg)
    compare(at(scores[0],[trip*j for j in (0,1,2,4,8,16)]),item['values'],'main trace')
    compare(values[0,-1],item['free'],'unrestricted trace')
    compare(values[1],item['first'],'transparent second layer')
    for j,mult in enumerate(STAGES):
        act=row['levels'][j]
        compare(at(scores[j+2],[trip*mult])[0],act['exact']*row['scale'],'re-scheduled visit')
    return dict(code=item['code'],envelope=rows,
                main=[[2*int(i),float(v)]for i,v in enumerate(scores[0]) if i==0 or v>scores[0][i-1]],
                examined=int(sum(len(z)for z in scores)),
                changes=int(sum(1+(np.diff(z)>0).sum()for z in scores)))


def compute(folder=HOME):
    raw,items,states=load(folder)
    first=read(HOME/'first.json')
    return [solve(item,states[code]['action'],first)for code,item in items.items()]


def score(steps,budget):
    return next(v[-1]for v in reversed(steps) if v[0]<=budget)


def distance(steps,target):
    return next((z[0]for z in steps if z[-1]>=target-EPS),-1)


def row_info(point,data):
    a,b=data['main'],data['envelope']
    old=a[-1][-1]
    new=b[-1][-1]
    need(abs(point['free_pool']-new)<1.e-7,'free rank')
    z={k:point[k]for k in ('figure','point','code','trip')}
    for name,series in (('main',a),('menu',b)):
        z[name+'_changes']=len(series)-1
        z[name+'_95_old']=distance(series,.95*old)
        z[name+'_100_old']=distance(series,old)
        z[name+'_95_best']=distance(series,.95*new)
        z[name+'_100_best']=distance(series,new)
        z[name+'_exceeds_static']=next((x[0]for x in series
                                  if x[-1]>point['comparator_upper']+EPS),-1)
    z.update(main_snr=old,menu_snr=new)
    for j in (0,*STAGES):
        z['at_'+str(j)]=score(b,j*z['trip'])
        ref=point['first_only'] if j==0 else point['joint_'+str(j)]
        need(z['at_'+str(j)]>=ref-EPS,'joint in menu')
    return z


def budget_table(points,data):
    info={entry['code']:entry for entry in data}
    need(len(info)==len(data)==705,'distinct curves')
    return [row_info(p,info[p['code']])for p in points]


def route_example(item,row,first,limit):
    need(type(limit)is int and limit>=0,'nonnegative integer')
    tab=matrices(item,row,first)
    v,i=max((at(staircase(a),[limit])[0],-j)for j,a in enumerate(tab))
    a=tab[-i]
    d=geometry(a)
    path=recover(a,v,d)
    route=np.r_[0,path,0]
    length=int(d[route[1:],route[:-1]].sum())
    need(length<=limit,'length')
    return dict(code=item['code'],budget=limit,pattern=OPTIONS[-i],score=v,moves=length,stops=path)


if __name__=='__main__':
    import argparse
    import json
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('geometry')
    cli.add_argument('steps',type=int)
    cli.add_argument('--folder',type=type(HOME),default=HOME)
    args=cli.parse_args()
    _,unique,controls=load(args.folder)
    tag=args.geometry
    print(json.dumps(route_example(unique[tag],controls[tag]['action'],
                     read(HOME/'first.json'),args.steps)))
