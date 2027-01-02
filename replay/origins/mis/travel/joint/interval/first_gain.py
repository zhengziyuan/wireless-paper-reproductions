"""How early can the retained phase commands guarantee a strict gain?"""
from functools import lru_cache
from static_bound import EPS, T, display, need
from strict_motion import table, pairs, lift, path_length


def cost(scores,H,W,required):
    """Shortest closed visit meeting an integer threshold at each user."""
    stop = (len(scores)+1)*(H+W)+1
    costs = [j//W+j%W for j in range(H*W)]
    for row in scores:
        costs = [c if v >= required else stop for c,v in zip(costs,row,strict=True)]
        if min(costs)==stop:
            return None
        lift(costs,H,W)
    return costs[0]


@lru_cache(None)
def distances(H,W):
    return tuple(tuple(abs(a//W-b//W)+abs(a%W-b%W) for b in range(H*W))
                 for a in range(H*W))


def count_paths(scores,H,W,required):
    """Second recursion. Count ordered stop lists rather than traversed edges."""
    D = distances(H,W)
    prev = {0:(0,1,())}
    last = (required,)+(required-1,)*(H*W-1)
    for row in (*scores,last):
        nxt = {}
        for j,v in enumerate(row):
            if v < required:
                continue
            d = D[j]
            best = None
            for i,(c,n,path) in prev.items():
                value = c+d[i]
                if best is None or value < best:
                    best,number,choice = value,n,path
                elif value==best:
                    number += n
            if best is not None:
                nxt[j] = best,number,choice+(j,)
        prev = nxt
    need(0 in prev, 'attainable score for traceback')
    best,number,route = prev[0]
    path = route[:-1]
    need(path_length(path,H,W)==best, 'traceback cost')
    need(all(row[p]>=required for row,p in zip(scores,path,strict=True)), 'attained threshold')
    return best,number,path


def thresholds(commands,H,W,cap,level):
    # If the true score is strictly greater than level, z+2 > level.
    # Conversely z-1 > level implies a strict gain.
    if cap <= level:
        return {},{}
    opt,guaranteed = {},{}
    for name,scores in commands.items():
        a = cost(scores,H,W,level-1)
        if a is not None:
            opt[name] = a
            b = cost(scores,H,W,level+2)
            if b is not None:
                need(a <= b, 'nested allowed stops')
                guaranteed[name] = b
    return opt,guaranteed


def first_gain(geom,base,commands,static):
    m,n,k,_ = geom
    H,W = m[0]-n[0]+1,m[1]-n[1]+1
    # A transparent slider reproduces the stationary first layer.
    y = table(m,(0,0),k,pairs(base),())
    library = {'main':commands['main'],'static':[r*(H*W) for r in y],
               **{f'B{t}':commands[f'B{t}'] for t in (1,2,4)}}
    cap = (m[0]*m[1])**2*(T//100)
    key,low,high = static
    threshold = high+EPS
    possible,certain = thresholds(library,H,W,cap,threshold)
    # Exact minimum relative to the verified upper and stated tolerance.
    need(possible.get('main')==certain.get('main') and
         min(possible.values(),default=None)==min(certain.values(),default=None),
         'no unresolved length at the upper threshold')
    optimistic = min((a for q in library.values()
                      if (a:=cost(q,H,W,low+EPS-1)) is not None),default=None) if cap>low+EPS else None
    result = dict(comparator=key,trip=2*(H+W-2),main=certain.get('main',-1),
                  menu=min(certain.values(),default=-1),
                  possible_from=optimistic if optimistic is not None else -1,
                  selected='',routes_lo='',routes_hi='',route_lo='',stops='')
    if not certain:
        return result
    winner = min(certain,key=certain.get)
    scores = library[winner]
    cost1,count1,path = count_paths(scores,H,W,threshold+2)
    cost2,count2,_ = count_paths(scores,H,W,threshold-1)
    value = min(row[j] for row,j in zip(scores,path,strict=True))-1
    need(cost1==cost2==result['menu'] and value>threshold and
         1 <= count1 <= count2 and 0 <= result['possible_from'] <= cost1,
         'shortest retained witness')
    result.update(selected=winner,routes_lo=count1,routes_hi=count2,
                  route_lo=display(value),stops=' '.join(map(str,path)))
    return result


def aggregate(data):
    table = []
    for f in (9,10,11):
        items = [r for r in data if r['figure']==f]
        ok = [r for r in items if r['menu']>=0]
        table.append(dict(figure=f,entries=len(items),main=sum(r['main']>=0 for r in items),
                menu=len(ok),earlier=sum(r['main']>r['menu'] for r in ok),
                new=sum(r['main']<0 for r in ok),
                one_trip=sum(r['menu']<=r['trip'] for r in ok),
                two_trips=sum(r['menu']<=2*r['trip'] for r in ok),
                four_trips=sum(r['menu']<=4*r['trip'] for r in ok),
                sharp=sum(r['possible_from']==r['menu'] for r in ok),
                excluded=sum(r['possible_from']<0 for r in items),
                distinct_counts=sum(r['routes_lo']!=r['routes_hi'] for r in ok),
                unique=sum(r['routes_hi']==1 for r in ok)))
    return table
