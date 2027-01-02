"""Global travel curves for the nine one- or two-direction cases of Figure 11.

There is no phase library here. A translation gives disjoint chains. One
period of a common comparison angle gives a finite list of chain commands.
The code encloses both the bound and its construction with integers.
"""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path

from static_bound import HERE, T, S, EPS, axes, display, dy, need, number, turn
from strict_motion import complex_center, overlap, path_length, table, test_route


def shapes():
    for w in (36,16,4):
        yield (1,64),(1,w),2
        yield (1,64),(1,w),4
    for d in (6,4,2):
        yield (8,8),(d,d),2


def label(m,n,k):
    return f'{m[0]}x{m[1]}-{n[0]}x{n[1]}-{k}'


def axis(m,j):
    # Only one coordinate of the steering difference is nonzero.
    return j if m[0]==1 else j//m[1]


def paths(m,n,a,b):
    """Directed edges join the two locations of each movable cell."""
    size = m[0]*m[1]
    if a==b:
        return [(h,) for h in range(size)]
    pos = overlap(m,n)
    follows = dict(zip(pos[a],pos[b],strict=True))
    used = set(pos[b])
    result = []
    for r in range(size):
        if r in used:
            continue
        p = [r]
        while p[-1] in follows:
            p.append(follows[p[-1]])
            need(len(p)<=size, 'translation forest')
        result.append(tuple(p))
    need(sorted(h for p in result for h in p)==list(range(size)), 'partition')
    return result


def descriptor(m,p):
    return len(p),sum(axis(m,h) for h in p)


@lru_cache(None)
def delta(k):
    # k=4 uses only the cosine coordinate of the line array. k=2 here
    # refers to the square array. The line at k=2 is handled analytically.
    need(k in (2,4), 'two rays')
    axis_id = int(k==4)
    return axes(k,1)[axis_id] - axes(k,0)[axis_id]


@lru_cache(None)
def pieces(k,length,total):
    """Branch changes for a chain, over one period in turns."""
    base = total*delta(k)
    x = base + number(length,257) + number(1,2)
    j = x.lo//S
    need(j==x.hi//S, 'unambiguous branch at origin')

    def vector(q):
        return dy.scale(turn((base-q)/(2*length)), length)

    phase = vector(j)
    events = []
    for h in range(j,j+length):
        boundary = (number(2*h+1,2)-base)/length
        z = vector(h+1)
        events.append((boundary,h,dy.sub(z,phase)))
        phase = z
    need(events[0][0].lo*257 > S and events[-1][0].hi*257 < 258*S,
         'all branch changes within the full period')
    return j,vector(j),events


@lru_cache(None)
def envelope(k,signature):
    """Maximum squared amplitude for one collection of disjoint chains.

    Repeated (length,total) components can make their switches together.
    Ties of different types require identical symbolic breakpoints.
    """
    z = (dy.ZERO,dy.ZERO)
    events = []
    for (length,total),count in signature:
        j,v,changes = pieces(k,length,total)
        z = dy.add(z,dy.scale(v,count))
        for x,h,dv in changes:
            events.append((x,length,total,h,dy.scale(dv,count)))
    events.sort(key=lambda item:item[0].lo)
    best = dy.energy(z)
    left,right,winner = best.lo,best.hi,0
    previous = None
    for i,(point,length,total,j,v) in enumerate(events,1):
        if previous is not None and previous[0].hi >= point.lo:
            _,r,q,h = previous
            # (2h+1-2q*delta)/(2r) == (2j+1-2total*delta)/(2length)
            need((2*h+1)*length==(2*j+1)*r and q*length==total*r,
                 'strictly ordered changes or symbolic equality')
        previous = point,length,total,j
        z = dy.add(z,v)
        val = dy.energy(z)
        if val.lo > left:
            winner,left = i,val.lo
        right = max(right,val.hi)
    # Every intermediate choice, including between ties, is realizable.
    # Record an integer branch label for every type of chain.
    heads = {key:pieces(k,*key)[0] for key,_ in signature}
    for _,length,total,_,_ in events[:winner]:
        heads[length,total] += 1
    low = (left*(T//100))//S
    high = -((-right*(T//100))//S)
    return low,high,heads


def optimum(m,n,k,a,b):
    chains = paths(m,n,a,b)
    kinds = Counter(descriptor(m,path) for path in chains)
    return envelope(k,tuple(sorted(kinds.items())))


def closure(a,b,H,W,k):
    route = [a,b] if k==2 else [a,b,b,a]
    steps = path_length(route,H,W)
    # For a line, a<=b. Serving endpoints in this order attains 2b.
    need(steps==2*(max(a//W,b//W)+max(a%W,b%W)), 'shortest closed visit')
    return steps,route


def build(m,n,k,a,b):
    """Explicit phase construction, returned as tight intervals in turns."""
    _,_,heads = optimum(m,n,k,a,b)
    where = overlap(m,n)
    first = {j:i for i,j in enumerate(where[a])}
    second = where[b]
    u,v = axes(k,0)
    x = [None]*(m[0]*m[1])
    y = [dy.ZERO if a==b else None for _ in first]
    for path in paths(m,n,a,b):
        count,total = descriptor(m,path)
        j = heads[count,total]
        h = (total*delta(k)-j)/(2*count)
        incoming = dy.ZERO
        for i,pos in enumerate(path):
            # The second-to-first effective phase ratio is exp(4*pi*i*h).
            ratio = 2*h - axis(m,pos)*delta(k)
            if i+1 < count:
                outgoing = incoming-ratio
                edge = first[pos]
                need(second[edge]==path[i+1] and y[edge] is None, 'one phase per slider cell')
                y[edge] = outgoing
            else:
                err = incoming-ratio-j
                need(err.lo <= 0 <= err.hi, 'last ratio modulo a whole turn')
                outgoing = dy.ZERO
            r,c = divmod(pos,m[1])
            x[pos] = -h-(r*u+c*v)-outgoing
            incoming = outgoing
    need(None not in x+y, 'all phases defined')
    return tuple(x),tuple(y)


def implemented(m,n,k,a,b,travel):
    """Second evaluation, by inserting the two physical layers explicitly."""
    if m[0]==1 and k==2:
        x = [-i*axes(2,0)[1] for i in range(64)]
        y = [dy.ZERO for _ in range(n[1])]
    else:
        x,y = build(m,n,k,a,b)
    phases = lambda p:tuple(complex_center(turn(q)) for q in p)
    scores = table(m,n,k,phases(x),phases(y))
    moves,route = closure(a,b,m[0]-n[0]+1,m[1]-n[1]+1,k)
    lo,hi,_ = test_route(scores,m,n,route,moves,travel)
    return lo,hi,route


def all_budgets(m,n,k):
    """Best over continuous phases and all routes, at every even budget."""
    need((m,n,k) in tuple(shapes()), 'covered geometry')
    H,W = m[0]-n[0]+1,m[1]-n[1]+1
    trip = 2*(H+W-2)
    stations = H*W
    by_cost = [[] for _ in range(trip+1)]
    if m[0]==1 and k==2:
        # The two targets have identical steering. Matched fixed phases
        # and a transparent slider reach the coherent limit without motion.
        exact = 64**2*(T//100)
        by_cost[0].append((exact,exact,0,0))
    else:
        for a,b in combinations_with_replacement(range(stations),2):
            moves,_ = closure(a,b,H,W,k)
            lo,hi,_ = optimum(m,n,k,a,b)
            need(0 < lo <= hi <= lo+2, 'pair resolution')
            by_cost[moves].append((lo,hi,a,b))
    lower = upper = 0
    output = []
    witness = None
    for budget in range(0,trip+1,2):
        changed = False
        for lo,hi,a,b in by_cost[budget]:
            if lo > lower:
                lower = lo
                witness = a,b
                changed = True
            upper = max(upper,hi)
        if changed:
            a,b = witness
            lo,hi,route = implemented(m,n,k,a,b,budget)
            need(lo <= upper and hi >= lower and upper-lo <= 5,
                 'direct command agrees with enclosure')
            moves = path_length(route,H,W)
        need(0 < lower <= upper <= lower+2 and moves<=budget, 'global travel interval')
        output.append(dict(budget=budget,lower=lower,upper=upper,
                           stops=' '.join(map(str,route)),moves=moves))
    return output


def crossing(rows,ref,scale=100,offset=0):
    """First budget attaining scale/100 of a reference plus an offset.

    Use the strict greater-than test. Every earlier budget must be
    ruled out by an upper bound, so equality never supplies evidence.
    """
    for q in rows:
        if 100*(q['lower']-offset) > scale*ref['upper']:
            return q['budget']
        need(100*(q['upper']-offset) <= scale*ref['lower'], 'threshold undecided')
    return None


def comparison(pilot=False):
    details = []
    totals = []
    for m,n,k in shapes():
        if pilot and n not in ((1,36),(6,6)):
            continue
        name = label(m,n,k)
        rows = all_budgets(m,n,k)
        base,last = rows[0],rows[-1]
        threshold = crossing(rows,base,offset=EPS)
        near = crossing(rows,last,95)
        full = crossing(rows,last,offset=-EPS)
        totals.append(dict(code=name,trip=last['budget'],beat_static=threshold,
                           above_95_percent=near,within_margin=full,
                           static_lo=display(base['lower']),static_hi=display(base['upper']),
                           mobile_lo=display(last['lower']),mobile_hi=display(last['upper']),
                           witness=last['stops'],moves=last['moves']))
        for t in rows:
            details.append(dict(code=name,steps=t['budget'],lower=display(t['lower']),
                                upper=display(t['upper']),stops=t['stops'],moves=t['moves']))
    return totals,details


def plot(compact,rows):
    """Closed-form envelope levels. Horizontal runs extend through odd steps."""
    ink,quiet = '#112C41','#385568'
    colors = ('#007566','#3F5AAF','#BC5A23')
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1180" height="765" viewBox="0 0 1180 765" role="img" aria-labelledby="title desc">',
        '<title id="title">The global SNR envelope as travel becomes available</title>',
        '<desc id="desc">Step curves for two effective directions. Six cases from Figure 11 and the exact thresholds for exceeding a stationary design.</desc>',
        '<rect width="1180" height="765" fill="#F8F8F5"/>',
        '<g font-family="DejaVu Sans,Arial,sans-serif">']

    def word(x,y,s,size=14,color=ink,align='start',weight=400):
        lines.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" '
                     f'text-anchor="{align}" font-weight="{weight}">{s}</text>')

    def scaled(n,d):
        m = (n*100+d//2)//d
        return f'{m//100}.{m%100:02}'

    def rule(a,b,c,d,color='#C5D3D5',width=1):
        lines.append(f'<path fill="none" stroke="{color}" stroke-width="{width}" d="M{a} {b} L{c} {d}"/>')

    word(32,44,'How far does a slider have to move?',30,weight=700)
    word(32,76,'Best possible worst-user SNR   /   All continuous phases and routes   /   Users served in azimuth order',17,quiet)
    for i,(title,width,cost,arms) in enumerate((
        ('1 × 64 line    ·    4 users',120,20,((1,36),(1,16),(1,4))),
        ('8 × 8 square    ·    2 users',24,4,((6,6),(4,4),(2,2))))):
        x = 70+i*578
        y = 398
        axis = 480
        word(x,120,title,19,weight=600)
        for v in (14,20,26,32,38,44):
            h = y-(v-14)*8
            rule(x,h,x+axis,h)
            word(x-13,h+5,v,14,quiet,'end')
        for distance in range(0,width+1,cost):
            p = x + distance*axis//width
            rule(p,y,p,y+6,quiet)
            word(p,y+24,distance,14,quiet,'middle')
        word(x+axis//2,y+52,'Steps, including the return',15,quiet,'middle')
        for z,n in enumerate(arms):
            name = label((8,8) if i else (1,64),n,2 if i else 4)
            group = [row for row in rows if row['code']==name]
            meta, = [c for c in compact if c['code']==name]
            need(len(group)==meta['trip']//2+1, 'plotted step count')
            cmd = []
            for j,row in enumerate(group):
                # Map the displayed 12-place lower endpoint without float.
                v = int(row['lower'].replace('.',''))
                px = scaled(x*width+row['steps']*axis,width)
                py = scaled((y+14*8)*T-8*v,T)
                if j == 0:
                    cmd.append(f'M{px} {py}')
                else:
                    cmd.append(f'H{px} V{py}')
            stroke = colors[z]
            dash = ('','10 4','2 3')[z]
            style = f' stroke-dasharray="{dash}"' if dash else ''
            lines.append(f'<path fill="none" stroke-width="2.8" stroke="{stroke}"{style} d="{" ".join(cmd)} H{x+axis}"/>')
            lines.append(f'<circle cx="{px}" cy="{py}" r="4" fill="{stroke}"/>')
            b = x-4+z*162
            lines.append(f'<path d="M{b} 487 h36" stroke="{stroke}" stroke-width="3"{style}/>')
            word(b+44,492,f'{n[0]} × {n[1]}',15,stroke,weight=600)
            vals = [meta['beat_static'],meta['above_95_percent'],meta['within_margin']]
            for u,v in enumerate(vals):
                word(b+75,563+32*u,v,17,ink,'middle',600)

    for j,caption in enumerate(('First gain','Above 95%','Near best')):
        y = 563+32*j
        for x in [30,608]:
            word(x,y,caption,12,quiet)
    rule(32,515,1148,515)
    word(32,538,'Earliest sufficient budget in steps',14,quiet,weight=600)
    rule(32,650,1148,650)
    word(32,678,'First gain and near best use a 0.000001 SNR margin. Above 95% uses the unrestricted optimum as the denominator.',15,quiet)
    word(32,706,'Dots mark one full trip. Beyond it, no higher level is possible. Displayed lower endpoints lie within two trillionths of the optimum.',15,quiet)
    word(32,734,'For two users on the line, the stationary choice alone attains 40.96. That case needs no motion.',15,quiet)
    lines.append('</g></svg>')
    return '\n'.join(lines)+'\n'


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument('--write',type=Path)
    args = cmd.parse_args()
    from prove import text
    compact,rows = comparison()
    outputs = {'two-directions.csv':text(compact),'two-travel.csv':text(rows),
               'two-travel.svg':plot(compact,rows)}
    if args.write:
        args.write.mkdir(parents=True)
    for f,s in outputs.items():
        if args.write:
            (args.write/f).write_bytes(s.encode('utf8'))
        else:
            need((HERE/f).read_bytes()==s.encode('utf8'),'changed envelope '+f)
    print(outputs['two-directions.csv'],end='')


if __name__=='__main__':
    main()
