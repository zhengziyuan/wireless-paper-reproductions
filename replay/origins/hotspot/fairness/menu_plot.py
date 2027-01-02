"""Draw a switching curve directly from certified time allocations."""
from pathlib import Path
import argparse,csv,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from plots import Canvas,INK,MUTED,GREEN,BLUE,ORANGE,GREY


def values(folder):
    with (folder/'configs.csv').open(encoding='utf8')as f:
        scores=[float(v['lower'])for v in csv.DictReader(f)]
    with (folder/'costs.csv').open(encoding='utf8')as f:
        check=list(csv.DictReader(f))
    assert len(scores)==9 and len(check)==101
    for i,b in enumerate(check):
        v,t=max((s*(1-i*(j if j>1 else 0)/1000.),j)for j,s in enumerate(scores,1))
        assert abs(v-float(b['lower']))<1.e-10
        assert int(b['configurations'])==min(t,6)
    return scores


def cuts(folder):
    # Require each affine piece to dominate every other one over its
    # entire interval. The strict version uses competitors' upper bounds.
    with (folder/'configs.csv').open(encoding='utf8')as f:rows=list(csv.DictReader(f))
    def count(j):return j if j>1 else 0
    def span(i,strict):
        a=float(rows[i-1]['lower'])
        l,h=0.,1./i if i>1 else 1.
        for j,v in enumerate(rows,1):
            if j==i:continue
            b=float(v['upper'if strict else 'lower'])
            slope=count(i)*a-count(j)*b
            if slope>0:h=min(h,(a-b)/slope)
            elif slope<0:l=max(l,(a-b)/slope)
            else:assert a>=b
        return l,h
    result=[]
    for i in range(1,10):
        l,h=span(i,False)
        if l<h:
            left,right=span(i,True)
            assert l-1.e-14<=left<right<=h+1.e-14
            result.append(dict(settings=i,left=l,right=h,verified_from=left,verified_to=right))
    result.sort(key=lambda r:r['left'])
    assert [x['settings'] for x in result]==[6,5,4,3,1]
    assert max(abs(a['right']-b['left'])for a,b in zip(result,result[1:]))<1.e-13
    return result


def table(folder):
    import io
    out=io.StringIO()
    r=cuts(folder)
    w=csv.DictWriter(out,fieldnames=list(r[0]),lineterminator='\n')
    w.writeheader();w.writerows(r)
    return out.getvalue()


def draw(folder=HERE/'switches'):
    v=values(folder)
    pieces=cuts(folder)
    colors={6:ORANGE,5:'#763d88',4:'#876408',3:GREEN,1:BLUE}
    c=Canvas(1180,690,'Six hotspot users / What if each change takes time?',
             'Common statistical rate per user in bit/s/Hz   ·   Nine phase settings   ·   63 groups   ·   511 possible menus')
    c.label(80,125,'A   Budget of distinct phase settings',18,bold=True)
    c.label(655,125,'B   Cost of each change in a repeating frame',18,bold=True)
    Y=lambda s:434-260*(s-.55)/.07
    X=lambda k:90+(k-1)*54
    Z=lambda t:660+11500*t
    for j in range(8):
        u=.55+.01*j
        for left,right in [(90,522),(660,1120)]:
            c.line(left,Y(u),right,Y(u),GREY)
            c.label(left-10,Y(u)+5,format(u,'.2f'),14,MUTED,'end')
    for i,u in enumerate(v,1):
        if i>1:c.line(X(i-1),Y(v[i-2]),X(i),Y(u),BLUE,3.2)
        c.label(X(i),459,i,14,MUTED,'middle')
        if i<=6:c.label(X(i)+27 if i==1 else X(i)-6 if i==2 else X(i),Y(u)-4 if i==1 else Y(u)-14,format(u,'.4f'),13.5,BLUE,'start' if i==1 else 'end' if i==2 else 'middle',True)
    for i,u in enumerate(v,1):c.dot(X(i),Y(u),BLUE,4,i>6)
    for i in range(9):
        c.label(Z(i*.005),459,format(i*.5,'g'),14,MUTED,'middle')
    for t in pieces:
        i=t['settings'];l=t['left'];h=min(t['right'],.04)
        y=lambda x:Y(v[i-1]*(1.-(i if i>1 else 0)*x))
        c.line(Z(l),y(l),Z(h),y(h),colors[i],4.5)
        if i in (6,3,1):
            c.label(Z((l+h)/2)-8 if i!=1 else 1115,y((l+h)/2)-20,str(i)+' settings'if i!=1 else '1 setting',
                    14.5,colors[i],'start'if i!=1 else 'end',True)
    b=pieces[-1]['left']
    c.line(Z(b),Y(v[0]),Z(b),434,MUTED,1.4,'4 4')
    c.label(Z(b)+13,Y(v[0])-15,format(100*b,'.3f')+'%',14,INK,bold=True)
    c.dot(Z(b),Y(v[0]),BLUE,4.2)
    for h in (.00490,.00590):
        c.line(Z(h),Y(.603),Z(h),434,MUTED,1.25,'4 4')
    c.label(Z(.0075),368,'See detail below',13.5,MUTED)
    c.label(306,488,'At most this many settings',15,INK,'middle',True)
    c.label(890,488,'Time per change / % of frame',15,INK,'middle',True)
    c.line(32,511,1148,511)
    c.label(32,540,'Detail   /   Preferred number of settings near 0.5% dead time per change',16,INK,bold=True)
    l,h=.00490,.00590
    scale=lambda d:80+(d-l)*1010000
    for t in pieces[:4]:
        j=t['settings']
        x,u=scale(max(l,t['left'])),scale(min(h,t['right']))
        c.line(x,572,u,572,colors[j],28)
        c.label((x+u)/2,578,j,16,'white','middle',True)
    for d,y in [(l,609),(pieces[0]['right'],609),(pieces[1]['right'],631),(pieces[2]['right'],609),(h,609)]:
        c.line(scale(d),587,scale(d),y-16,MUTED,1.)
        c.label(scale(d),y,format(100*d,'.5f')+'%',14,INK,'middle')
    c.label(32,666,'Each setting occupies one block. The last switch closes the cycle. One setting has no switching loss.',15,MUTED)
    return c.finish()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=HERE/'switches')
    p.add_argument('--output',type=Path)
    p.add_argument('--intervals',type=Path,help='write the breakpoints to a fresh CSV')
    opt=p.parse_args()
    svg=draw(opt.folder).encode()
    if opt.output:
        with opt.output.open('xb')as f:f.write(svg)
    else:assert (opt.folder/'cost.svg').read_bytes()==svg
    if opt.intervals:
        with opt.intervals.open('xb')as f:f.write(table(opt.folder).encode())
    elif not opt.output:
        assert (opt.folder/'intervals.csv').read_bytes()==table(opt.folder).encode()
    print(cuts(opt.folder))
