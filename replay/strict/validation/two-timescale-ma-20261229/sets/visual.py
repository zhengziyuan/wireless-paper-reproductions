"""Averages and selection agreement for every completed grid size."""
from grid_data import HERE,folder,MODES,LANES,rates,LAST,read,require
from charts import Chart,INK,ORANGE,TEAL,BLUE,GRAY
from math import ceil,floor


def draw(q,source):
    n=q['N']
    f=17+n//2
    axis=q['axes']
    ref=rates(source,f)
    c=Chart(f'Figure {f}    /    Statistical grid search, N = {n}, M = {n-1}',
          'Each plotted grid mean uses 100 geometries and 1,000 channel draws per design. Rates are in bit/s/Hz.',817)
    c.legend(38,108,INK,'Paper grid')
    c.legend(202,108,TEAL,'Python')
    c.legend(335,108,ORANGE,'MATLAB','5 3')
    c.legend(485,108,GRAY,'Paper SCA','2 3')
    c.legend(654,108,BLUE,'Continuous design, both languages','7 5')
    for j,mode in enumerate(MODES):
        left=70+518*j
        ctrl=q['continuous']['python'][mode]
        readings=ref[mode+'_enumeration']
        base=[ctrl['mean'],ctrl['reference']]
        series=[[r['mean']for r in q[k][mode]['points']]for k in LANES]
        numbers=[*readings,*base,*series[0],*series[1]]
        step=max(1,ceil((max(numbers)-min(numbers))/5))
        lo=floor(min(numbers)/step)*step
        hi=ceil(max(numbers)/step)*step
        xs=list(range(3,LAST[n]+1))
        X,Y=c.axes(left,183,431,224,xs,list(range(lo,hi+1,step)),mode+' mean after selection')
        for y,col,style in [(ctrl['reference'],GRAY,'2 3'),(ctrl['mean'],BLUE,'7 5')]:
            c.line([(X(xs[0]),Y(y)),(X(xs[-1]),Y(y))],col,2,style)
        for coords,values,col,style,width in [(xs,readings,INK,'',2),(axis,series[0],TEAL,'',4),(axis,series[1],ORANGE,'5 3',2)]:
            points=[(X(x),Y(y))for x,y in zip(coords,values,strict=True)]
            c.line(points,col,width,style)
            for x,y in points:c.dot(x,y,col,width+1.)
        c.label(left+216,456,'Points per axis',14,GRAY,'middle')
        pairs=q['comparison'][mode]
        c.label(left,510,'Identical selected sets out of 100',16,weight=630)
        for k,(x,count)in enumerate(zip(axis,pairs['matches'],strict=True)):
            a=X(x);h=1.1*count
            c.line([(a,662),(a,552)],'#E0E7EB',14)
            if count:c.line([(a,662),(a,662-h)],TEAL,14)
            c.label(a,654-h,count,12,INK,'middle',610)
            c.label(a,685,x,13,GRAY,'middle')
        c.label(left,722,'Peak draw gap',14,GRAY)
        c.label(left+126,722,f"Same set {pairs['max_aligned_gap']:.2e}     Any set {pairs['max_draw_gap']:.4f}",15,weight=580)
    c.line([(35,752),(1047,752)],'#DEE6EB',1)
    c.label(37,785,'The selection score uses statistical channel information. The curve evaluates the chosen array on fixed scattering draws.',15,GRAY)
    return c.finish()


if __name__=='__main__':
    for n in [4,6]:
        if (folder(n)/'summary.json').is_file():
            chart=draw(read(folder(n)/'summary.json'),read(HERE.parent/'models/vectors.json'))
            require(chart==(folder(n)/'comparison.svg').read_text('utf8'),'chart')
            print(n,'antennas, chart matches.')
