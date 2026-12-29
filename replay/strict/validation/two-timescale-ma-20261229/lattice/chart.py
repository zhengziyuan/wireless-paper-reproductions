"""Figure 19 comparisons with separate model selections and matched draws."""
import math
from pathlib import Path
import sys
if __name__=='__main__':
    sys.path[:0]=[str(Path(__file__).resolve().parent.parent),str(Path(__file__).resolve().parent.parent/'models')]
from charts import Chart,INK,GRAY,TEAL,ORANGE,BLUE
from panel import read, records, rates, BASE, MODES


def render(data, stats, vectors):
    ref=rates(vectors,19)
    c=Chart('Figure 19 / Which array wins?',
            'Four antennas and three users. Curves show bit/s/Hz after statistical selection. D is the grid size per axis.',855)
    c.legend(43,111,INK,'Published grid curve')
    c.legend(275,111,TEAL,'Python')
    c.legend(423,111,ORANGE,'MATLAB','5 4')
    c.legend(577,111,GRAY,'Published SCA','2 5')
    c.legend(785,111,BLUE,'Reconstructed SCA','8 5')
    for a,m in enumerate(MODES):
        left=70+515*a
        yvals=range(10,21,2) if m=='MRT' else range(16,26,2)
        X,Y=c.axes(left,173,438,210,[3,5,7,9,12,15,18],list(yvals),m+'  /  100 geometries at each D')
        ys=ref[m+'_enumeration']
        c.line([(X(d),Y(y)) for d,y in enumerate(ys,3)],INK,2)
        for d,y in enumerate(ys,3):
            c.dot(X(d),Y(y),INK,2.5)
        for l,col,dash in [('python',TEAL,''),('matlab',ORANGE,'5 4')]:
            points=[(u['D'],u['mean']) for u in stats[l]['grid'][m] if u['geometries']==100]
            c.line([(X(d),Y(y)) for d,y in points],col,2.5,dash)
            for d,y in points:
                c.dot(X(d),Y(y),col,4 if l=='python' else 2.6)
        for h,color,style in [(ref[m+'_SCA'][0],GRAY,'2 5'),(stats['python']['movement'][m]['mean'],BLUE,'8 5')]:
            c.line([(X(3),Y(h)),(X(18),Y(h))],color,2,style)
        values=[(i,r['python'][m]['mean']-r['matlab'][m]['mean']) for i,r in enumerate(data[:208])]
        peak=max(abs(v) for _,v in values)
        scale=max(.01,math.ceil(peak*100)/100)
        X,Y=c.axes(left,494,438,169,[0,50,100,150,207],[-scale,0,scale],m+'  /  Python minus MATLAB by paired geometry')
        c.line([(X(0),Y(0)),(X(207),Y(0))],GRAY,1.5)
        for i,v in values:
            same=data[i]['python'][m]['winner']==data[i]['matlab'][m]['winner']
            c.dot(X(i),Y(v),TEAL if same else ORANGE,1.6 if same else 3.)
        count=stats['paired'][m]['different_sets']
        c.label(left,719,f'{count} of 208 pairs select different sets',16,weight=650)
        c.label(left,743,f'Largest absolute difference of means   {peak:.6f} bit/s/Hz',14,GRAY)
    c.label(70,431,'Only complete settings are joined. The two reconstructed SCA means coincide at display precision.',15,GRAY)
    c.line([(38,776),(1040,776)],'#D6E0E6',1)
    c.dot(48,808,TEAL); c.label(60,813,'Same indices',15)
    c.dot(200,808,ORANGE); c.label(212,813,'Different indices',15)
    c.label(412,813,'The same 1,000 scattering draws are held in their original row order.',15,GRAY)
    return c.finish()


if __name__=='__main__':
    s=render(records(),read(BASE/'summary.json'),read(BASE.parent/'models/vectors.json'))
    if s!=(BASE/'comparison.svg').read_text('utf8'):
        raise ValueError('grid chart changed')
    print('Verified Figure 19 chart')
