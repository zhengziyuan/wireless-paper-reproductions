"""Draw v1 readings and model bounds without including source artwork."""
from panels import HERE,read
from charts import Chart,INK,GRAY,ORANGE,TEAL,BLUE


def limits(data):
    c=Chart('Worst-user SNR across the coverage area',
       'First preprint, Fig. 10   /   Linear SNR   /   The two-user bound is attainable. For larger groups it is an upper bound.',772)
    c.legend(54,108,INK,'v1 reading')
    c.legend(263,108,TEAL,'Upper bound')
    c.legend(491,108,BLUE,'Swapped axes','6 4')
    c.dot(746,108,ORANGE,5)
    c.label(760,113,'Above model bound',15)
    for row in range(2):
        a=([1,64],[8,8])[row]
        for col,m in enumerate([6,4,2]):
            b=[1,m*m] if not row else [m,m]
            left=60+col*349
            top=168+row*274
            points=[q for q in data['rows'] if q['v1']==10 and q['first']==a and q['second']==b]
            tag=f'{a[0]} × {a[1]}   with   {b[0]} × {b[1]}'
            x,y=c.axes(left,top,284,198,list(range(2,17,2)),list(range(0,46,9)),tag)
            for key,color,dash in [('model',TEAL,''),('transposed',BLUE,'6 4')]:
                if key not in points[0]:continue
                c.line([(x(t['K']),y(t[key]['upper']))for t in points],color,2.6,dash)
            pts=[(x(t['K']),y(t['value']))for t in points]
            c.line(pts,INK,1.9)
            for h,q in zip(pts,points):
                c.dot(*h,'white',5)
                c.dot(*h,ORANGE if q['model']['excluded']else INK,3.9)
    c.label(540,694,'Number of users, K',16,INK,'middle',600)
    c.line([(42,714),(1038,714)],'#CBD8DE',1)
    c.label(43,744,'All apertures use half-wavelength spacing. Swapping the row and column coordinates changes the physical directions.',15,GRAY)
    return c.finish()


if __name__=='__main__':
    print(limits(read(HERE/'assessment.json')),end='')
