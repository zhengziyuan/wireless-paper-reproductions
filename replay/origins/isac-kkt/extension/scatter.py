"""A reproducible vector plot of the paired residuals (no drawing library)."""
from html import escape
from math import floor,ceil,log10
from pathlib import Path
import argparse,csv

COLORS = {'ordinary':'#126c9e','near':'#7753a8','floor':'#b55723'}
LABELS = {'ordinary':'Other smooth cases','near':'Small visibility margin','floor':'Near the overlap guard'}


def draw(rows):
    points = [(float(q['before_residual']),float(q['after_residual']),q['group'],
               q['id'],q['seed']) for q in rows]
    if not all(x>1.e-5 and y>=0. for x,y,g,i,s in points):
        raise ValueError('only originally unfinished smooth states')
    lo = min(-6,floor(log10(min([y for _,y,*_ in points if y>0]+[1.e-6]))))
    top = max(-3,ceil(log10(max(max(x,y) for x,y,*_ in points))))
    X = lambda v:83+549*(v+5)/(top+5)
    Y = lambda v:536-383*(v-lo)/(top-lo)
    dark='#142e44'
    muted='#425a69'
    a=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1110 665" width="1110" height="665" role="img" aria-labelledby="title desc">',
       '<title id="title">Local ISAC residuals before and after additional work</title>',
       '<desc id="desc">Each point uses one fixed geometry, weight and channel. The diagonal marks no change. Values at or below the horizontal threshold pass.</desc>',
       '<rect width="1110" height="665" fill="white"/>',
       '<g font-family="Arial,Helvetica,sans-serif">']
    def text(x,y,s,size=15,color=dark,weight=400,anchor='start'):
        a.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{escape(str(s))}</text>')
    def line(x,y,u,v,c='#dce5eb',w=1,more=''):
        a.append(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" stroke="{c}" stroke-width="{w}" {more}/>')
    def marker(x,y,g,title,size=4.):
        if g=='ordinary':
            shape=f'circle cx="0" cy="0" r="{size}"'
        elif g=='near':
            s=1.25*size
            shape=f'polygon points="0,-{s} {s},0 0,{s} -{s},0"'
        else:
            s=.9*size
            shape=f'rect x="{-s}" y="{-s}" width="{2*s}" height="{2*s}"'
        weight='1' if size>4 else '.66'
        a.append(f'<g transform="translate({x:.3f} {y:.3f})" fill="{COLORS[g]}" fill-opacity="{weight}">'
                 f'<title>{escape(title)}</title><{shape} stroke="white" stroke-width=".5"/></g>')
    n=len(points)
    passed=sum(int(q['passed']) for q in rows)
    text(42,48,'What changed after a missed local stop?',30,dark,700)
    text(43,81,f'{n} non-grazing channel / setting pairs before cross-setting selection. Extra search budget. Main figures unchanged.',17,muted)
    text(82,127,'Final maximum block residual',16,dark,600)
    text(689,127,'Passed the original test',16,dark,600)
    a.append(f'<rect x="83" y="{Y(-5):.2f}" width="549" height="{536-Y(-5):.2f}" fill="#edf8f3"/>')
    for v in range(lo,top+1):
        if (top-lo)>11 and (v-lo)%2 and v!=-5:
            continue
        line(83,Y(v),632,Y(v))
        text(74,Y(v)+4,'1' if v==0 else f'1e{v}',12,muted,400,'end')
    for v in range(-5,top+1):
        line(X(v),153,X(v),536)
        text(X(v),558,'1' if v==0 else f'1e{v}',13,muted,400,'middle')
    line(X(-5),Y(-5),X(top),Y(top),'#6d8191',1.7,'stroke-dasharray="6 5"')
    line(83,Y(-5),632,Y(-5),'#166e50',1.7)
    line(83,153,83,536,muted)
    line(83,536,632,536,muted)
    for x,y,g,i,s in sorted(points,key=lambda p:('floor','ordinary','near').index(p[2])):
        yp=log10(y) if y else lo
        marker(X(log10(x)),Y(yp),g,f'ID {i}, draw {s}, {x:.6g} to {y:.6g}')
    text(355,587,'Initial maximum block residual',16,dark,600,'middle')
    text(690,185,f'{passed} of {n}',38,'#166e50',700)
    text(691,212,'All three blocks at or below 1e-5',16,muted)
    for k,(g,c) in enumerate(COLORS.items()):
        subset = [q for q in rows if q['group']==g]
        y=259+47*k
        marker(699,y-5,g,LABELS[g],5.)
        text(715,y,LABELS[g],16)
        count=sum(int(q['passed']) for q in subset)
        text(1063,y,f'{count} / {len(subset)}',17,dark,600,'end')
        line(690,y+16,1063,y+16)
    text(690,410,'Other outcomes',16,dark,600)
    for j,(label,value) in enumerate((
        ('Utility gain above 1e-7',sum(float(q['utility_change'])>1.e-7 for q in rows)),
        ('Kept the original state',sum(int(q['kept']) for q in rows)),
        ('Still above tolerance',n-passed))):
        text(690,448+38*j,label,16,muted)
        text(1063,448+38*j,value,17,dark,600,'end')
    line(690,560,722,560,'#6d8191',1.7,'stroke-dasharray="6 5"')
    text(733,565,'No residual change',14,muted)
    line(690,588,722,588,'#166e50',1.7)
    text(733,593,'Pass at or below this level',14,muted)
    note = 'Both axes are logarithmic. Repeated channels may coincide. The overlap floor controls numerical conditioning only.'
    if any(y==0 for _,y,*_ in points):
        note = 'Log axes. Zeros shown on the lower axis. Repeated channels may coincide. The overlap floor controls numerical conditioning only.'
    text(43,638,note,14,muted)
    a.append('</g></svg>')
    return '\n'.join(a)+'\n'


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--csv',type=Path,default=Path(__file__).resolve().parent/'pairs.csv')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    with a.csv.open(encoding='utf8') as f:
        result=draw(list(csv.DictReader(f)))
    with a.out.open('xb') as f:
        f.write(result.encode())
