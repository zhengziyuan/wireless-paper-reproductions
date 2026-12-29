"""SVG comparison of the Figure 10 readings and independently selected designs."""
import argparse
from pathlib import Path
from comparison import verify,SCHEMES

INK='#182E40'
GRAY='#526879'
LINE='#D8E3E8'
PY='#006A73'
ML='#BE5224'
THEORY='#645095'


def label(x,y,s,size=14,c=GRAY,weight=400,anchor='start'):
    return f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{c}" font-weight="{weight}" text-anchor="{anchor}">{s}</text>'


def path(pts,color=LINE,width=1,dash=False):
    d=' '.join(f'{x:.2f},{y:.2f}' for x,y in pts)
    extra=' stroke-dasharray="6 5"' if dash else ''
    return f'<polyline points="{d}" stroke="{color}" stroke-width="{width}" fill="none"{extra}/>'


def point(x,y,style):
    if style in ('reading','matlab_sample_mean'):
        c=INK if style=='reading' else ML
        return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.6" fill="white" stroke="{c}" stroke-width="2.1"/>'
    return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="2.4" fill="{PY}"/>'


def draw(db,rows):
    title=f'Hotspot sum rate at {db} dB'
    g=['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="805" viewBox="0 0 1200 805" role="img">',
       f'<title>{title}</title><desc>Comparison for six user counts and three schemes. Lower plots show signed differences from the journal figure.</desc>',
       '<rect width="100%" height="100%" fill="#fff"/>',
       '<g font-family="Arial, Helvetica, sans-serif" stroke-linejoin="round">',
       label(46,39,'FIGURE 10     /     JOURNAL SETTINGS',14,PY,700),label(46,84,title,32,INK,700),
       label(46,116,'Satellite Rician factor   ·   ground 0 dB   ·   non-hotspot SINR ≥ 3 dB   ·   1,000 paired draws per design',17)]
    for x,c,key,txt in [(48,INK,'reading','Journal reading'),(289,PY,'python_sample_mean','Python mean'),
                      (520,ML,'matlab_sample_mean','MATLAB mean'),(758,THEORY,'python_rate','Statistical objective (Python)')]:
        g.append(path([(x,155),(x+34,155)],c,2.4,key=='python_rate'))
        if key!='python_rate':
            g.append(point(x+17,155,key))
        g.append(label(x+47,160,txt,16,INK,600))
    g.extend([path([(46,184),(1154,184)]), label(46,213,'SUM RATE  ·  bit/s/Hz',13,GRAY,700),
              label(46,539,'MEAN MINUS JOURNAL READING  ·  bit/s/Hz',13,GRAY,700)])
    M=max(abs(r[l+'_sample_mean_minus_reading']) for r in rows for l in ('python','matlab'))
    bound=next(k for k in [1,2,3,4,5,6,8,10,12,14] if k>=M+0.05)
    for j,sch in enumerate(('AO','TwoStage','NoRIS')):
        x0=86+380*j;w=288
        X=lambda u:x0+(u-1)*w/5
        g.append(label(X(3.5),241,{'AO':'Alternating optimization','TwoStage':'Two-stage design','NoRIS':'No RIS'}[sch],
                       18,INK,700,'middle'))
        chunk=sorted((r for r in rows if r['scheme']==sch),key=lambda r:r['U'])
        assert [r['U'] for r in chunk]==[1,2,3,4,5,6]
        for plot in ('main','delta'):
            if plot=='main':
                lo,hi=0,14
                y0,H=261,212
                ticks=range(0,15,2)
            else:
                lo,hi=-bound,bound
                y0,H=565,98
                ticks=[lo,0,hi]
            Y=lambda a:y0+H*(hi-a)/(hi-lo)
            for tick in ticks:
                g.append(path([(x0,Y(tick)),(x0+w,Y(tick))],GRAY if plot=='delta' and tick==0 else LINE))
                g.append(label(x0-15,Y(tick)+4,tick,13,GRAY,400,'end'))
            for i in range(1,7):
                g.append(label(X(i),y0+H+21,i,14,GRAY,400,'middle'))
            for key,c in [('reading',INK),('python_rate',THEORY),('matlab_sample_mean',ML),('python_sample_mean',PY)]:
                if plot=='delta' and key in ['reading','python_rate']:
                    continue
                values=[r[key] if plot=='main' else r[key+'_minus_reading'] for r in chunk]
                assert min(values)>=lo and max(values)<=hi
                pts=[(X(i+1),Y(v)) for i,v in enumerate(values)]
                g.append(path(pts,c,2.0,key=='python_rate'))
                if key!='python_rate':
                    for xy in pts:
                        g.append(point(*xy,key))
        g.append(label(X(3.5),713,'Hotspot users',15,INK,500,'middle'))
    g.extend([path([(46,731),(1154,731)]),
              label(46,759,'The statistical objective uses mean signal and interference powers. The sample mean averages instantaneous sum rates.',15),
              label(46,784,'Overlapping points retain both results. Graphic reading allowances, standard errors and all signed differences are in the CSV.',15),
              '</g></svg>'])
    return '\n'.join(g)+'\n'


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('db',type=int,choices=(0,10,20))
    ap.add_argument('output',type=Path,help='new .svg file')
    args=ap.parse_args()
    _,rows=verify(args.db)
    with args.output.open('xb') as f:
        f.write(draw(args.db,rows).encode('utf8'))
