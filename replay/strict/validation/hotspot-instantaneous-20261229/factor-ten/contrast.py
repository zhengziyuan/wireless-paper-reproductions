"""Plot cumulative rates without assuming which panel caption is correct."""
from html import escape
from pathlib import Path
import sys
import math

HERE=Path(__file__).resolve().parent
if __name__=='__main__':
    parent=HERE.parent
    h9=parent.parent/'hotspot-fig9-20261229'
    sys.path[:0]=list(map(str,(parent,h9/'aperture',h9)))
from effect import PER_HU,SCHEMES,expand,hu,pages,read,need


def data(bank,chapter):
    values={}
    for lang,p in (('py','observed'),('mt','native')):
        t=[expand(r,lang,reused_direct=False)for r in bank[lang]]
        u=[r for j in range(0,1000,40)for r in read(chapter/f'{p}-{j:04d}.json')]
        for key in PER_HU:
            j=SCHEMES.index(key)
            for db,source in ((10,t),(20,u)):
                a=sorted(z for r in source for z in hu(r['observations'][j]))
                need(len(a)==6000 and a[0]>=0 and math.isfinite(a[-1]),'rate distribution')
                values[key,db,lang]=a
    return values


def chart(values,reference):
    ink='#163148'
    muted='#415E73'
    aqua='#007867'
    rust='#B44725'
    grid='#DCE5EB'
    s=['<svg xmlns="http' '://www.w3.org/2000/svg" width="1136" height="824" viewBox="0 0 1136 824">',
       '<title>Six users at 10 and 20 dB, with both sets of Figure 7 readings</title>',
       '<rect width="1136" height="824" fill="#fff"/>',
       '<g font-family="Segoe UI,Arial,sans-serif">']
    def label(x,y,v,size=14,c=muted,anchor='start',w=400):
        s.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{c}" font-weight="{w}">{escape(str(v))}</text>')
    def line(x0,y0,x1,y1,c=grid,w=1,extra=''):
        s.append(f'<path d="M{x0} {y0} L{x1} {y1}" stroke="{c}" stroke-width="{w}" {extra}/>')
    def marker(x,y,panel):
        line=(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.6" stroke="{ink}" fill="white" stroke-width="2"/>'
             if panel=='7a'else f'<path d="M{x-5:.1f} {y-5:.1f} l10 10 m0 -10 l-10 10" stroke="{ink}" stroke-width="2"/>')
        s.append(line)
    label(42,41,'Hotspot satellite / Per-user rate distributions',26,ink,w=700)
    label(42,70,'6 users × 1,000 realizations for each satellite Rician factor. Rates use bit/s/Hz.',16)
    steps='stroke-dasharray="7 4"'
    for j,(key,c,dash)in enumerate([('Python 10 dB',aqua,''),('MATLAB 10 dB',aqua,steps),
                                   ('Python 20 dB',rust,''),('MATLAB 20 dB',rust,steps)]):
        x=42+j*188
        line(x,105,x+31,105,c,3,dash)
        label(x+41,110,key)
    for j,k in enumerate(('7a','7b')):
        marker(804+j*131,105,k)
        label(819+j*131,110,'Figure '+k)

    bound=4*math.ceil(max([v[-1]for v in values.values()]+[max(r)for q in reference.values()for r in q['quantiles']])/4.)
    for j,key in enumerate(PER_HU):
        X=90+534*(j%2);Y=172+305*(j//2)
        width=436;height=211
        def px(t):return X+width*t/bound
        def py(t):return Y+(1-t)*height
        label(X,Y-19,('No RIS','Random RIS','Alternating optimization','Two-stage')[j],19,ink,w=700)
        for k in range(5):
            x=px(k*bound/4)
            line(x,Y,x,Y+height)
            label(x,Y+height+23,k*bound//4,14,muted,'middle')
        for k in (0,.1,.5,.9,1):
            y=py(k)
            line(X,y,X+width,y)
            label(X-14,y+5,str(round(k*100))+'%',14,muted,'end')
        for db,c in [(10,aqua),(20,rust)]:
            for l,dash in [('py',''),('mt',steps)]:
                r=values[key,db,l]
                pts=[(r[0],0.),(r[0],1/6000.)]+[(r[k-1],k/6000.) for k in range(20,6001,20)]
                xy=' '.join(f'{px(x):.2f},{py(y):.2f}' for x,y in pts)
                s.append(f'<polyline points="{xy}" fill="none" stroke="{c}" stroke-width="2.3" {dash}/>')
        for panel,q in reference.items():
            for x,y in zip(q['quantiles'][j],q['probabilities'],strict=True):
                marker(px(x),py(y),panel)

    label(42,753,'The file names assign 20 dB to 7a and 10 dB to 7b. The subcaptions reverse them.',16,ink,w=600)
    label(42,783,'Markers show the paper readings at 10%, 50% and 90%. Lines join every 20th sorted rate and include the minimum.',15)
    return '\n'.join(s+['</g></svg>',''])


if __name__=='__main__':
    observed=chart(data(pages(),HERE.parent),read(HERE.parent/'user-readings.json'))
    need(observed==(HERE/'comparison.svg').read_text('utf8'),'stored chart')
    print('Four per-user distributions at two satellite factors in two languages.')

