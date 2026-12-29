"""Rebuild full 1-degree maps from the two different sensing beam designs."""
from pathlib import Path
import sys
from html import escape
import numpy as np
from analytic import hemisphere, grid, read, HERE, need

NEAR=HERE.parent/'mis-sensing-fig3-20261229'
sys.path.insert(0,str(NEAR))
from measure import patterns, evaluate

COLORS=['#111C38','#1B2E54','#204768','#205F77','#177B84','#30988A','#61B98B',
        '#9ACF87','#CCE088','#F3E68B','#FFC66B','#FF9955','#F26040','#D62C45']
INK='#162E43'
GRAY='#466075'
LABELS={'closed':'Closed form', '851':'Python selection    /    Start 851', '3072':'MATLAB selection    /    Start 3072'}


def sample(kind):
    if kind=='closed':
        chosen=read(HERE/'verification.json')['jobs'][0]['units'][0]['choices']
        return hemisphere(read(HERE/'settings.json')['points'][0],chosen)[1]
    z=read(NEAR/'selections.json')['states'][kind]
    return patterns(z,evaluate(z))[1]


def runs(values):
    """Encode adjacent equal color steps by horizontal paths at cell centers."""
    level=np.clip(np.floor((values+40)/5),0,len(COLORS)-1).astype(int)
    lines=[[] for v in COLORS]
    for j,v in enumerate(level[::-1]):
        bounds=np.r_[0,np.flatnonzero(np.diff(v))+1,len(v)]
        for a,b in zip(bounds,bounds[1:]):
            lines[v[a]].append(f'M{a} {j}h{b-a}')
    return ''.join(f'<path d="{"".join(line)}" stroke="{color}" stroke-width="1.04" fill="none"/>'
                   for color,line in zip(COLORS,lines,strict=True) if line)


def render(kind):
    planes=sample(kind)
    need(planes.shape==(9,91,361) and np.isfinite(planes).all(),'angular grid')
    scale=10*np.log10(np.maximum(planes,1.e-30))
    targets=grid(read(HERE/'settings.json')['points'][0])
    title=('Figure 2' if kind=='closed' else 'Figure 3')+'    /    '+LABELS[kind]
    note={'closed':'Shared coordinate origin, positive displacement and one raw pulse interval.',
          '851':'Selected by the recorded relaxed objective. All 30 inner stopping tests pass.',
          '3072':'Selected by the recorded relaxed objective. The first inner solve hit the cap. Its failure is retained.'}[kind]
    width,height=1218,786
    out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
           f'<title>{escape(title)}</title><desc>Full angular SINR grids under the inverse-watt convention. {note}</desc>',
           '<rect width="1218" height="786" fill="white"/><g font-family="Segoe UI,Arial,sans-serif">']
    def label(x,y,val,size=13,color=INK,align='start',weight=400):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{size}" fill="{color}" font-weight="{weight}">{escape(str(val))}</text>')
    label(40,41,title,28,weight=700)
    label(41,71,note,16,GRAY)
    label(41,108,'SINR in dB',15,weight=650)
    for j,color in enumerate(COLORS):
        x=225+j*45
        out.append(f'<rect x="{x}" y="91" width="45" height="19" fill="{color}"/>')
        if j>0:
            label(x,126,str(-40+j*5),11,GRAY,'middle')
    label(215,106,'low',13,GRAY,'end');label(864,106,'high',13,GRAY)
    label(1175,109,'○  Target location',15,INK,'end',600)
    for i,(az,el) in enumerate(targets):
        x=45+(i%3)*396
        y=184+(i//3)*174
        xx=int(az)+180;yy=int(el)
        label(x,y-13,f'{i+1}   /   {int(az)}°, {int(el)}°',16,weight=650)
        label(x+360,y-13,f'{scale[i,yy,xx]:+.2f} dB',15,GRAY,'end',600)
        out.append(f'<g transform="translate({x} {y})" shape-rendering="crispEdges">'+runs(scale[i])+'</g>')
        for v in [0,45,90]:
            label(x-6,y+94-v,str(v),11,GRAY,'end')
        for v in [-180,-90,0,90,180]:
            label(x+180+v,y+108,str(v),11,GRAY,'middle')
        for color,r in [('#13213A',5),('#FFFFFF',4)]:
            out.append(f'<circle cx="{x+xx+.5}" cy="{y+90-yy}" r="{r}" fill="none" stroke="{color}" stroke-width="1.6"/>')
    label(43,714,'Azimuth −180° to 180°     /     Elevation 0° to 90°     /     Both axes sampled at 1°',16,weight=600)
    label(43,747,'Each panel uses the interference at its own target and chosen surface position. The circle and the number mark the target direction.',15,GRAY)
    return ''.join(out)+'</g></svg>'

def check():
    for key in LABELS:
        actual=render(key)
        need((HERE/f'panel-{key}.svg').read_text(encoding='utf8')==actual,'published hemisphere rendering '+key)


if __name__=='__main__':
    check()
    print('Verified the 27 angular maps')

