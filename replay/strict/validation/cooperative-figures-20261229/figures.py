"""Standalone SVGs. These plot the new numeric comparison, not the paper artwork."""
import argparse
import math
from html import escape
from pathlib import Path
from compare import HERE, SCHEMES, LABELS_11, LABELS_12, load, paired

INK='#122a40'
SUB='#465e72'
PAPER='#233547'
PY='#007773'
MAT='#c15314'
RULE='#d2dce5'
LIGHT='#f1f5f7'
FACTORS={2:20,3:0,4:20,5:0,6:20,7:0,8:0,9:10,10:20}


class Surface:
    def __init__(self,width,height,title,desc):
        self.parts=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}">',
                    f'<title>{escape(title)}</title><desc>{escape(desc)}</desc>',
                    f'<rect width="{width}" height="{height}" fill="white"/>',
                    '<g font-family="Arial, Helvetica, sans-serif">']

    def text(self,x,y,txt,size=15,fg=INK,w=400,anchor='start'):
        self.parts.append(f'<text x="{x:g}" y="{y:g}" font-size="{size}" font-weight="{w}" fill="{fg}" text-anchor="{anchor}">{escape(str(txt))}</text>')

    def path(self,values,fg,weight=1,dash=''):
        pts=' '.join(f'{x:.2f},{y:.2f}' for x,y in values)
        style=f' stroke-dasharray="{dash}"' if dash else ''
        self.parts.append(f'<polyline points="{pts}" fill="none" stroke="{fg}" stroke-width="{weight}" stroke-linejoin="round"{style}/>')

    def finish(self):
        return '\n'.join(self.parts+['</g></svg>\n'])


def top(values):
    n=max(values)
    unit=10**math.floor(math.log10(n))
    return math.ceil(n/unit*2)/2*unit


def chart(k,rows):
    lines=[z for z in rows if z['figure']==k]
    labels=SCHEMES if k<11 else LABELS_11 if k==11 else LABELS_12
    nrows=len(labels)//4
    s=Surface(1252,235*nrows+218,'Cooperative satellite comparison, Fig. '+str(k),
              'Individual scales, vertical axis starts at zero. The recorded IEEE values and the two numerical series are shown separately.')
    metric='Sum rate  (bit/s/Hz)' if k==12 else 'Minimum SINR  (linear)'
    axis=('Per-LEO transmit power (W)' if k in (2,3) else
          'RIS subsurfaces' if k in (6,7) else
          'Ground Rician factor (dB)' if k in (8,9,10) else
          'Interference threshold   /   W in print, normalized INR in model')
    count=lines[0]['users']
    subtitle=f'U = {count}    /    '+(f'LEO Rician factor = {FACTORS[k]} dB    /    ' if k<11 else '')+axis
    s.text(32,33,f'COOPERATIVE SATELLITES     /     FIG. {k:02d}     /     {len(lines)} POINTS PER IMPLEMENTATION',14,PY,700)
    s.text(32,75,metric,34,INK,700)
    s.text(32,106,subtitle,17,SUB)
    for x,col,name,dash in [(650,PAPER,'Journal',''),(824,PY,'Python',''),(985,MAT,'MATLAB','7 4')]:
        s.path([(x,66),(x+35,66)],col,3,dash)
        s.text(x+45,72,name,17,col,700)
    for idx,m in enumerate(labels):
        group=[r for r in lines if r['method']==m]
        x=67+304*(idx%4)
        y=166+235*(idx//4)
        w,h=244,134
        low,high=group[0]['x'],group[-1]['x']
        val=top(d[f] for d in group for f in ('python','matlab','reading'))
        name=m.replace('_kL',', ').replace('_offset',' dB, ').replace('_','-')
        if k==11:
            name=name+'°' if 'offset' in m else name+' dB'
        s.text(x,y-21,name,16,INK,700)
        for j in range(3):
            yy=y+h*j/2
            s.path([(x,yy),(x+w,yy)],RULE,1.2)
            s.text(x-9,yy+5,f'{val*(1-j/2):g}',14,SUB,400,'end')
        for i in (0,len(group)//2,len(group)-1):
            at=group[i]['x']
            if i and i!=len(group)-1 and (at-low)/(high-low)<.23:
                continue
            s.text(x+(at-low)*w/(high-low),y+h+20,f'{at:g}',14,SUB,400,'middle')
        for f,col,width,dash in [('python',PY,3.6,''),('matlab',MAT,2.2,'6 5'),('reading',PAPER,1.8,'')]:
            pts=[(x+w*(r['x']-low)/(high-low),y+h*(1-r[f]/val)) for r in group]
            s.path(pts,col,width,dash)
            if f=='reading':
                for (px,py),r in zip(pts,group):
                    if r['read_as']=='vertex':
                        s.parts.append(f'<circle cx="{px:.2f}" cy="{py:.2f}" r="2.25" fill="{PAPER}"/>')
        gap=max(abs(r[f]-r['reading']) for r in group for f in ('python','matlab'))
        s.text(x,y+h+43,f'Largest gap    {gap:.4g}',14,SUB)
    end=nrows*235
    s.path([(32,end+149),(1220,end+149)],RULE)
    s.text(32,end+177,'Vertical axes start at zero and vary by panel. Dots identify measured vertices. The other journal values use line segments.',16,SUB)
    s.text(32,end+202,'Largest gap is the maximum absolute difference from the journal over both languages. No parameter was fitted to the curves.',16,SUB)
    return s.finish()


def all_charts():
    rows=paired(load('per-user.json'),load('journal.json'))
    return {f'figure-{k:02d}.svg':chart(k,rows) for k in range(2,13)}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('directory',type=Path)
    dest=ap.parse_args().directory
    dest.mkdir(parents=True,exist_ok=False)
    for name,svg in all_charts().items():
        (dest/name).write_bytes(svg.encode('utf8'))
