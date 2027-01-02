"""Render the power brackets, interval thresholds and two missed interior dips."""
import csv
from math import sqrt
from pathlib import Path
from xml.sax.saxutils import escape

NAVY='#132f43'
TEAL='#067464'
BLUE='#205f8e'
GREY='#496271'
ORANGE='#ad4219'
RULE='#d5e0e2'
HERE=Path(__file__).resolve().parent


def render(data):
    out=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1440 960" width="1440" height="960" font-family="Arial, Liberation Sans, sans-serif" role="img" aria-labelledby="head detail" stroke-linecap="round">',
         '<title id="head">One downlink command for a range of possible feed spacings</title>',
         '<desc id="detail">Guaranteed sufficient power and necessary power brackets for the 15 protected users. Two additional tests check beams optimized for the interval endpoints at 100 watts.</desc>',
         '<rect width="1440" height="960" x="0" y="0" fill="#ffffff"/>']
    def txt(x,y,s,size=18,color=NAVY,anchor='start',bold=False,css='note'):
        weight='bold' if bold else 'normal'
        out.append(f'<text class="{css}" x="{x:.5f}" y="{y:.5f}" text-anchor="{anchor}" fill="{color}" font-size="{size}" font-weight="{weight}">{escape(str(s))}</text>')
    def line(x1,y1,x2,y2,color=RULE,w=1,css='rule',dash=False):
        tail=' stroke-dasharray="7 6"' if dash else ''
        out.append(f'<line class="{css}" x1="{x1:.5f}" x2="{x2:.5f}" y1="{y1:.5f}" y2="{y2:.5f}" stroke-width="{w}" stroke="{color}"{tail}/>')
    def point(x,y,color,css,r=5):
        out.append(f'<circle class="{css}" cx="{x:.5f}" cy="{y:.5f}" r="{r}" fill="{color}" stroke="#ffffff" stroke-width="1.3"/>')
    txt(65,47,'HOTSPOT   /   FIGURE 10    •    CASE 13 GEOMETRY STUDY',16,TEAL,bold=True)
    txt(65,94,'How much spacing uncertainty can one downlink tolerate?',37,bold=True)
    txt(65,132,'Serve all 15 protected users at +3 dB. Fix the beams and power fractions before the actual spacing is known. Hotspot transmission is off.',19,GREY)
    line(65,154,1375,154)
    for j,c in enumerate((500,950)):
        left=120+684*j
        edge=left+548
        mid=left+274
        col=(TEAL,BLUE)[j]
        ticks=([0,4,8,12,16],[0,10,20,30,40,45])[j]
        cap=ticks[-1]
        x=lambda u:left+548*u/cap
        y=lambda w:514-1.96*w
        out.append(f'<g id="s{c}">')
        txt(left-46,196,f'{c} mm nominal pitch',24,col,bold=True)
        txt(left,228,'Total transmit power (W)',16,GREY)
        pts=[q for q in data['curve'] if int(q['centre_mm'])==c]
        witness,=[q for q in data['thresholds'] if int(q['centre_mm'])==c]
        bound=float(witness['admitted_mm'])
        for power in range(0,141,20):
            line(left,y(power),edge,y(power),ORANGE if power==100 else RULE,
                 2 if power==100 else 1,'target' if power==100 else 'grid',power==100)
            txt(left-13,y(power)+5,power,16,ORANGE if power==100 else GREY,'end',css='yt')
        txt(left+10,y(100)-10,'100 W budget',16,ORANGE)
        line(left,y(0),edge,y(0),GREY,1.2)
        for rate in ticks:
            line(x(rate),514,x(rate),519,GREY)
            txt(x(rate),542,rate,16,GREY,'middle',css='xt')
        txt(mid,574,'Uncertainty half-width (mm)',18,GREY,'middle')
        line(x(bound),y(100),x(bound),514,ORANGE,1.5,'radius',True)
        coords=[]
        for pt in pts:
            u=float(pt['radius_mm'])
            a,b=[float(pt[k])for k in ['watts_low','watts_high']]
            if not (0<a<=b<=140 and 0<=u<=cap):
                raise ValueError('plot bounds')
            coords.append((x(u),y(b),y(a)))
        for a,b in zip(coords,coords[1:]):
            line(*a[:2],*b[:2],col,2.2,'join')
        for X,Y,Z in coords:
            line(X,Y,X,Z,col,3,'bracket')
            point(X,Y,col,'achieved')
        point(x(bound),y(100),ORANGE,'transition',5.2)
        txt(mid,616,f'100 W limit near ±{bound:.3f} mm',21,col,'middle',True)
        out.append('</g>')
    txt(720,654,'Each marker gives a sufficient power. The matching lower bounds coincide at this scale. Lines guide the eye.',17,GREY,'middle')
    line(65,678,1375,678)
    txt(65,716,'What a check at only two spacings can miss',24,bold=True)
    txt(65,748,'A separate design targets the minimum SINR at the two extremes. Use the same 100 W commands inside each interval.',18,GREY)
    out.append('<g id="edge">')
    x=lambda t:410+340*t
    goal=10.**.3
    line(x(goal),790,x(goal),888,ORANGE,2,'target',True)
    txt(x(goal)+8,784,'+3 dB',16,ORANGE)
    for j,z in enumerate(data['ends']):
        c,r=int(z['centre_mm']),int(z['radius_mm'])
        yy=813+j*62
        lo,hi=float(z['full_sample']),float(z['edge_snr'])
        txt(67,yy+6,f'{c} ± {r} mm',19,bold=True)
        txt(388,yy+6,f'{lo:.4f}',18,ORANGE,'end',True)
        line(x(0),yy,x(2.4),yy,RULE,7)
        line(x(lo),yy,x(hi),yy,'#74929b',4,'link')
        point(x(lo),yy,ORANGE,'inside',7)
        point(x(hi),yy,TEAL,'endpoints',7)
        txt(1260,yy+6,f'{hi:.4f}',18,TEAL,bold=True)
    for v in (0,.5,1.,1.5,2.,2.4):
        txt(x(v),909,f'{v:g}',15,GREY,'middle',css='xt')
    txt(388,937,'Interior witness',16,ORANGE,'end',True)
    txt(812,937,'Weakest-user SINR (linear)',17,GREY,'middle')
    txt(1366,937,'Weaker endpoint',16,TEAL,'end',True)
    out.extend(['</g>','</svg>',''])
    return '\n'.join(out)


def read(folder=HERE):
    def load(key):
        with (folder/(key+'.csv')).open(encoding='utf8',newline='') as f:
            return list(csv.DictReader(f))
    return {k:load(k)for k in ('curve','thresholds','ends')}


if __name__=='__main__':
    if (HERE/'fixed.svg').read_bytes()!=render(read()).encode('utf8'):
        raise ValueError('chart differs')
    print('All displayed spacings and endpoints agree with the saved chart.')
