"""Render all 96 AP ratio ranges and their paired feasible values."""
import argparse
import csv
from pathlib import Path
from xml.sax.saxutils import escape

HERE=Path(__file__).resolve().parent
DARK='#142f40'
GREY='#455f6e'
TEAL='#007367'
BLUE='#1c5f90'
RUST='#ad481c'


def plot(csv_path):
    with csv_path.open(encoding='utf8',newline='') as f:
        data=list(csv.DictReader(f))
    return draw(data)


def draw(data):
    if len(data)!=96:
        raise ValueError('paired population')
    out=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1440 1000" width="1440" height="1000" role="img" aria-labelledby="head about" font-family="Arial, Liberation Sans, sans-serif" stroke-linecap="round">',
         '<title id="head">Figure 11 supplement. Bounds on optimal minimum SINR for three satellites divided by one</title>',
         '<desc id="about">For each interference limit the whisker covers the ratio of the two optima in the deterministic AP model. Each dot uses two feasible designs. At 1.25 degrees all intervals exceed one. At 2.5 degrees all fall below one.</desc>']
    def text(x,y,s,size=16,color=GREY,bold=False,anchor='start',extra=''):
        out.append(f'<text x="{x:.3f}" y="{y:.3f}" font-size="{size}" fill="{color}" text-anchor="{anchor}" font-weight="{700 if bold else 400}"{extra}>{escape(str(s))}</text>')
    def line(x,y,X,Y,col,sw=1,extra=''):
        out.append(f'<line x1="{x:.3f}" y1="{y:.3f}" x2="{X:.3f}" y2="{Y:.3f}" stroke="{col}" stroke-width="{sw}"{extra}/>')
    def mark(x,yA,yB,obs,color,rect):
        line(x,yA,x,yB,color,2.6,' class="range"')
        for y in (yA,yB):
            line(x-4,y,x+4,y,color,1.8,' class="cap"')
        if rect:
            out.append(f'<rect class="value" x="{x-3.75:.3f}" y="{obs-3.75:.3f}" width="7.5" height="7.5" fill="{color}" stroke="#ffffff" stroke-width=".85"/>')
        else:
            out.append(f'<circle class="value" cx="{x:.3f}" cy="{obs:.3f}" r="4.3" fill="{color}" stroke="#ffffff" stroke-width=".85"/>')
    out.extend(['<rect width="1440" height="1000" fill="#f3f7f8"/>',
                '<rect width="1440" height="7" fill="#007367"/>'])
    text(44,42,'FIGURE 11    /    OPTIMAL WORST-USER SINR',16,TEAL,True)
    text(1396,42,'AP JOINT DESIGN    /    96 PAIRS',16,GREY,True,'end')
    text(44,87,'Three satellites divided by one',36,DARK,True)
    text(44,122,'Each side has 48 transmit elements and 150 W in total. The six users have one reflecting surface each.',19)
    text(44,158,'Bars bound the ratio of optima. Symbols show the ratio of the two computed designs.',17,DARK)
    text(1003,158,'Single array',16,GREY,True)
    mark(1133,163,141,152,BLUE,False)
    text(1149,158,'4 × 12',17,BLUE,True)
    mark(1275,163,141,152,RUST,True)
    text(1291,158,'6 × 8',17,RUST,True)

    panels=[(1.25,0,20,5,10,6,1),(1.25,20,41,1,10,6,1),
            (2.5,0,50,5,100,7,2),(2.5,20,90,2,100,5,2)]
    for io,(lat,db,base,step,scale,n,dec) in enumerate(panels):
        start=36+696*(io%2)
        top=184+352*(io//2)
        v=[r for r in data if float(r['latitude'])==lat and int(r['leo_db'])==db]
        if len(v)!=24:
            raise ValueError('parameter group')
        out.append(f'<g id="p{io+1}">')
        out.append(f'<rect x="{start}" y="{top}" width="672" height="334" rx="12" fill="#ffffff"/>')
        text(start+22,top+34,f'Single at {lat}°   /   LEO factor {db} dB',21,DARK,True)
        label=f'All above {int(100*min(float(r["ratio_low"]) for r in v))/100:.2f}' if lat==1.25 else f'All below {int(100*max(float(r["ratio_high"]) for r in v)+1)/100:.2f}'
        text(start+650,top+34,label,17,TEAL,True,'end')
        left=start+78
        bottom=top+282
        span=211
        def xp(i):
            return left+18+50*(i-1)
        def yp(val):
            return bottom-span*(float(val)*scale-base)/(step*n)
        for k in range(n+1):
            q=(base+k*step)/scale
            y=yp(q)
            line(left,y,left+586,y,'#74949e' if k==0 or q==1 else '#d9e4e8',1.3)
            text(left-11,y+5,f'{q:.{dec}f}',15,GREY,False,'end',' class="yt"')
        for j in range(1,13):
            text(xp(j),bottom+28,f'{j/100:.2f}',15,GREY,False,'middle',' class="xt"')
            for rows,color,dx in ((4,BLUE,-6),(6,RUST,6)):
                r,=[z for z in v if int(z['rows'])==rows and float(z['limit'])==j/100]
                hi,lo,pt=[yp(r[name]) for name in ('ratio_high','ratio_low','observed')]
                if not (bottom-span <= hi <= pt <= lo <= bottom):
                    raise ValueError('range')
                out.append('<g><title>{} / {}   {:.4f} to {:.4f}, design {:.4f}</title>'.format(
                    escape(r['multi']),escape(r['single']),float(r['ratio_low']),float(r['ratio_high']),float(r['observed'])))
                mark(xp(j)+dx,lo,hi,pt,color,rows==6)
                out.append('</g>')
        out.append('</g>')

    text(720,916,'Protected-terminal interference limit',21,DARK,True,'middle')
    text(44,952,'Ratio above 1 favors three satellites. Ratio below 1 favors one satellite. Vertical scales differ across panels.',17,DARK)
    text(44,979,'The bounds cover arbitrary reflector phases and deterministic beams under the stated propagation model.',16,GREY)
    return '\n'.join(out+['</svg>',''])


def check():
    body=plot(HERE/'pairs.csv')
    if body!=(HERE/'price-ratio.svg').read_text('utf8'):
        raise ValueError('chart moved')
    print('Checked 96 vertical ranges and feasible design ratios.')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source',type=Path,default=HERE/'pairs.csv')
    cli.add_argument('--output',type=Path)
    args=cli.parse_args()
    if args.output:
        with args.output.open('xb') as f:
            f.write(plot(args.source).encode('utf8'))
    else:
        check()
