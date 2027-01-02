"""An offline paired-mean figure. Each point includes unaltered incumbents."""
from html import escape
import math
from xml.etree import ElementTree as ET


def svg(rows):
    table = {(r['id'],r['role']):r for r in rows}
    ids = sorted({r['id'] for r in rows})
    assert len(ids)==10 and len(table)==40
    end = max(t['delta_utility']+t['delta_utility_se'] for t in rows)
    scale = 10.**math.floor(math.log10(max(1.e-6,end/5)))
    step = next(v*scale for v in (1.,2.,2.5,5.,10.) if v*scale >= end/5)
    cap = 5*step
    left, right = 198, 650
    def X(z):
        return left + (right-left)*z/cap
    ink='#142e44'
    gray='#415d6d'
    faint='#dce7ec'
    palette = {'physical':'#075ca3','band':'#a74624',
               'neighbor':'#01765e','legacy':'#675299'}
    titles = dict(physical='Physical intervals', band='Unused ray at zero',
                  neighbor='Nearby control', legacy='Old mask at nearby control')
    output = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 1500" '
              'width="1100" height="1500" role="img" aria-labelledby="title desc">',
              '<title id="title">Second starts for a rotating base station without a RIS</title>',
              '<desc id="desc">Mean utility gain above the same accepted control, '
              'with paired standard errors across 100 channel draws. The last three '
              'methods use identical draw subsets. See comparison.csv for the numbers.</desc>',
              '<rect width="1100" height="1500" fill="white"/>',
              '<g font-family="Arial, Helvetica, sans-serif">']
    def text(x,y,s,size=16,color=ink,align='start',weight='400'):
        output.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" '
                      f'text-anchor="{align}" font-weight="{weight}">{escape(str(s))}</text>')
    def line(x,y,a,b,color=ink,width=1):
        output.append(f'<path d="M{x:.2f} {y:.2f}L{a:.2f} {b:.2f}" '
                      f'fill="none" stroke="{color}" stroke-width="{width}"/>')
    def glyph(key,x,y):
        color=palette[key]
        if key=='physical':
            body=f'<circle cx="{x:.2f}" cy="{y}" r="5.4" fill="{color}"/>'
        elif key=='band':
            body=f'<path d="M{x:.2f} {y-6}l6 6 -6 6 -6 -6Z" fill="{color}"/>'
        elif key=='neighbor':
            body=(f'<rect x="{x-4.5:.2f}" y="{y-4.5}" width="9" height="9" '
                  f'fill="white" stroke="{color}" stroke-width="2.5"/>')
        else:
            body=(f'<path d="M{x:.2f} {y-6}l6 11h-12Z" '
                  f'fill="white" stroke="{color}" stroke-width="2.2"/>')
        output.append(body)
    text(36,46,'One additional start for a rotating base station',31,ink,'start','700')
    text(36,78,'No RIS   /   Binary front mask   /   Utility = sum rate − 10 × NMSE',19)
    text(36,107,'Each point averages 100 paired channels. Horizontal bars show ±1 paired standard error.',17,gray)
    for x,key in zip((45,307,536,767), palette):
        glyph(key,x,144)
        text(x+15,150,titles[key],17,palette[key],'start','700')
    def header(top,title):
        output.append(f'<rect x="26" y="{top}" width="1048" height="47" rx="4" fill="#e7f0f4"/>')
        text(39,top+30,title,17,ink,'start','700')
        text(421,top+30,'Retained utility gain',17,ink,'middle','700')
        text(786,top+30,'Mean ± SE',16,ink,'middle','700')
        text(933,top+30,'Kept',16,ink,'middle','700')
        text(1018,top+30,'Pass / run',15,ink,'middle','700')
        for tick in range(6):
            v=step*tick
            x=X(v)
            text(round(x,2),top+70,f'{v:g}',15,gray,'middle')
            line(x,top+79,x,top+589,gray if not tick else faint,1.2)
    for group, title in enumerate(('Power sweep','Array sweep')):
        top=175+group*611
        header(top,title)
        for h,i in enumerate(ids[5*group:5*group+5]):
            y=top+78+102*h
            r=table[i,'physical']
            label=f"{r['dbm']} dBm" if group==0 else f"{r['m']} elements"
            text(39,y+41,label,19,ink,'start','700')
            text(39,y+67,f"Setting {i}",15,gray)
            for j,key in enumerate(palette):
                item=table[i,key]
                v,err=item['delta_utility'],item['delta_utility_se']
                assert v-err>=-1.e-12 and v+err<=cap+1.e-12
                row=y+16+23*j
                a,b=X(v-err),X(v+err)
                color=palette[key]
                output.append(f'<g id="setting-{i}-{key}"><title>{titles[key]}, setting {i}, '
                              f'mean {v:.8g} with SE {err:.8g}</title>')
                line(a,row,b,row,color,2.25)
                for pos in (a,b):
                    line(pos,row-4,pos,row+4,color,2)
                glyph(key,X(v),row)
                text(786,row+5,f'{v:.4f} ± {err:.4f}',15,color,'middle')
                text(933,row+5,item['promoted'],15,color,'middle','700')
                text(1018,row+5,f"{item['clear']} / {item['starts']}",15,color,'middle')
                output.append('</g>')
            line(36,y+101,1068,y+101,faint)
    text(36,1413,'Kept counts gains above 10⁻⁷ that also pass an independent projection and high-precision guard checks.',16,ink)
    text(36,1440,'Pass / run counts the side and probe passes among attempted starts. Unreplaced draws keep the original control.',16,gray)
    text(36,1467,'The interval search scores extra angles. Only the two nearby-control runs differ solely in their mask rule.',16,gray)
    output.append('</g></svg>')
    body='\n'.join(output)+'\n'
    assert len(ET.fromstring(body).findall('.//{*}g[@id]'))==40
    return body
