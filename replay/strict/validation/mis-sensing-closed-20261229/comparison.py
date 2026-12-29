"""Write out a readable list of all settings and the conditional physical bound."""
import csv
import io
import math
from analytic import HERE, read, need, against_readings, cap


def catalogue():
    s=read(HERE/'settings.json')
    r=read(HERE/'verification.json')
    out=io.StringIO()
    wr=csv.writer(out,lineterminator='\n')
    wr.writerow('figure point0 key0 ms1_side ms2_side az_count el_count power_dBm closed python_min_dB matlab_min_dB tied_targets'.split())
    for f,j,i in s['lookup']:
        p=s['points'][i]
        v=r['jobs'][i]
        fields=[f,j,i,p['ms1'][0],p['ms2'][0],p['Kphi'],p['Ktheta'],p['power_dbm']]
        if v['defined']:
            a,b=v['units']
            wr.writerow(fields+['defined',*(f"{10*math.log10(u['minimum']):.8f}" for u in [a,b]),len(a['ties'])])
        else:
            wr.writerow(fields+['singular','','',''])
    return out.getvalue()


def render():
    series=read(HERE/'figure15.json')['points']
    data=against_readings({'points':series})
    series.append(dict(label='Conditional bound',x=series[0]['x'],y=[cap(10,p) for p in series[0]['x']]))
    colors=['#A0393D','#4869AE','#137E82','#985228','#162E43']
    parts=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 965 541" width="965" height="541">',
      '<title>Figure 15   /   Physical bound under one raw PRI</title>',
      '<desc>All 24 graphical readings exceed the coherent ceiling for the given normalization.</desc>',
      '<rect width="965" height="541" fill="#ffffff"/><g font-family="Segoe UI,Arial,sans-serif">']
    def label(x,y,s,n=14,c='#162E43',a='start',w=400):
        parts.append(f'<text x="{x}" y="{y}" font-size="{n}" fill="{c}" text-anchor="{a}" font-weight="{w}">{s}</text>')
    def xx(p):
        return round(89+(p-15)*38,2)
    def yy(y):
        return round(412-(y+10)*7.6,2)
    label(38,42,'Figure 15   /   Coherent bound under the provisional noise model',24,w=650)
    label(39,73,'10 × 10 illuminated elements     /     −73.88 dB per watt     /     One raw PRI     /     No processing gain',16,'#486075')
    label(83,104,'Worst-target SINR  (dB)',15,w=600)
    for y in range(-10,31,5):
        label(68,yy(y)+5,str(y),13,a='end')
        parts.append(f'<path d="M82 {yy(y)}H666" stroke="#DAE3ED"/>')
    for x in series[0]['x']:
        label(xx(x),437,str(int(x)),13,a='middle')
    label(374,463,'Transmit power  (dBm)',15,a='middle',w=600)
    for i,(color,v) in enumerate(zip(colors,series,strict=True)):
        points=' '.join(f'{xx(p)},{yy(y)}' for p,y in zip(v['x'],v['y'],strict=True))
        attr=' stroke-dasharray="9 6"' if i==4 else ''
        parts.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="2.6"{attr}/>')
        for p,y in zip(v['x'],v['y'],strict=True):
            parts.append(f'<circle cx="{xx(p)}" cy="{yy(y)}" r="3.7" fill="white" stroke="{color}" stroke-width="2.1"/>')
        yd=158+i*34
        parts.append(f'<path d="M709 {yd}h36" stroke="{color}" stroke-width="3"{attr}/>')
        label(758,yd+5,v['label'],15,color,w=600)
    gap=[u[-1] for u in data]
    label(709,355,f'{min(gap):.2f} to {max(gap):.2f} dB',22,w=650)
    label(709,382,'above the bound',16,'#486075')
    label(709,403,'at all 24 points',16,'#486075')
    label(39,502,'Colored lines use the digitized ordinates. The dashed line assumes aligned phases and zero interference.',15,'#486075')
    label(39,523,'A different reference unit or a processing gain would change this comparison.',15,'#486075')
    return ''.join(parts)+'</g></svg>\n'


def verify():
    need((HERE/'index.csv').read_text(encoding='utf8')==catalogue(),'sweep table')
    need((HERE/'figure15.svg').read_text(encoding='utf8')==render(),'ceiling comparison')
