"""Nine physical beam maps on the power-protected SINR 851 schedule."""
import argparse
import csv
import io
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from peak_check import ROOT,DIRECTIONS,ETA,FLOOR,matrix,parse,array,require
from peak_charts import Plot,INK,MUTED,RULE,WHITE,rows,trial

AZ=np.linspace(0.,90.,61)
POL=np.linspace(30.,70.,41)
FIELDS=['design','target','slot','polar']+[f'az{a:g}'for a in AZ]
PALETTE=('#11273f','#183961','#205783','#267397','#248c9f','#36a6a1','#6ab99b',
         '#a6cb92','#d0d983','#eee378','#f5c553','#ec9145','#cc5537')


def selected(folder):
    table=rows(folder/'targets.csv')
    name=trial({v['design']:v for v in table},'floor851')
    info=[v for v in table if v['design']==name]
    require(len(info)==9 and all(int(row['target'])==j for j,row in enumerate(info)),
            'nine scheduled beams')
    return name,info


def samples(folder=ROOT):
    name,info=selected(folder)
    q=json.loads((ROOT/(name.replace('_','-')+'.json')).read_bytes())
    phi=parse(q['phi']);theta=parse(q['theta'])
    xy=np.array([(a,p)for p in POL for a in AZ])
    W=np.array([array(phi,theta,j).ravel()for j in q['point']['slots']])
    power=ETA*abs(matrix(xy)@W.T)**4
    values=[]
    for k,(point,row)in enumerate(zip(DIRECTIONS,info,strict=True)):
        allowed=np.any(abs(xy-point)>=[22.5,10.],axis=1)
        signal=float(row['signal'])
        contrast=10.*np.log10(signal/(max(power[allowed,k])+FLOOR))
        center=np.all(xy==point,axis=1)
        require(abs(float(power[center,k][0])-signal)<1.e-8 and
                contrast>=float(row['lower_db'])-1.e-7,'map field and enclosure')
        levels=10.*np.log10(np.maximum(power[:,k],1.e-300)/signal)
        values.append(levels.reshape(len(POL),len(AZ)))
    return np.asarray(values)


def table(folder=ROOT):
    name,info=selected(folder)
    db=samples(folder)
    f=io.StringIO()
    writer=csv.writer(f,lineterminator='\n')
    writer.writerow(FIELDS)
    for k,row in enumerate(info):
        for j,p in enumerate(POL):
            writer.writerow([name,k,row['slot'],f'{p:g}',*[format(x,'.10g')for x in db[k,j]]])
    return f.getvalue()


def decode(folder=ROOT,body=None):
    name,info=selected(folder)
    cells=rows(folder/'beam-grid.csv')if body is None else list(csv.DictReader(io.StringIO(body)))
    require(len(cells)==9*len(POL),'map coverage')
    values=np.zeros((9,len(POL),len(AZ)))
    for i,row in enumerate(cells):
        k,j=divmod(i,len(POL))
        require(list(row)==FIELDS and row['design']==name and row['slot']==info[k]['slot']
                and int(row['target'])==k and float(row['polar'])==POL[j],'beam order')
        values[k,j]=[float(row[v])for v in FIELDS[4:]]
    return values,info


def validate(folder=ROOT):
    data,_=decode(folder)
    error=float(np.max(abs(data-samples(folder))))
    require(error<1.e-6,'field agreement at each sampled direction')
    return dict(samples=data.size,maximum_db=error)


def paint(p,x,y,values):
    """Merge adjacent cells of the same color within a row."""
    bins=np.clip(1+np.floor((values+60.)/5.).astype(int),0,len(PALETTE)-1)
    paths=[[]for _ in PALETTE]
    for j,row in enumerate(bins):
        v=y+160-4*j
        lower=max(y,v-2);upper=min(y+160,v+2)
        breaks=np.r_[0,1+np.flatnonzero(row[1:]!=row[:-1]),len(row)]
        for a,b in zip(breaks[:-1],breaks[1:],strict=True):
            left=max(x,x+6*a-3)
            right=min(x+360,x+6*b-3)
            paths[row[a]].append(f'M{left},{lower}H{right}V{upper}H{left}Z')
    for parts,color in zip(paths,PALETTE,strict=True):
        if parts:p.body.append(f'<path d="{"".join(parts)}" fill="{color}"/>')


def diagram(folder=ROOT,body=None):
    cells,info=decode(folder,body)
    p=Plot(1360,992,'Nine scheduled echoes with per-target power floors',
       'SINR 851 positions   /   30 dBm   /   20 × 20 and 16 × 16 layers   /   axes in degrees   /   normalized to each desired echo')
    p.text(54,117,'Power relative to target (dB)',15,INK,heavy=True)
    for i,color in enumerate(PALETTE):
        x=304+42*i
        p.body.append(f'<rect x="{x}" y="100" width="42" height="19" fill="{color}"/>')
        if i%2==1 or i==12:
            p.text(x,136,5*(i-13),12,MUTED,'middle')
    p.text(289,114,'<',15,MUTED,'middle')
    p.text(870,114,'≥ 0',14,MUTED,'middle')
    p.point(930,111,INK,2,6.)
    p.text(945,116,'Target',14)
    p.point(1041,111,INK,1,5.)
    p.text(1056,116,'Peak witness',14)
    p.text(1203,116,'- -  Guard',14,MUTED)
    for k,row in enumerate(info):
        r,c=divmod(k,3)
        x,y=70+c*437,194+r*252
        a,b=DIRECTIONS[k]
        xx=lambda u:x+4.*u
        yy=lambda v:y+4.*(70.-v)
        p.text(x,y-20,f"T{k+1}   ({a:g}°, {b:g}°)    slot {row['slot']}",15,INK,heavy=True)
        p.text(x+360,y-20,f"SINR {float(row['sinr_db']):+.2f} dB",14,MUTED,'end')
        paint(p,x,y,cells[k])
        xa,xb=xx(max(0.,a-22.5)),xx(min(90.,a+22.5))
        ya,yb=yy(min(70.,b+10.)),yy(max(30.,b-10.))
        p.body.append(f'<rect x="{xa:g}" y="{ya:g}" width="{xb-xa:g}" height="{yb-ya:g}" '+
                      'fill="none" stroke="#ffffff" stroke-width="1.4" stroke-dasharray="5 4"/>')
        for a0 in (0,45,90):p.text(xx(a0),y+181,a0,12,MUTED,'middle')
        for b0 in (30,50,70):p.text(x-12,yy(b0)+4,b0,12,MUTED,'end')
        p.text(x+180,y+202,f"Peak ratio ≥ {np.floor(1000.*float(row['lower_db']))/1000.:.3f} dB",14,INK,'middle',True)
        p.point(xx(a),yy(b),WHITE,2,7.)
        p.point(xx(a),yy(b),INK,2,4.)
        tx,ty=xx(float(row['peak_azimuth'])),yy(float(row['peak_polar']))
        p.body.append(f'<rect x="{tx-5:.2f}" y="{ty-5:.2f}" width="10" height="10" '+
                      'stroke="#ffffff" stroke-width="2" fill="#162b3e"/>')
    p.text(54,965,'Horizontal axis — azimuth. Vertical axis — polar angle. Colors use a 61 × 41 display mesh. Peak bounds use the continuous sector.',15,MUTED)
    svg=p.finish()
    ET.fromstring(svg)
    return svg


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=ROOT)
    parser.add_argument('--output',type=Path,help='new directory for the map table and SVG')
    a=parser.parse_args()
    if a.output:
        a.output.mkdir(parents=True,exist_ok=False)
        body=table(a.input)
        (a.output/'beam-grid.csv').write_bytes(body.encode())
        (a.output/'beam-patterns.svg').write_bytes(diagram(a.input,body).encode())
    else:
        print(validate(a.input))
        require(diagram(a.input)==(a.input/'beam-patterns.svg').read_text(encoding='utf8'),
                'reconstructed nine panels')
