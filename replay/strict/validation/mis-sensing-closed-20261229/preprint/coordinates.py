"""Extract numerical observations from a local copy of the first preprint."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re

HERE=Path(__file__).resolve().parent
SOURCE='https://arxiv.org/pdf/2509.15627v1'
FINGERPRINT='765416074eb87171ad9f8100cb5c958a6426b081d8f23f96ce390f684cd2d630'
# Beam order first, target second. These labels are pixels in v1.
CLOSED=[
    [-.01,-24.81,-26.81,-11.10,-26.90,-28.99,-16.26,-21.39,-28.90],
    [-25.41,-9.00,-25.41,-24.72,-35.70,-24.72,-27.46,-20.25,-27.46],
    [-26.81,-24.81,-.01,-28.99,-26.90,-11.10,-28.90,-21.39,-16.26],
    [-14.88,-34.56,-35.30,-.05,-33.24,-32.06,-24.97,-26.98,-39.50],
    [-20.11,-16.99,-20.11,-24.86,-1.59,-24.86,-26.30,-22.07,-26.30],
    [-35.30,-34.56,-14.88,-32.06,-33.24,-.05,-39.50,-26.98,-24.97],
    [-20.23,-34.41,-41.98,-12.50,-32.12,-33.33,-.94,-28.13,-38.23],
    [-31.65,-24.04,-31.65,-28.41,-29.76,-28.41,-35.85,-4.44,-35.85],
    [-41.98,-34.41,-20.23,-33.33,-32.12,-12.50,-38.23,-28.13,-.94],
]
SINR=[21.71,18.89,21.71,29.42,28.21,29.42,22.92,26.73,22.92]
# The horizontal units for Figs. 10 and 11 count elevations. The legend fixes azimuth count.
NAMES=['6','7','8','9']
DIRS=['15/2','16/2','17/2','16/3']
WORST=['lower envelope']
PANELS={
    4:(4,22,15,30,NAMES),
    5:(-40,20,15,30,NAMES+WORST),
    6:(16,32,10,14,['-1','-2','-3','-4']),
    7:(-50,40,10,14,['-4','-3','-2','-1']+WORST),
    8:(-5,35,10,15,['8','9','10']),
    9:(-5,25,7,12,['5','6','7']),
    10:(24,38,2,7,DIRS),
    11:(-50,60,2,7,DIRS+WORST)
}


def require(x,why):
    if not x:raise ValueError(why)


def annotations(s,beam):
    gains={}
    for i,d in re.findall(r'\(Target (\d)(?:\)Tj\s*(?:[^(]*?)\(| )(-?\d+\.\d{2})dB\)',s):
        require(int(i)not in gains,'unique annotation')
        gains[int(i)]=float(d)
    require(len(gains)==9 and max(gains,key=gains.get)==beam,'beam index')
    snr,=re.findall(r'\(SINR (\d+\.\d{2})dB\)',s)
    return [gains[j]for j in range(1,10)],float(snr)


def curves(s,fig):
    lo,hi,left,right,names=PANELS[fig]
    frames=re.findall(r'^([\d.]+ [\d.]+ [\d.]+ [\d.]+) re$',s,re.M)
    x,y,w,h=map(float,frames[2].split())
    require(2999<=w<=3166 and 2272<=h<=2453,'frame')
    labels=re.findall(r'\((-?\d+)\)Tj',s)
    require(str(lo)in labels and str(hi)in labels,'ticks')
    rows=re.findall(r'^([\d.]+ [\d.]+ m\s*(?:[\d.]+ [\d.]+ l\s*){3,})S',s,re.M)
    lines=[p.split()for p in rows if float(p.split()[-3])-float(p.split()[0])>800]
    series=[]
    for name,row in zip(names,lines,strict=True):
        n=16 if fig==5 and name not in WORST else 5 if fig in [6,7]else 6
        require(len(row)==3*n,'path length')
        axis=[left+j*(right-left)/(n-1)for j in range(n)]
        px=list(map(float,row[::3]))
        py=list(map(float,row[1::3]))
        require(max(abs(a-x-w*j/(n-1))for j,a in enumerate(px))<.015,'abscissa')
        require(min(py)>=y and max(py)<=y+h,'vertical range')
        values=[round(lo+(hi-lo)*(a-y)/h,8)for a in py]
        series.append(dict(label=name,x=axis,y=values))
    return dict(frame=[x,y,w,h],range=[lo,hi],series=series)


def extract(file):
    from pypdf import PdfReader
    require(sha256(file.read_bytes()).hexdigest()==FINGERPRINT,'v1 PDF identity')
    doc=PdfReader(file)
    def stream(i):
        page=9 if i<=10 else 10 if i<=21 else 11 if i<=25 else 12
        return doc.pages[page]['/Resources']['/XObject']['/Im'+str(i)].get_data().decode('latin1')
    require(all(all('/R'+str(k)+' Do'in stream(i)for k in range(8,12))for i in range(2,11)),'raster panels')
    gains,snr=zip(*(annotations(stream(i+10),i)for i in range(1,10)),strict=True)
    return dict(source=SOURCE,digest=FINGERPRINT,annotations={
        '2':dict(method='read from raster labels',gain=CLOSED,sinr=SINR),
        '3':dict(method='extracted text',gain=list(gains),sinr=list(snr))},
        figures={str(j):curves(stream(j+16),j)for j in PANELS})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdf',type=Path)
    args=parser.parse_args()
    require(extract(args.pdf)==json.loads((HERE/'v1.json').read_text('utf-8')),'observations')
    print('Verified PDF identity, figure structure, embedded labels and line coordinates. Figure 2 needs visual confirmation.')
