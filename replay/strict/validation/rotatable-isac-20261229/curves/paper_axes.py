"""ISAC v2 panel paths, tick checks and direction of the trade-off axis."""
import argparse
from pathlib import Path
from hashlib import sha256
import re
import json

SOURCE='arXiv:2512.20987v2'
DIGEST='156e50a042bb622c3fa7ab48fe2c2f436ffa959c65a4b0fdbbe855e82ad2d318'
HERE=Path(__file__).resolve().parent
# Solid then dashed in stream order. The three colors repeat.
DIRECT=['Rot+Rot','Rot+Fix','Rot+None','Fix+Rot','Fix+Fix','Fix+None']
ROTATE=['BS/90','BS/45','BS/0','BS/no RIS','RIS/45','RIS/0']
TRADE=['Rot+Rot','Rot+Fix','Fix+Rot','Fix+Fix']
YR=[(0,12),(-5,5),(6,13),(3,11),(.1,.6),(.55,.85),(4,16),(10,16),(.15,.6),
    (-2,12),(6,18),(.45,.9),(-3,3),(5,8.5),(.55,.85),(0,10)]
RGB=['0.48999 0.0900879 0.570313','0.910156 0.219971 0.469971','0.949219 0.419922 0.0599976']*2
FOUR=['0.0700684 0.439941 0.75','0.869141 0.330078 0','0.929688 0.689453 0.129883','0.519531 0.0900879 0.820313']
RUN=re.compile(r'^([-\d.]+ [-\d.]+ m\s*(?:[-\d.]+ [-\d.]+ l\s*){3,})S',re.M)
CIRCLE=re.compile(r'^([-\d.]+) ([-\d.]+) m\n((?:[-.\d ]+ c\n){4})S Q',re.M)


def need(x,s):
    if not x:raise ValueError(s)


def axes(f):
    need(2<=f<=17,'figure')
    if f<=7:return 'P_dBm',list(range(26,35,2)),DIRECT
    if f<=10:return 'BS_row',list(range(4,9)),DIRECT
    if f<=13:return 'K',list(range(2,7)),DIRECT
    if f<=16:return 'degrees',list(range(0,91,9)),ROTATE
    return 'NMSE',[1,.3],TRADE


def trace(f,s):
    left,bottom,width,height=map(float,re.findall(r'^([\d.]+ [\d.]+ [\d.]+ [\d.]+) re$',s,re.M)[1].split())
    need(3000<width<3300 and 2400<height<2900,'panel box')
    ticks=[float(v)for v in re.findall(r'\((-?[\d.]+)\)Tj',s)]
    lo,hi=YR[f-2]
    need(ticks==sorted(set(ticks))and (ticks[0],ticks[-1])==(lo,hi),'ordinate ticks')
    title,xlabels,order=axes(f)
    groups=[[float(v)for v in re.findall(r'\(([\d.]+)\)',m)]for m in re.findall(r'\[([^]]+)\]TJ',s)]
    need([g for g in groups if len(g)>3]==[xlabels if f<17 else [i/10 for i in range(3,11)]],'horizontal ticks')
    paths=[m for m in RUN.finditer(s) if abs(float(m[1].split()[-3])-float(m[1].split()[0]))>390]
    need(len(paths)==len(order),'path count')
    data={}
    for j,(name,path,color) in enumerate(zip(order,paths,FOUR if f==17 else RGB,strict=True)):
        prefix=s[:path.start()]
        dashed=(re.findall(r'\[([ \d.]+)\] 0 d',prefix)or[''])[-1].strip()
        need(bool(dashed)==(f<17 and j>=3),'stroke style')
        need(re.findall(r'^([\d. ]+) RG$',prefix,re.M)[-1]==color,'stroke')
        a,b=map(float,re.search(r'q ([.\d]+) 0 0 -([.\d]+) 0 0 cm\n$',prefix).groups())
        px=list(map(float,path[1].split()[::3]))
        py=list(map(float,path[1].split()[1::3]))
        x=[(t*a-left)/width for t in px]
        y=[(-t*b-bottom)/height for t in py]
        need(min(y)>=-.00001 and max(y)<=1.00001,'range')
        if f<17:
            need(len(x)==len(xlabels) and max(abs(v-i/(len(x)-1))for i,v in enumerate(x))<1.e-5,'uniform x')
            x=xlabels
        else:
            need(min(x)>=0 and max(x)<=1,'frontier coordinates')
            end=paths[j+1].start() if j+1<len(paths)else s.find(' re\n',path.end())
            markers=list(CIRCLE.finditer(s[path.end():end]))
            need(len(markers)==len(x),'one circle per path vertex')
            for v,u,m in zip(px,py,markers,strict=True):
                opposite=float(m[3].splitlines()[1].split()[4])
                need(abs((opposite+float(m[1]))/2-v)<.09 and abs(float(m[2])-u)<.09,'marker centers')
            x=[round(1-.7*t,9) for t in x]
        data[name]=dict(x=x,y=[round(lo+t*(hi-lo),9)for t in y])
    return dict(axis=title,domain=xlabels,ticks=ticks,order=order,series=data)


def extract(file):
    from pypdf import PdfReader
    need(sha256(file.read_bytes()).hexdigest()==DIGEST,'public v2 PDF')
    pdf=PdfReader(file)
    figures={}
    for i in range(1,17):
        form=pdf.pages[12+(i-1)//4]['/Resources']['/XObject']['/Fm'+str(i)]
        buf=form.get_data()
        figures[str(i+1)]=dict(form_sha256=sha256(buf).hexdigest(),**trace(i+1,buf.decode('latin1')))
    return dict(source=SOURCE,sha256=DIGEST,figures=figures)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('pdf',type=Path)
    need(extract(ap.parse_args().pdf)==json.loads((HERE/'readings.json').read_bytes()),'readback')
    print('Verified sixteen figure streams, ticks and curves.')
