"""Extract numerical readings only from the public first preprint."""
from pathlib import Path
from hashlib import sha256
import re
import json

SOURCE='arXiv:2412.19071v1'
DIGEST='9e74902f50fcf95f804ec8ca70b758d7e827584b480637e63dc44f0d75c7a559'
HERE=Path(__file__).resolve().parent
LONG=re.compile(r'^([-.\d]+ [-.\d]+ m\s+(?:[-.\d]+ [-.\d]+ l\s+){2,})S',re.M)
COLOURS=['0.859375 0 0.419922','0.859375 0.419922 0','0.250977 0.462891 0.642578']*2


def need(v,k):
    if not v:raise ValueError(k)


def forms(path):
    from pypdf import PdfReader
    from io import BytesIO
    b=path.read_bytes()
    need(sha256(b).hexdigest()==DIGEST,'v1 digest')
    pdf=PdfReader(BytesIO(b))
    need(len(pdf.pages)==13,'pagination')
    s=re.sub(r'\s+','',pdf.pages[10].extract_text())
    for j in range(9):
        x=6+2*(j//3)
        k=[8,16,32][j%3]
        need(f"({chr(97+j)})M={x}×{x}={x*x},K={k}."in s,'heatmap order')
    return {i:pdf.pages[9 if i<10 else 10 if i<19 else 11]['/Resources']['/XObject']['/Im'+str(i)].get_data()
            for i in range(8,23)}


def matrix(i,t):
    m=6+(i-10)//3*2
    k=(8,16,32)[(i-10)%3]
    a=re.findall(r'\[((?:\([\d.]+\)[\d.-]*)+)\]TJ',t)
    groups=[[v for v in re.findall(r'\((\d\.\d\d)\)',s)]for s in a]
    rows=[[float(v)for v in r]for r in groups if r]
    need(len(rows)==m and all(len(r)==m for r in rows),'heatmap size')
    need(any([int(u)for u in re.findall(r'\((\d+)\)',s)]==list(range(1,m+1))for s in a),'column labels')
    increments=re.findall(r'^0 ([.\d]+) Td',t,re.M)
    width,height=map(float,t.splitlines()[5].split()[2:4])
    need(width==height==(2745 if i==18 else 2775),'cell grid')
    need(len(increments)>=m-1 and all(abs(float(w)-height/(10*m))<.001 for w in increments[:m-1]),'increasing row coordinates')
    need(1<=min(map(min,rows)) and max(map(max,rows))<5 and rows[-1][-1]==1,'range')
    return dict(M=m*m,K=k,gains=rows)



def series(i,t):
    """Decode numerical paths. The two-pattern & four-pattern panels use 360 samples."""
    u=[int(a)for a in re.findall(r'\((-?\d+)\)',re.findall(r'\[([^]]+)\]TJ',t)[0])]
    v=[float(a)for a in re.findall(r'\(([-.\d]+)\)Tj',t)]
    a,b,w,h=map(float,t.splitlines()[7].split()[:4])
    beam=i in (8,9)
    if beam:
        need(u==list(range(-80,81,20)) and v[-2:]==[10,-2],'angle axes')
        v=v[:-2]
        need(v==([k*.5 for k in range(9)]if i==8 else list(range(0,15,2))),'beam axes')
        x=[-90+180*j/359 for j in range(360)]
        colors=['0 0.447021 0.740234 RG','0.851563 0.324951 0.0979004 RG',
                '0.929688 0.693359 0.125 RG','0.493896 0.184082 0.556641 RG'][:2 if i==8 else 4]+['0.501953 G']
    else:
        x=u
        if i==22:
            need(u==list(range(2,17,2)) and v==list(range(8,42,3))+[36,16,4,6,4,2],'coverage scales')
            v=v[:-6]
        else:
            m=8+(i-19)*2
            need(u==list(range(0,m*m//2+1,m)),'allocation')
            need(v==list(range(*[(1,10),(2,21,2),(5,38,4)][i-19])),'linear SNR')
        colors=[c+' RG'for c in COLOURS]
    factor=(v[-1]-v[0])/h*(.01 if beam else 1)
    y=[]
    for j,g in enumerate(LONG.finditer(t)):
        s=t[:g.start()].rstrip()
        need(s.splitlines()[-1]==colors[j],'line order')
        dash=(re.findall(r'^\[([ \d]+)\] 0 d',s,re.M)or[''])[-1].strip()
        dotted=('15 15'if j==len(colors)-1 else '60 60' if i==9 and j<2 else '')if beam else (
                '75 45' if (j<3)==(i==22) else '')
        need(dash==dotted,'line style')
        r=g[1].split()
        xx=list(map(float,r[::3]))
        yy=list(map(float,r[1::3]))
        need(len(xx)==len(yy)==len(x),'samples')
        need(max(abs(q-a-w*k/(len(x)-1))for k,q in enumerate(xx))<=.01,'abscissae')
        need(b-.01<=min(yy)<=max(yy)<=b+h+.01,'ordinates')
        y.append([v[0]+(p-b)*factor for p in yy])
    need(len(y)==len(colors),'curve count')
    return dict(x=x,y=y,allowance=.01*factor)


def assemble(items):
    paths={i:series(i,items[i].decode('latin-1')) for i in [8,9,19,20,21,22]}
    grids=[matrix(i,items[i].decode('latin-1'))for i in range(10,19)]
    return dict(source=SOURCE,digest=DIGEST,angles=[paths[8],paths[9]],heatmaps=grids,
                splits=[paths[i]for i in (19,20,21)],users=paths[22])


def extract(path):
    return assemble(forms(path))


if __name__=='__main__':
    import sys
    need(extract(Path(sys.argv[1]))==json.loads((HERE/'references.json').read_bytes()),'published readings')
    print('2,880 angular ordinates, 600 cells, 108 allocations, 48 user settings')

