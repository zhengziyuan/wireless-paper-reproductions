"""Draw new simulation points, preserving missing entries. No image data is read."""
from math import ceil, floor
from html import escape
INK='#122942'
DIM='#4b6176'
GRID='#d9e3ec'
PALETTE={'NoRIS':'#55667e','TwoStage':'#ce5317','AO':'#006a90','Extra':'#227550'}
LABEL={'NoRIS':'No RIS','TwoStage':'Two-stage','AO':'Alternating','Extra':'Extra candidates'}
BASE=['NoRIS','TwoStage','AO']

class Canvas:
    def __init__(self,title,description,h):
        self.lines=[f'<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="{h}" viewBox="0 0 1160 {h}">',
            '<title>'+escape(title)+'</title><desc>'+escape(description)+'</desc>',
            '<rect width="100%" height="100%" fill="white"/>',
            '<g font-family="DejaVu Sans,Arial,sans-serif">']
        self.text(36,38,title,27,INK,'bold')
        self.text(37,68,description,16,DIM)
    def text(self,x,y,t,size=15,color=INK,w='normal',anchor='start'):
        self.lines.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" font-size="{size}" font-weight="{w}" text-anchor="{anchor}">{escape(str(t))}</text>')
    def line(self,x,y,X,Y,color=GRID,width=1,dash=''):
        self.lines.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{X:.2f}" y2="{Y:.2f}" stroke="{color}" stroke-width="{width}"'+
                          (f' stroke-dasharray="{dash}"' if dash else '')+'/>')
    def dot(self,x,y,m):
        c=PALETTE[m]
        if m=='AO':
            self.lines.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="6.3" fill="white" stroke="{c}" stroke-width="2.8"/>')
        elif m=='TwoStage':
            self.lines.append(f'<path d="M{x:.2f} {y-5:.2f}l5 5 -5 5 -5 -5z" fill="{c}"/>')
        elif m=='Extra':
            self.lines.append(f'<path d="M{x:.2f} {y-5:.2f}l5 9 -10 0z" fill="{c}"/>')
        else:
            self.lines.append(f'<rect x="{x-4.5:.2f}" y="{y-4.5:.2f}" width="9" height="9" fill="{c}"/>')
    def series(self,points,m):
        for a,b in zip(points,points[1:]):
            if a and b:self.line(*a,*b,PALETTE[m],2.5,'7 4' if m=='TwoStage' else '')
    def legend(self,keys):
        for j,m in enumerate(keys):
            x=43+184*j
            self.series([(x,102),(x+30,102)],m)
            self.dot(x+15,102,m)
            self.text(x+41,107,LABEL[m],16,INK,'bold')
    def save(self,f):
        f.write_text('\n'.join(self.lines+['</g>','</svg>','']),encoding='utf8',newline='\n')

def chart(out,title,subtitle,data,rows,keys,mode,foot):
    h=196+282*len(rows)
    p=Canvas(title,subtitle,h)
    p.legend(keys)
    p.text(1125,107,'Hotspot users on horizontal axis',16,DIM,anchor='end')
    values=[v for v in data.values() if v is not None]
    tick=4 if max(values)>12 else 3 if max(values)>8 else 2
    lo=min(0,tick*floor(min(values)/tick))
    hi=tick*ceil((max(values)+.2)/tick)
    for r,(version,name) in enumerate(rows):
        y=130+282*r
        p.line(36,y,1124,y,INK,1.5)
        p.text(37,y+26,name,18,INK,'bold')
        for c,db in enumerate((0,10,20)):
            x=78+366*c
            p.text(x+150,y+51,f'Satellite K = {db} dB',16,DIM,'bold','middle')
            def scale(a):return y+244-180*(a-lo)/(hi-lo)
            for v in range(lo,hi+1,tick):
                p.line(x,scale(v),x+300,scale(v),GRID if v else DIM,1.2)
                p.text(x-12,scale(v)+5,v,14,DIM,anchor='end')
            xx=[x+60*j for j in range(6)]
            for j,v in enumerate(xx):
                p.text(v,y+265,j+1,14,DIM,anchor='middle')
            if version=='B' and db==0:
                p.lines.append(f'<rect x="{x+9}" y="{y+123}" width="156" height="62" fill="white"/>')
                p.text(x+87,scale((hi+lo)/2)-6,'U = 1–4',15,DIM,'bold','middle')
                p.text(x+87,scale((hi+lo)/2)+15,'Infeasible',14,DIM,anchor='middle')
            points={}
            for key in keys:
                vals=[data[version,db,u,key] for u in range(1,7)]
                points[key]=[(a,scale(b)) if b is not None else None for a,b in zip(xx,vals)]
                p.series(points[key],key)
            for key in ['AO','NoRIS','TwoStage','Extra']:
                for pt in points.get(key,[]):
                    if pt:p.dot(*pt,key)
    p.line(36,h-55,1124,h-55,GRID,1.2)
    p.text(36,h-25,foot,15,DIM)
    p.save(out/mode)

def charts(out,t,s,x):
    labels=[('archive','01    Historical scores   /   25 W'),('B','02    Corrected array   /   100 W, archived coordinates'),
            ('A','03    Separate beam centres   /   100 W, assumed 50 km spacing')]
    data={(m,r['satellite_dB'],r['U'],r['scheme']):r[m] for m,_ in labels for r in t}
    chart(out,'Figure 10    /    Three reconstructions','Hotspot sum rate (bit/s/Hz). Historical scores use the old rule. Both 100 W designs use 1,000 paired channel draws.',
          data,labels,BASE,'three.svg','No line across missing historical AO scores at U = 5. The 100 W tests require −3 dB for each protected user. Close values may overlap.')
    for m,name in labels:
        subtitle='Archive and direct-link replay. AO at U = 5 is missing from the archive.' if m=='archive' else 'Table I LoS settings. Full interference and noise, 50 starts per method, 1,000 matched draws.'
        chart(out,name,subtitle,{k:v for k,v in data.items() if k[0]==m},[(m,'Hotspot sum rate   /   bit/s/Hz')],BASE,
              m+'.svg','Read across within one satellite setting. The number of protected users is 16 minus the number of hotspot users.')
    delta={(m,r['satellite_dB'],r['U'],r['scheme']):None if r[m] is None else r[m]-r['paper'] for m in 'BA' for r in t}
    chart(out,'How far did the rates move?', 'New mean minus published reading (bit/s/Hz). A positive value means a higher numerical rate under the new assumptions.',
          delta,labels[1:],BASE,'difference.svg','These differences mix the scoring rule, interference, numerical search and physical assumptions. For RIS gains, compare within each model.')
    gains={(r['model'],r['satellite_dB'],r['U'],r['scheme']):r['delta_from_direct'] for r in s}
    gains.update({(r['model'],r['satellite_dB'],r['U'],'Extra'):r['delta_NoRIS'] for r in x})
    methods=['TwoStage','AO','Extra']
    for m in methods:
        for u in range(1,5):gains['B',0,u,m]=None
    chart(out,'What did the surface add?', 'Paired gain over No RIS (bit/s/Hz). Positive values favour the reflecting surface. The extra search uses more computation.',
          {k:v for k,v in gains.items() if k[3] in methods},labels[1:],methods,'gains.svg',
          'All methods see the same 1,000 draws in each setting. Extra candidates are scored before testing. U = 1–4 at 0 dB fail admission in B.')
