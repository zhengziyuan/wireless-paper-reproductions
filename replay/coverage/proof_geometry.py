"""Recover plotted coordinates from the tick labels and compare to computed tables.

Only the new gallery pages are read. This check does not call a renderer
or any optimizer. A pixel tolerance allows for rounding in the SVG text.
"""
import csv
import itertools
import json
import math
from pathlib import Path
import re
from xml.etree import ElementTree as XML
from collections import defaultdict

ROOT=Path(__file__).resolve().parents[1]/'origins'
EPS=.023
NS='{http://www.w3.org/2000/svg}'


def need(cond,*why):
    if not cond:raise ValueError(why)


def read(f):
    with f.open(encoding='utf8',newline='')as stream:
        return list(csv.DictReader(stream))


def affine(ticks,sign=1):
    """Fit a map from printed values to viewport coordinates."""
    pairs=list(ticks)
    need(len(pairs)>=2,'axis',pairs)
    x,y=zip(*pairs)
    xu=sum(x)/len(x);yu=sum(y)/len(y)
    k=sum((a-xu)*(b-yu)for a,b in pairs)/sum((a-xu)**2 for a in x)
    need(k*sign>0,'axis direction',pairs)
    result=lambda a:yu+k*(float(a)-xu)
    need(max(abs(result(a)-b)for a,b in pairs)<EPS,'inconsistent tick text',pairs)
    return result


def number(t):
    return re.fullmatch(r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?',t,re.I)


def poly(node):
    xy=[float(s)for s in re.split('[, ]+',node.get('points').strip())]
    need(len(xy)%2==0,'pairs')
    return list(zip(xy[::2],xy[1::2],strict=True))


def styles(a):
    return (a.get('stroke','none').lower(),a.get('stroke-dasharray','none'))


class Page:
    def __init__(self,source):
        self.source=source.name
        self.doc=XML.fromstring(source.read_bytes())
        self.width=float(self.doc.get('width'));self.height=float(self.doc.get('height'))
        self.words=[(float(a.get('x')),float(a.get('y')),a.get('text-anchor','start'),a.text.strip())
                    for a in self.doc.iter(NS+'text')if a.text and a.text.strip()]
        self.values=[(x,y,p,float(t))for x,y,p,t in self.words if number(t)]
        self.checked=0;self.worst=0.
        self.curves=0
        self.paths=[v for v in self.doc.iter(NS+'polyline')]
        self.dots=[(float(q.get('cx')),float(q.get('cy')),q) for q in self.doc.iter(NS+'circle')if 'cx'in q.attrib]
        self.markers=[(*map(float,m.groups()),a)for a in self.doc.iter(NS+'g')
          if (m:=re.fullmatch(r'translate\(([-.0-9]+),([-.0-9]+)\)',a.get('transform','')))]
        self.text=' '.join(' '.join(s.split())for x,y,p,s in self.words)

    def ticks(self,left,top,right,bottom,dx=12,dy=5,gutter=23,reverse=False):
        y=[(v,b-dy)for a,b,p,v in self.values if p=='end'and abs(a-left+dx)<.2 and top-.2<=b-dy<=bottom+.2]
        x=[(v,a)for a,b,p,v in self.values if p=='middle'and abs(b-bottom-gutter)<.2 and left-.2<=a<=right+.2]
        return affine(x,-1 if reverse else 1),affine(y,-1)

    def measure(self,expected,x,y):
        err=max(abs(expected[0]-x),abs(expected[1]-y))
        need(math.isfinite(err) and err<EPS,self.source,self.checked,'coordinate',expected,x,y,err)
        self.checked+=1;self.worst=max(err,self.worst)

    def curve(self,xy,values,color=None,dash=None):
        line=self.paths[self.curves]
        self.curves+=1
        expected=list(values)
        coords=poly(line)
        need(len(coords)==len(expected)>0,self.source,'sample count',self.curves,len(coords),len(expected))
        stroke,d=styles(line)
        need((color is None or stroke==color)and(dash is None or d==dash),
             self.source,'legend mapping',self.curves,stroke,d)
        for (x,y),(a,b)in zip(expected,coords,strict=True):
            self.measure((xy[0](x),xy[1](y)),a,b)

    def summary(self,extra=None):
        need(self.checked and self.curves==len(self.paths),self.source,'series count',self.curves,len(self.paths))
        return dict(file=self.source,coordinates=self.checked,curves=self.curves,
               largest_pixel_error=round(self.worst,6),**(extra or {}))


def service(root=ROOT):
    """Independently compare the locked and rotating rates, including paired SE."""
    import statistics as st
    output=[]
    base=root/'isac-kkt/service'
    for stem,key,desc in [('service','mode','Same two-start search'),('margin','policy','Nested starts')]:
        p=Page(base/(stem+'.svg'))
        data=read(base/(stem+'.csv'))
        need(len(data)==400 and len(p.dots)==300 and desc in p.text,'service experiment')
        fixed=data[::4]
        need([r['seed']for r in fixed]==[str(i)for i in range(1,101)]and
             all(v[key]=='fixed'and abs(float(v['gain']))<1.e-10 for v in fixed),'locked reference')
        for j,(mode,color,header)in enumerate(zip(('BS','RIS','both'),('#2067ad','#74438d','#006e60'),
                ('Only the BS rotates','Only the RIS rotates','Both rotate'),strict=True)):
            left=67+404*j
            X,Y=p.ticks(left,160,left+312,472,dx=14)
            levels=sorted(v for a,b,_,v in p.values if abs(a-left+14)<.2 and 160<=b<=477)
            need(levels[0]==0 and abs(X(levels[-1])-left-312)<EPS and header in p.text,'diagonal scale')
            for v in levels:
                p.curve((X,Y),[(0,v),(levels[-1],v)])
                p.curve((X,Y),[(v,levels[-1]),(v,0)])
            p.curve((X,Y),[(0,0),(levels[-1],levels[-1])],dash='5 5')
            diff=[]
            for i,(f,r)in enumerate(zip(fixed,data[j+1::4],strict=True)):
                need(f['seed']==r['seed']and r[key]==mode,'channel pairing')
                a,b=float(f['rate']),float(r['rate'])
                c,d,e=p.dots[j*100+i]
                need(styles(e)[0]==color,'policy marker')
                p.measure((X(a),Y(b)),c,d)
                diff.append(b-a)
                need(close(b-a,r['gain']),'gain mismatch')
            high=sum(t>1.e-6 for t in diff)
            low=sum(t< -1.e-6 for t in diff)
            part=p.text.split(header,1)[1].split('rotates')[0].split('Both rotate')[0]
            need(f'Paired gain {st.mean(diff):+.3f} ± {st.stdev(diff)/10:.3f} SE' in part and
                 f'{high} higher / {low} lower / {100-high-low} tied'in part,'paired statistic')
        need(len(p.paths)==p.curves+1 and poly(p.paths[-1])==[(32.,608.),(1218.,608.)],'footer')
        p.curves+=1
        output.append(p.summary({'paired_rates':300}))
    return output


def ma(root=ROOT):
    base=root/'ma';report=[]
    series=['convergence','power','factor','area','users','spatial','position','grid']
    figures=[(3,4),(5,6),(7,8),(9,10),(11,12),(13,14,15,16),(17,18),(19,20)]
    G,B,R,V,T='#007362','#245b9a','#b14c30','#744995','#966a13'
    for name,ids in zip(series,figures,strict=True):
        p=Page(base/'plots'/(name+'.svg'))
        n=0
        for f in ids:
            need(f'Fig. {f} 'in p.text,'caption',f)
            rows=read(base/'curves'/f'fig{f:02d}.csv')
            lanes=defaultdict(list)
            for r in rows:
                need(int(r['figure'])==f and float(r['value'])>=-1.e-8,'rate',r)
                lanes[int(r['panel']),r['curve']].append((float(r['x']),float(r['value'])))
            for j in range(1 if 5<=f<=8 or 13<=f<=16 else 2):
                a=82+600*(n%2);b=193+361*(n//2);n+=1
                xy=p.ticks(a,b,a+514,b+(278 if 5<=f<=8 else 258))
                lines=[]
                if f in (3,4):
                    panel=[6,100][j]
                    lines=[(panel,k,c,d)for k,c,d in [('MC',G,0),('minorant',B,0),('statistical',V,1)]]
                elif f in (5,6,7,8,11,12):
                    panel=[6,8][j] if f>=11 else (4 if f==8 else 6)
                    keys=['MA-MRT','MA-ZF','FPA-MRT','FPA-ZF','FPA-OPT']
                    lines=[(panel,k,c,int(k.startswith('FPA')))for k,c in zip(keys,[G,B,R,V,T],strict=True)]
                    if f>=11:lines.pop()
                elif f in (9,10,17,18):
                    panel=([100,6]if f<11 else[6,4])[j]
                    lines=[(panel,('MA-'if f<11 else '')+m,c,0)for m,c in [('MRT',G),('ZF',B)]]
                elif f<=16:
                    lines=[(z,m,c,d)for z,c in [(5,R),(10,B),(15,G)]for d,m in enumerate(['iid','bessel','sinc'])]
                else:
                    start=['MRT','ZF'][j]+'_'
                    lines=[(4 if f==19 else 6,start+k,c,d)for k,c,d in [('grid',G,0),('coordinate',B,0),('joint',R,1)]]
                for key,method,col,style in lines:
                    vals=lanes.pop((key,method))
                    need(len(set(x for x,y in vals))==len(vals),'duplicate abscissa')
                    p.curve(xy,sorted(vals),col,['none','7 5','2 6'][style])
            need(not lanes,'unplotted MA',f,list(lanes))
        report.append(p.summary())
    need(sum(p['coordinates']for p in report)==29732,'MA count')
    return report

def fullgrid(root=ROOT):
    """Read the printed axis labels and check every curve and both SE edges."""
    out=[]
    legend=[('', '#095fa3','none'),('sorted_prior_','#b54a2d','6 4'),
            ('source_','#63717c','4 5'),('refined_','#00806e','12 5 2 5')]
    folder=root/'ma'/'fullgrid'
    for f,n,stop in [(19,4,18),(20,6,12)]:
        p=Page(folder/f'fig{f}.svg')
        data=read(folder/f'fig{f}.csv')
        need(f'Figure {f} / Full grid search with {n} movable antennas' in p.text,'grid heading')
        need(len(data)==2*(stop-2),'grid table coverage')
        need([styles(v)for v in p.paths[:4]]==[(c,d)for _,c,d in legend],'line key')
        p.paths=[v for v in p.paths if len(poly(v))>2]
        fills=list(p.doc.iter(NS+'polygon'))
        need(len(fills)==4,'uncertainty bands')
        for i,mode in enumerate(('MRT','ZF')):
            rows=[r for r in data if r['mode']==mode]
            need([int(r['D'])for r in rows]==list(range(3,stop+1)) and
                 all(int(r['figure'])==f and int(r['n'])==n for r in rows),'grid axis',mode)
            for j,col in enumerate(('original','fresh')):
                left,top=94+648*j,208+340*i
                caption=[v for a,b,_,v in p.words if abs(a-left)<.1 and abs(b-top+25)<.1]
                need(len(caption)==1 and caption[0].startswith(mode)and
                     ('1,000 fresh' if j else '10 original')in caption[0],'draw labels')
                xy=p.ticks(left,top,left+552,top+221,gutter=24)
                for prefix,color,dash in reversed(legend):
                    vals=[(int(r['D']),float(r[prefix+col]))for r in rows]
                    p.curve(xy,vals,color,dash)
                band=fills[i*2+j]
                need(band.get('fill').lower()=='#e4f0f8','band color')
                edge=poly(band)
                need(len(edge)==2*len(rows),'uncertainty coordinates')
                for r,a,b in zip(rows,edge[:len(rows)],edge[len(rows):][::-1],strict=True):
                    centre=float(r[col]);err=float(r[col+'_se'])
                    need(err>=0.,'negative SE')
                    for pair,sign in ((a,1),(b,-1)):
                        p.measure((xy[0](r['D']),xy[1](centre+sign*err)),*pair)
        out.append(p.summary({'interval_vertices':8*(stop-2)}))
    need(sum(r['coordinates']for r in out)==624,'grid coordinate count')
    return out


def isac(root=ROOT):
    return _isac(root,'revised','revised')


def final_isac(root=ROOT):
    return _isac(root,'rescanned','final')


def joint(root=ROOT):
    return _isac(root,'coordinates','joint')


def _isac(root,table,stem):
    # Two distinct releases both use final-*.svg. Bind the numerical
    # table and the chart stem together before opening either file.
    base=root/{
        ('revised','revised'):'isac',
        ('rescanned','final'):'isac',
        ('coordinates','joint'):'isac-kkt',
        ('coordinates','received'):'isac-kkt/receiving',
        ('coordinates','rounds'):'isac-kkt/receiving/rounds',
        ('coordinates','final'):'isac-kkt/receiving/final',
    }[table,stem]
    rows=read(base/(table+'.csv'));reports=[];scores={}
    names=['Rot+Rot','Rot+Fix','Rot+None','Fix+Rot','Fix+Fix','Fix+None']
    scans=['BS/90','BS/45','BS/0','BS/no RIS','RIS/45','RIS/0']
    colors=['#006e60','#b7451e','#2067ad','#74438d','#926300','#973949']
    for f in range(2,18):
        p=Page(base/'charts'/f'{stem}-{f:02d}.svg')
        name='utility'if f in (2,3,8,11,14)else 'nmse'if f in (6,7,10,13,16)else 'rate'
        subset=[r for r in rows if int(r['figure'])==f]
        p.paths=[v for v in p.paths if v.get('stroke-width')=='2.2']
        ids=names if f<14 else scans if f<17 else [names[i]for i in (0,1,3,4)]
        need({r['scheme']for r in subset}==set(ids) and f'Fig. {f:02d}'in p.text,'caption and methods',f)
        xy=p.ticks(100,201,1259,593,dy=4,gutter=26,reverse=f==17)
        for j,k in reversed(list(enumerate(ids))):
            group=[r for r in subset if r['scheme']==k]
            need(len(group)==(37 if f==17 else 11 if f>=14 else 5),'axis length')
            data=[]
            for r in sorted(group,key=lambda t:float(t['coordinate'])):
                u,r0,n,rho=map(float,[r['utility'],r['rate'],r['nmse'],r['rho']])
                need(abs(u-r0+rho*n)<1.e-8 and n>=0. and 0.<=n<=1.+1.e-9 and
                     int(r['channels'])==100 and r['quantity']==name,'metric',r)
                x=float(r['x']);y=float(r['y'])
                need(y==float(r[name]) and x==float(r['nmse'if f==17 else 'coordinate']),'axes',f,k)
                tup=(u,r0,n,rho)
                need(scores.setdefault(int(r['id']),tup)==tup,'same chosen state',r['id'])
                data.append((x,y))
            p.curve(xy,data,colors[j],'8 4' if j>=3 else 'none')
        reports.append(p.summary())
    need(sum(x['coordinates']for x in reports)==len(rows)==706,'ISAC count')
    return reports


def close(a,b):return math.isclose(float(a),float(b),abs_tol=1.e-10,rel_tol=1.e-10)


def coop(root=ROOT):
    return _multisat(root/'coop/updated',False)


def wave(root=ROOT):
    return _multisat(root/'coop/propagation',True)


def _multisat(base,corrected,include_clock=True):
    reports=[];rows=read(base/'curves.csv')
    ap='AP-AO';s='MR-S-TS';u='MR-TTS-TS'
    if base.name in ('pool','matched','finish'):ap,s,u='AP-Joint','MR-S-Joint','MR-TTS-Joint'
    styles0={ap:('#007367','none'),s:('#7648aa','none'),u:('#a94910','none')}
    used=set()
    matched_only=base.name=='matched' or (base.name=='finish' and base.parent.name=='matched')
    need(len(rows)==(384 if matched_only else 1360),'cooperative display table')
    for f in range(11 if matched_only else 2,13):
        p=Page(base/f'figure-{f:02d}.svg')
        data=[q for q in rows if int(q['figure'])==f]
        for r in data:
            sinr=[float(r['sinr_'+str(j)])for j in range(1,7)]
            low=min(sinr);rate=sum(math.log2(1.+v)for v in sinr)
            need(close(r['minimum'],low) and close(r['sum_rate'],rate) and
                 close(r['value'],rate if f==12 else low),'individual SINRs',r)
            if f<4:need(close(10.**(.1*float(r['x'])),r['watts']),'dBW')
            if f in (4,5,11,12):need(close(r['x'],r['limit']),'protection')
            if f in (6,7):need(close(r['x'],r['cells']),'subsurface count')
            if f in (8,9,10):need(close(r['x'],r['ground_db']),'terrestrial factor')
        for i in range(4):
            a=106+690*(i%2);bottom=454+357*(i//2)
            xy=p.ticks(a,bottom-220,a+572,bottom)
            if f<=10:
                keys=[['AP-NoRIS',ap],['MR-S-NoRIS','MR-S-PA',s],['MR-TTS-NoRIS','MR-TTS-PA',u],[ap,s,u]][i]
                for mode in keys:
                    style=styles0.get(mode,('#526672','7 5')if 'NoRIS'in mode else ('#175baf','9 4'))
                    z=[t for t in data if t['scheme']==mode]
                    used.update(map(id,z))
                    p.curve(xy,sorted((float(t['x']),t['value'])for t in z),*style)
            else:
                for lat,h in [(0,4),(1.25,6),(1.25,4)]+([(2.5,6),(2.5,4)]if f==11 else []):
                    z=[t for t in data if int(t['leo_db'])==20*(i%2) and t['scheme']==(ap if i<2 else u)
                          and float(t['latitude'])==lat and int(t['rows'])==h]
                    used.update(map(id,z))
                    color={0:'#007367',1.25:'#175baf',2.5:'#a94910'}[lat]
                    p.curve(xy,sorted((float(t['x']),t['value'])for t in z),color,'8 5' if lat and h==4 else 'none')
        reports.append(p.summary())
    need(len(used)==len(rows),'all cooperative points')
    if include_clock:
        reports.append(_timing_page(base/'figure-13.svg',corrected,'sphere_one',30926 if corrected else 30892))
    return reports


def spherical(root=ROOT):
    return _multisat(root/'coop/spherical',True,False)


def clock9(root=ROOT):
    base=root/'coop/clock9'
    actual=json.loads((base/'clocks.json').read_bytes())
    report=[]
    for photo,control in [('figure-13.svg','sphere_one'),('three-starts.svg','sphere_three')]:
        entries=actual['batches'][control]['layouts']
        n=sum(k['calls']for e in entries for v in e['methods'].values()for k in v['groups'])
        report.append(_timing_page(base/photo,True,control,n,True))
    return report


def _timing_page(picture,corrected,control,expected,extra=False):
    base=picture.parent
    p=Page(picture)
    if extra:
        need('RIS to user 9 dB' in p.text and ('Three phase starts' if control=='sphere_three' else 'One phase start')in p.text,
             'timing controls')
    samples=read(base/'clock-summary.csv')
    if corrected:
        need(len(samples)==72,'all three timing budgets')
        samples=_pick(samples,control=control)
    need(len(samples)==24 and sum(int(r['calls'])for r in samples)==expected,'timings')
    for r in samples:
        i=int(r['layout'])
        x=40+690*(i%2);y=181+357*(i//2)
        X=affine((math.log10(v),a)for a,b,k,v in p.values if k=='middle' and abs(b-y-63)<.2 and x<a<x+600)
        [mid]=[b-5 for a,b,k,t in p.words if t==r['scheme'] and abs(a-x-18)<.2 and y+75<b<y+320]
        for clock,off in [('wall',-5.5),('cpu',5.5)]:
            Y=mid+off
            lo,mark,hi=[X(math.log10(float(r[clock+'_'+j+'_ms'])))for j in ('min','median','max')]
            need(lo<=mark<=hi,'clock order')
            [z]=[t for t in p.doc.iter(NS+'line')if abs(float(t.get('y1'))-Y)<.01
                   and abs(float(t.get('y2'))-Y)<.01 and x<float(t.get('x1'))<x+650]
            p.measure((lo,hi),float(z.get('x1')),float(z.get('x2')))
            [(a,b)]=[(a,b)for a,b,m in p.markers if abs(b-Y)<.02 and x<a<x+650]
            p.measure((mark,Y),a,b)
    return p.summary()



def _pick(rows,**fields):
    found=[row for row in rows if all(row[k]==str(v) for k,v in fields.items())]
    need(found,fields)
    return found


def _segments(page):
    data=defaultdict(list)
    for rec in page.doc.iter(NS+'path'):
        w=float(rec.get('stroke-width','0'))
        xy=re.fullmatch(r'M([-.0-9]+) ([-.0-9]+)L([-.0-9]+) ([-.0-9]+)',rec.get('d'))
        if xy:data[w].append((styles(rec),*map(float,xy.groups())))
    return data


def _hot_cdf(fig,base,r,p,legend):
    """Check every visible jump against the empirical measure.

    ECDF paths in these two pages are intentionally quantized on a
    0.1 px grid. Allow for that grid on each axis and for rounded ticks.
    Compare the displayed staircase with the lower/upper CDF obtained by
    moving the observations left or right by that plotting uncertainty.
    """
    from bisect import bisect_left,bisect_right
    traces=[e for e in p.doc.iter(NS+'path')if 'V'in e.get('d')]
    chosen=['5']if fig==5 else ['10 dB','20 dB']
    need(len(traces)==len(chosen)*len(legend),'distribution count')
    errors=[]
    for j,label in enumerate(chosen):
        uid=5 if label=='10 dB'else 11
        path='case'if fig==5 else 'users'
        raw=json.loads((base/'transferred'/f'{path}-{uid:02}.json').read_bytes())
        left=79+565*j
        lim=left+(1018 if fig==5 else 460)
        X,Y=p.ticks(left,190,lim,476,13,4,24)
        for i,(key,style)in enumerate(legend.items()):
            data=sorted(raw['raw'][key] if fig==5 else itertools.chain.from_iterable(raw[key]))
            n=len(data)
            need(n==(1000 if fig==5 else 6000),p.source,key,n)
            table=_pick(r,method=key,panel=label)
            need(len(table)==101,'percentages')
            for percent,row in enumerate(table):
                rank=max(1,math.ceil(n*percent/100))
                need(int(row['percent'])==percent and int(row['rank'])==rank and
                     abs(float(row['rate'])-max(0,data[rank-1]))<1e-7,'empirical quantiles',row)
            vals=[X(max(0,x))for x in data]
            line=traces[6*j+i]
            need(styles(line)==style,'ECDF legend',key)
            spec=line.get('d')
            need(re.fullmatch(r'M[\d.]+ [\d.]+(?:H[\d.]+V[\d.]+)+H[\d.]+',spec),'step path')
            pts=[float(x)for x in re.findall(r'[0-9.]+',spec)]
            need(pts[:2]==[left,476.] and pts[-2:]==[190.,lim],'ECDF limits')
            # Check both edges of every plateau against empirical ranks.
            a,b=left,476.
            for x,y in list(zip(pts[2:-1:2],pts[3:-1:2],strict=True))+[(lim,190.)]:
                need(a<=x<=lim and 190<=y<=b,'monotone distribution')
                below=bisect_left(vals,x-.064)/n
                above=bisect_right(vals,a+.064)/n
                gap=max(0.,b-Y(below),Y(above)-b)
                need(gap<.066,p.source,key,x,b,gap)
                errors.append(gap);p.checked+=1
                a,b=x,y
    return max(errors)



def pitch(root=ROOT):
    base=root/'hotspot'/'pitch'
    p=Page(base/'pitch.svg')
    first=read(base/'pitch.csv')
    choices=read(base/'rates.csv')
    need('ratio of mean powers'in p.text and 'Hotspot muted in A'in p.text,'pitch headings')
    xy=p.ticks(86,152,1090,363,14,4,48)
    need([int(x['mm'])for x in first]==list(range(100,1001,25)),'sampled pitches')
    dots=[(a,b,h) for a,b,h in p.dots if 148<=b<=368]
    for (x,y,q),row in zip(dots,first,strict=True):
        lo=10*math.log10(float(row['lower']))
        need(abs(float(row['lower_db'])-lo)<1.e-8 and lo<=float(row['upper_db'])<lo+1.e-6,'limits')
        admit=lo>3.
        color='#006f60' if admit else '#b3482a'
        need(int(row['admit'])==int(admit) and styles(q)[0]==color and
             q.get('fill')==(color if admit else 'white'),'protection coding')
        p.measure((xy[0](row['mm']),xy[1](lo)),x,y)
    seg=_segments(p)
    target=[e for e in seg[1.6]if e[0]==('#112f45','6 4')]
    need(len(target)==1,'3 dB threshold')
    p.measure((xy[0](100)-5,xy[1](3)),*target[0][1:3])
    p.measure((xy[0](1000)+5,xy[1](3)),*target[0][3:])
    intervals=read(base/'intervals.csv')
    colours={'yes':'#006f60','no':'#b3482a','unknown':'#112f45'}
    for (style,x,y,u,v),r in zip(seg[10],intervals,strict=True):
        need(style[0]==colours[r['status']],'interval colour')
        p.measure((xy[0](r['left_mm']),384),x,y)
        p.measure((xy[0](r['right_mm']),384),u,v)
    marks=[x for x in intervals if x['status']=='unknown']
    black=[v for v in seg[1.2]if v[0][0]=='#112f45']
    for (_,x,y,u,v),row in zip(black,marks,strict=True):
        a=xy[0]((float(row['left_mm'])+float(row['right_mm']))/2.)
        p.measure((a,377),x,y);p.measure((a,391),u,v)
    ticks=affine((value,x)for x,y,anchor,value in p.values if y==688)
    dots=[(x,y,styles(q)[0])for x,y,q in p.dots if 507<=y<=665]
    need(len(dots)==2*len(choices) and len(choices)==6,'service choices')
    segments=[t for t in seg[2]if t[0][0]=='#315995']
    need(len(segments)==len(choices),'uncertainty bars')
    for k,r in enumerate(choices):
        y=521+26*k
        need((43.,float(551+78*(k//3)),'start',r['mm']+' mm')in p.words,'pitch')
        label={'NoRIS':'Direct','TwoStage':'Two-stage','AO':'Alternating'}[r['method']]
        need((308.,float(y+4),'end',label)in p.words,'compared service')
        (a,b,s),(c,d,t)=dots[2*k:2*k+2]
        need(s=='#112f45' and t=='#315995','sample and moment keys')
        p.measure((ticks(r['moment_rate']),y),a,b)
        p.measure((ticks(r['mean_rate']),y),c,d)
        _,lo,z,hi,w=segments[k]
        offset=1.96*float(r['rate_se'])
        p.measure((ticks(float(r['mean_rate'])-offset),y),lo,z)
        p.measure((ticks(float(r['mean_rate'])+offset),y),hi,w)
        need((1068.,float(y+4),'middle',format(float(r['mean_rate']),'.4f'))in p.words,'printed mean')
    return [p.summary()]


def fairness(root=ROOT):
    base=root/'hotspot'/'fairness'
    p=Page(base/'balance.svg')
    need('per-slot ratio of mean powers'in p.text and 'minimum after averaging'in p.text,'statistical labels')
    rows=read(base/'summary.csv')
    lines=_segments(p)[5]
    need(len(p.dots)==len(lines)==2*len(rows)==18,'policy counts')
    for j,(left,field)in enumerate([(302,'worst_average'),(737,'mean')]):
        X=affine((v,x)for x,y,a,v in p.values if left<=x<=left+302 and y==151)
        for i,row in enumerate(rows):
            y=183+42*i+16*(i>=2)+16*(i>=5)
            color='#b3482a'if i<2 else '#315995'if i<5 else '#006f60'
            need((36.,y+5,'start',row['policy'])in p.words,'policy')
            v=float(row[field]);k=2*i+j
            (s,a,b,c,d),(u,w,n)=lines[k],p.dots[k]
            need(s[0]==styles(n)[0]==color,'service group')
            p.measure((X(0),y),a,b)
            p.measure((X(v),y),c,d)
            p.measure((X(v),y),u,w)
            need((left+373,y+5,'end',format(v,'.4f'))in p.words,'service value')
    return [p.summary()]


def hotspot(root=ROOT):
    base=root/'hotspot'
    folder=base/'figures'
    report=[]
    legend={'Direct':('#315995','8 4'),'Random':('#956700','2 3'),'AO20':('#67448c','8 3 2 3'),
            'Trust':('#b3482a','none'),'Alternating':('#006f60','none'),'Joint':('#112f45','4 3')}
    stat={'NoRIS':'Direct','TwoStage':'Trust','AO':'Alternating'}
    pairs=read(folder/'instant-pairs.csv')
    for fig in range(2,11):
        p=Page(folder/f'fig{fig:02}.svg')
        r=read(folder/f'fig{fig:02}.csv')
        lines=_segments(p)
        pos=defaultdict(int)
        def segment(width,style,x,y,u,v):
            c,x1,y1,x2,y2=lines[width][pos[width]]
            pos[width]+=1
            need(c==style,p.source,style,c)
            p.measure((x,y),x1,y1)
            p.measure((u,v),x2,y2)
        def ticks(x,y,w,h):
            return p.ticks(x,y,x+w,y+h,13,4,24)
        def trace(xy,style,pts,width=2.45,shift=0):
            last=None
            for z in pts:
                x,y=xy[0](z[0])+shift,xy[1](z[1])
                if last is not None:segment(width,style,*last,x,y)
                last=x,y
                if len(z)>2:
                    col=(style[0],'none')
                    segment(1.5,col,x,xy[1](z[2]),x,xy[1](z[3]))
        meta={}
        if fig==2:
            for j in (0,1):
                xy=ticks(78+566*j,190,459,285)
                for method in ['Direct','Random','Alternating','Joint'][2*j:]:
                    v=_pick(r,method=method)[20*j:]
                    need([int(a['step'])for a in v]==list(range(20*j,121)),'trace steps')
                    trace(xy,legend[method],[(a['step'],a['mean'])for a in v])
        elif fig==3:
            for j,key in enumerate(('Trust','Alternating')):
                xy=ticks(76+565*j,193,461,290)
                for i,(code,method)in enumerate(zip(('total','phase','elapsed'),('Alternating','Trust','Direct'),strict=True)):
                    v=_pick(r,method=key,component=code)
                    trace(xy,(legend[method][0],'none'),
                          [(a['users'],a['mean'],a['minimum'],a['maximum'])for a in v],2.2,(i-1)*6)
        elif fig in (4,8,9):
            for j,name in enumerate({4:['4a','4b'],8:['8a','8b'],9:['9']}[fig]):
                start=78+565*j;w=459 if fig!=9 else 1020
                def intervals(rows,what='mean'):
                    for z in rows:
                        m=float(z[what]);u=1.96*float(z['se'])
                        yield float(z['x'])/(1000 if fig==9 else 1),m,m+u,m-u
                xy=ticks(start,187,w,253)
                for key in legend:
                    trace(xy,legend[key],intervals(_pick(r,method=key,panel=name)))
                xy=ticks(start,629,w,206)
                for key,method,ref,dx in [('Alternating','Alternating','Trust',-4),
                                           ('AO20','Alternating','AO20',0),('Joint','Joint','Alternating',4)]:
                    v=_pick(pairs,method=method,base=ref,panel=name)
                    trace(xy,legend[key],intervals(v,'change'),shift=dx)
        elif fig in (5,7):
            meta['max_ecdf_plateau_error_px']=round(_hot_cdf(fig,base,r,p,legend),6)
        elif fig==6:
            for j,name in enumerate(('mean','silent_share')):
                X,Y=ticks(76+565*j,190,462,287)
                for i,key in enumerate(legend):
                    for v in _pick(r,method=key):
                        x=X(v['user'])+(i-2.5)*10
                        m=float(v[name])
                        segment(8.7,(legend[key][0],'none'),x,Y(0),x,Y(m))
                        if not j:
                            t=1.96*float(v['se'])
                            segment(1.5,('#112f45','none'),x,Y(m-t),x,Y(m+t))
        else:
            need(len(r)==108,'settings and strategies')
            for j,db in enumerate((0,10,20)):
                start=72+369*j
                c=_pick(r,profile='common',rician_db=db)
                v=_pick(c,method='AO')
                xy=ticks(start,188,287,161)
                trace(xy,('#112f45','none'),[(a['users'],10*math.log10(float(a['upper'])))for a in v])
                for key,h in [('mc',534),('moment',848)]:
                    xy=ticks(start,h,287,173)
                    for k,m in stat.items():
                        data=[]
                        for z in _pick(c,method=k):
                            a=float(z[key]);u=1.96*float(z['se'])
                            data.append((z['users'],a)+( (a+u,a-u)if key=='mc'else () ))
                        trace(xy,legend[m],data)
            shown=_pick(r,profile='requested',feasible='True')
            need(len(shown)==3 and all(a['rician_db']=='20'and a['users']=='6' for a in shown),'requested')
            for a in shown:
                z=f"Mean rate {float(a['mc']):.3f} ± {1.96*float(a['se']):.3f} bit/s/Hz"
                need(z in p.text,'printed rates',z)
        for w in (1.5,2.2,2.45,8.7):
            need(len(lines[w])==pos[w],p.source,'unexpected marks',w,len(lines[w]),pos[w])
        report.append(p.summary(meta))
    return report



def _rgb(stops,frac):
    scaled=max(0.,min(1.,frac))*(len(stops)-1)
    lo=min(len(stops)-2,int(scaled))
    val=lambda j:bytes.fromhex(stops[j].lstrip('#'))
    return '#'+bytes(round(x+(y-x)*(scaled-lo))for x,y in zip(val(lo),val(lo+1),strict=True)).hex()


def _rectangles(page):
    return [(float(a.get('x')),float(a.get('y')),float(a.get('width')),float(a.get('height')),a.get('fill'))
             for a in page.doc.iter(NS+'rect')if 'x'in a.attrib and '%' not in a.get('width')]


def _rect_at(registry,x,y):
    row=registry.pop((round(x,1),round(y,1)),None)
    need(row is not None,'rectangle',x,y)
    return row


def _heat9(p,r):
    rects=_rectangles(p)
    palette=('#edf7f7','#b8dedc','#53aca7','#127676','#083f4d')
    end=math.ceil(10*max(float(a['ratio'])for a in r))/10
    need(f'{end:.2f}×' in p.text and '1.00×' in p.text,'colour range')
    bars=[v for v in rects if v[1]==103.]
    need(len(bars)==300,'colour bar')
    for i,t in enumerate(bars):
        need(t[4]==_rgb(palette,i/299),'palette',i)
    rects=[t for t in rects if t[1]>160]
    pool={(int(x*10+.5),int(y*10+.5)):(x,y,w,h,c)for x,y,w,h,c in rects}
    need(len(rects)==len(pool),'distinct cells')
    def seek(x,y):
        values=[pool.pop((a,b))for a in range(round(10*x)-1,round(10*x)+2)
                for b in range(round(10*y)-1,round(10*y)+2)if (a,b)in pool]
        need(len(values)==1,'unique cell',x,y)
        a,b,w,h,color=values[0]
        p.measure((x,y),a,b)
        return w,h,color
    for j,k in enumerate((8,16,32)):
        for i,d in enumerate((6,8,10)):
            left=77+496*i;top=214+479*j
            a=[(n,x)for x,y,u,n in p.values if u=='middle' and y==top-10 and left<=x<=left+386]
            b=[(n,y-4)for x,y,u,n in p.values if x==left-16 and top<=y-4<=top+386]
            need(len(a)==len(b)==d,'heat ticks')
            X,Y=affine(a),affine(b,-1)
            side=386/d
            caption=f'{d} × {d} fixed aperture / {k} users'
            need(any(x==left and y==top-37 and ' '.join(text.split())==caption for x,y,a,text in p.words),'heat caption')
            for row in _pick(r,K=k,m_rows=d):
                x,y=X(row['n_cols']),Y(row['n_rows'])
                v=float(row['ratio'])
                w,h,actual=seek(x-side/2,y-side/2)
                need(abs(w-side+.9)<.01 and w==h and actual==_rgb(palette,(v-1)/(end-1)),'heat fill',k,d,x,y)
                digits=[t for a,b,anchor,t in p.words if abs(a-x+.2)<EPS and abs(b-y-4.5)<EPS]
                need(digits==[f'{v:.2f}'],'heat figure',digits)
                if row['both_above_bound']=='True':
                    a,b,col=seek(x-side/2+2,y-side/2+2)
                    need(a==b==5 and col in ('white','#000000'),'bound marker')
    need(not pool,'unexpected rectangles')


def _segments_compare(p,actual,expected):
    items=list(expected)
    need(len(actual)==len(items),'trace lengths',len(actual),len(items))
    for (c,x,y,x1,y1),(style,a,b,u,v)in zip(actual,items,strict=True):
        need(c==style,'style',c,style)
        p.measure((a,b),x,y)
        p.measure((u,v),x1,y1)


def _broken(xy,style,pairs):
    pts=[(xy[0](x),xy[1](y))for x,y in pairs]
    for a,b in zip(pts,pts[1:]):
        yield (style,*a,*b)


def _point_series(p,lines,seq,count):
    # Each panel alternates filled markers/solid paths with hollow
    # markers/dashed paths. Legend samples have their own coordinates.
    need(len(lines[2.6])>=count and all(q[2]==q[4] and q[2]in (110,111)
                                        for q in lines[2.6][:count]),'legend strokes')
    for width,dash,skip in [(2.6,'none',count),(1.7,'6 4',0)]:
        _segments_compare(p,lines[width][skip:],[q for q in seq if q[0][1]==dash])
    dots=[]
    style=None
    for item in seq:
        s,a,b,x,y=item
        if s!=style:dots.append((s,a,b))
        dots.append((s,x,y))
        style=s
    need(len(p.dots)==count+len(dots),'series markers')
    for (x,y,node),((c,dash),a,b)in zip(p.dots[count:],dots,strict=True):
        expected=c if dash=='none'else 'white'
        need(node.get('stroke').lower()==c and node.get('fill').lower()==expected,'marker legend')
        p.measure((a,b),x,y)


def comm(root=ROOT):
    folder=root/'mis'/'figures'
    colors=['#006f60','#b3482a','#315995','#67448c','#112f45']
    report=[]
    for n,alt in [(i,False)for i in range(7,12)]+[(7,True)]:
        stem=f'comm-{n:02}'+('-axis'if alt else '')
        p=Page(folder/(stem+'.svg'))
        rows=read(folder/(stem+'.csv'))
        lines=_segments(p)
        if n<9:
            X,Y=p.ticks(92,190,1110,495,13,4,24)
            count=2 if n==7 else 4
            need(len(rows)==721,'angular sampling')
            r,c=(1,2)if alt else ((2,1)if n==7 else (2,2))
            need(f'{r} × {c} surface'in p.text and all(t['case']==f'{r}x{c}-1x1-4'and
                  float(t['m_rows'])==r and float(t['m_cols'])==c for t in rows),'pattern aperture')
            tags=re.findall(r'Offset \((\d+), (\d+)\)',p.text)
            need(tags==[(str(a),str(b))for a in range(r)for b in range(c)],'physical offsets')
            if n==7:
                # Evaluate the two-centre solution on the whole azimuth grid
                # from the four stated directions, without using the saved phases.
                def w(az):
                    return math.pi/math.sqrt(2.)*(math.cos if alt else math.sin)(math.radians(az))
                mids=(w(20)+w(60))/2
                centres=[w(60),w(20)]if alt else [mids,-mids]
                for j,v in enumerate(rows):
                    phi=w((j-360)/4)
                    def power(target):return .02*(1+math.cos(phi-target))
                    actual=sorted(float(v[k])for k in ('position_1','position_2'))
                    want=sorted(map(power,centres))
                    need(float(v['azimuth_deg'])==(j-360)/4 and
                         max(abs(a-b)for a,b in zip(actual,want))<1e-8 and
                         abs(float(v['static'])-power(mids if alt else 0))<1e-8 and
                         abs(float(v['maximum'])-want[1])<1e-8,'four-user phase envelope')
            for i in range(count+1):
                key=f'position_{i+1}'if i<count else 'static'
                p.curve((X,Y),[(t['azimuth_deg'],t[key])for t in rows],
                        colors[i]if i<count else colors[-1],'none'if i<count else '7 5')
            rings=[(x,y) for x,y,e in p.dots if float(e.get('r'))==6.]
            for (x,y),v in zip(rings,_pick(rows,target=True),strict=True):
                need(float(v['azimuth_deg'])in (-60,-20,20,60),'exact target')
                p.measure((X(v['azimuth_deg']),Y(v['maximum'])),x,y)
        elif n==9:
            _heat9(p,rows)
        elif n==10:
            controls=[];series=[]
            for j,k in enumerate((8,16,32)):
                for i,d in enumerate((8,10,12)):
                    x=76+406*i;y=194+316*j
                    X,Y=p.ticks(x,y,x+320,y+193,13,4,24)
                    data=_pick(rows,elements=d*d,K=k)
                    for key,color,dash in [('square_control',colors[2],'7 5'),('square_ceiling',colors[-1],'4 3')]:
                        values=set(t[key]for t in data)
                        need(len(values)==1,key)
                        q=Y(values.pop())
                        controls.append(((color,dash),X(0),q,X(d*d/2),q))
                    for s in (1,2):
                        pts=[(v['mobile'],v['linear_snr'])for v in _pick(data,split=s)]
                        series.extend(_broken((X,Y),(colors[s-1],'none'if s==1 else '6 4'),pts))
            _segments_compare(p,lines[1.8],controls)
            _point_series(p,lines,series,2)
        else:
            bars=[];seq=[]
            for j,h in enumerate((1,8)):
                x=79+j*568
                X,Y=p.ticks(x,191,x+462,562,13,4,24)
                bars.append((('#456171','6 4'),X(2),Y(40.96),X(16),Y(40.96)))
                for i,m in enumerate((36,16,4,4)):
                    a=_pick(rows,m_rows=h,mobile=m)
                    if i==3:
                        need(all(len({q['stationary']for q in _pick(rows,m_rows=h,K=k)})==1
                                 for k in range(2,17,2)),'common fixed design')
                    pts=[(v['K'],v['stationary'if i==3 else 'linear_snr'])for v in a]
                    seq.extend(_broken((X,Y),(colors[i if i!=3 else 4],'none'if i%2==0 else '6 4'),pts))
            _segments_compare(p,lines[1.5],bars)
            _point_series(p,lines,seq,4)
        report.append(p.summary())
    return report



def _field(root,fig,law,rows,*,gain=False):
    """Evaluate direct 2-D trigonometric polynomials without the production steering code."""
    import numpy as np
    if fig==2:
        def chirp(d,sign):
            h=np.exp(sign*1j*np.pi/12*np.arange(d)**2)
            return h[:,None]*h[None,:]
        a=chirp(20,-1);b=chirp(16,1)
    elif fig==3:
        uid=int(rows[0]['trial'])
        tag='single'if law=='single_PRI'else law
        if 'step' in rows[0]:
            groups=(r for f in (root/'ensemble').glob('batch-*.json')for r in json.loads(f.read_bytes()))
            [winner]=[r for r in groups if r['law']==tag and r['winner']==uid]
            z=np.exp(1j*np.array(winner['phases']))
        else:
            winner=json.loads((root/'allstarts/champions.json').read_bytes())[tag]
            need(winner['trial']==uid,'wrong winning design')
            z=np.exp(1j*np.array(winner['x']))
        a=z[:400].reshape(20,20);b=z[400:].reshape(16,16)
    else:
        file=root/'sector.json'
        if 'design'in rows[0]:
            key=rows[0]['design']
            need(re.fullmatch('floor851_[a-zA-Z0-9_]+',key)and all(r['design']==key for r in rows),'target model')
            file=root/'peaks'/(key.replace('_','-')+'.json')
        z=json.loads(file.read_bytes())
        def complex_matrix(key,d):
            q=np.array(z[key]).reshape(d,d,2)
            return q[:,:,0]+1j*q[:,:,1]
        a=complex_matrix('phi',20);b=complex_matrix('theta',16)
    phases=[]
    for r in rows:
        i,j=int(r['row']),int(r['column'])
        need(5*i+j==int(r['slot']) and 0<=i<=4 and 0<=j<=4,'slide')
        q=a.copy()
        q[i:i+16,j:j+16]*=b
        phases.append(q)
    eta=10**(-7.388) if law=='single_PRI' else .04**2*.0016**2/.001
    def scan(az,pol):
        az=np.radians(az);pol=np.radians(pol)
        multiplier=np.outer(np.sin(pol),np.arange(20)*(2j*math.pi/3))
        x=np.exp(multiplier*np.cos(az)[:,None])
        y=np.exp(multiplier*np.sin(az)[:,None])
        return eta*np.stack([abs(((x@w)*y).sum(axis=1))**4 for w in phases])
    az=np.tile([0.,45.,90.],3)
    pol=np.repeat([30.,50.,70.],3)
    exact=scan(az,pol)
    if fig==4 and not gain:
        az=np.linspace(0.,90.,60)
        el=np.linspace(30.,70.,60)
    else:
        az=np.arange(-180.,181.)
        el=np.arange(91.)
    fields=scan(np.tile(az,len(el)),np.repeat(el,len(az)))
    if gain:
        # The square root removes the return trip. Numeric labels still
        # use the two-way model, evaluated only at the nine targets.
        power=np.sqrt(fields/eta)
        peak=power.max(axis=1)
        target=np.sqrt(exact.diagonal()/eta)
        sinr=10*np.log10(exact.diagonal()/(1+np.sum(exact*(1-np.eye(9)),axis=1)))
        for j,r in enumerate(rows):
            loc=int(r['peak_polar'])*361+int(r['peak_azimuth'])+180
            need(int(r['grid_samples'])==91*361 and 0<=loc<91*361 and
                 max(abs(power[j,loc]-peak[j]),abs(peak[j]-float(r['peak_power'])),
                     abs(sinr[j]-float(r['sinr_dB'])),abs(target[j]-float(r['target_power'])),
                     abs(10*math.log10(target[j]/peak[j])-float(r['relative_gain_dB'])))<2.e-7,
                 'sampled gain and target normalization')
        return 10*np.log10(np.maximum(power/peak[:,None],1.e-30)).reshape(9,91,361)[:,::-1]
    if fig==4:
        norm=exact.diagonal()
        need(max(abs(norm-np.array([float(t['signal'])for t in rows])))<1.e-7,'target peak')
    else:
        norm=1+np.sum(exact*(1-np.eye(9)),axis=1)
        snr=10*np.log10(exact.diagonal()/norm)
        need(max(abs(snr-np.array([float(t['sinr_dB'])for t in rows])))<1.e-7,'target SINR')
    f=10*np.log10(np.maximum(fields/norm[:,None],1.e-30))
    return f.reshape(9,len(el),len(az))[:,::-1]


def _map(p,r,base,fig,law,*,gain=False):
    import numpy as np
    palette=['#132841','#205477','#187d83','#49a58d','#9ec878','#efd378','#f79350','#c44033']
    if gain:
        edges=[-24.,-20.,-16.,-12.,-8.,-4.,-2.]
        cmap={c:i for i,c in enumerate(palette)}
        bars=_rectangles(p)[:8]
        need(len(bars)==8 and all(cmap.get(t[4])==i for i,t in enumerate(bars)),'gain palette')
        for i,(x,y,w,h,c)in enumerate(bars):
            p.measure((401+i*59,99),x,y)
            if i:
                need(any(t==edges[i-1]and abs(x-u)<.02 and v==134. for u,v,k,t in p.values),'gain axis')
        return _decode(p,r,_field(base,fig,law,r,gain=True),fig,cmap,edges,gain=True)
    cmap={_rgb(palette,i/15):i for i in range(16)}
    bars=_rectangles(p)[:16]
    need(len(bars)==len(cmap)==16 and all(cmap.get(t[4])==i for i,t in enumerate(bars)),'map palette')
    Xbar=affine([(v,x) for x,y,k,v in p.values if k=='middle'and y==133.])
    bottom=-48 if fig==4 else -35
    delta=4 if fig==4 else 6
    for i,(x,y,w,h,c)in enumerate(bars):
        p.measure((Xbar(bottom+i*delta),99),x,y)
    edges=[bottom+i*delta for i in range(1,16)]
    return _decode(p,r,_field(base,fig,law,r),fig,cmap,edges)


def _decode(p,r,fields,fig,cmap,edges,*,gain=False):
    import numpy as np
    tiles=[g for g in p.doc.iter(NS+'g')if 'scale('in g.get('transform','')]
    need(len(tiles)==len(p.dots)==len(r)==9,'nine views')
    count=0
    for j,(tile,z,row,dot)in enumerate(zip(tiles,fields,r,p.dots,strict=True)):
        h,w=z.shape
        x,y,sx,sy=map(float,re.findall(r'[-+]?\d+(?:\.\d+)?',tile.get('transform')))
        left=52+401*(j%3)
        top=184+213*(j//3)
        p.measure((left,top),x,y-sy/2)
        p.measure((354,137),w*sx,h*sy)
        if gain and fig==4:
            expected=f"PSLR  {float(row['grid60_no_epsilon_dB']):.2f} dB"
        else:
            label='grid60_dB' if fig==4 else 'sinr_dB'
            expected=('SINR  'if gain else '')+f"{float(row[label]):.2f} dB"
        need(any(a==left+354 and b==top-15 and t==expected for a,b,_,t in p.words),'target text',j,expected)
        X,Y=p.ticks(left,top,left+354,top+137,11,4,20)
        p.measure((X(row['azimuth']),Y(row['polar'])),dot[0],dot[1])
        azmin,azmax,elow,ehigh=(0,90,30,70)if fig==4 and not gain else (-180,180,0,90)
        p.measure((X(azmin),Y(ehigh)),x+sx/2,y)
        p.measure((X(azmax),Y(elow)),x+sx*(w-.5),y+sy*(h-1))
        color=np.full((h,w),-1,dtype=int)
        paths=list(tile.iter(NS+'path'))
        if gain:
            first=paths.pop(0)
            need(first.get('d')=='M0 -.5h361v91H0Z' and first.get('fill')in cmap,'background')
        for path in paths:
            need(path.get('stroke')in cmap,'tile palette')
            value=cmap[path.get('stroke')]
            d=path.get('d')
            need(re.fullmatch(r'(?:M\d+ \d+h\d+)+',d),'plate syntax')
            for a,b,n in re.findall(r'M(\d+) (\d+)h(\d+)',d):
                u,v,k=map(int,(a,b,n))
                need(u+k<=w and v<h and color[v,u:u+k].max()<0,'non-overlap')
                color[v,u:u+k]=value
        if gain:color[color<0]=cmap[first.get('fill')]
        need(color.min()>=0,'entire plate')
        # Each displayed cell must represent its true bin, including
        # saturation at either edge and the 1e-7 dB source rounding.
        lo=np.r_[-np.inf,edges][color]
        hi=np.r_[edges,np.inf][color]
        need((z>=lo-1e-7).all() and (z<=hi+1e-7).all(),
             'physical colour decoding',fig,j)
        count+=z.size
    return count



def _sweeps(p,r,n,colors):
    reference=n in (8,10,14)
    if reference:colors=[*colors,'#112f45']
    group=n-1 if n in (8,10,12,14)else n
    coordinate={7:'power_dBm',9:'m',11:'m',13:'azimuths',15:'power_dBm',16:'targets'}[group]
    store=defaultdict(list)
    for a in r:
        x=float(a[coordinate])
        v=float(a['value_dB'])
        key=a['scale']
        need(int(a['figure'])==n and key in ('archive','single_PRI'),'sensing identity')
        physical='geometric_dB' if reference else 'optimized_dB'
        need(a['design']==('geometric' if reference else 'optimized')
             and abs(v-float(a[physical]))<1.e-8,'sensing method',n,x)
        if n>=15:
            store[key,0].append((x,v,None,False))
            for i,tech in enumerate(('continuous','2bit','1bit'),1):
                ref=float(a[f'ris_{tech}_best_dB'])
                store[key,i].append((x,ref,v-ref,False))
        else:
            y=int(a['n'])
            i={7:y-6,9:int(a['m'])-y-1,11:y-(8 if n==11 else 5)}.get(group)
            if group==13:
                i=[(17,2),(16,2),(15,2),(16,3)].index((y,int(a['polar'])))
            cross=int(a['slots'])==1
            u=None if cross else float(a['reassigned_dB'if reference else 'optimized_dB'])-float(a['geometric_dB'])
            if reference:
                show=(n==8 and y==6 or n==10 and int(a['m'])-y==4 or
                      n==14 and (y,int(a['polar']))==(16,3))
                need(bool(a['reference_dB'])==show,'reference group',n,x)
                if show:
                    b=float(a['reference_dB'])
                    need(abs(b-float(a['optimized_dB']))<1.e-8,'reference method',n,x)
                    store[key,4].append((x,b,None,False))
            store[key,i].append((x,v,u,cross))
    if reference:
        need(all(len(store[k,4])=={8:6,10:5,14:6}[n] for k in ('archive','single_PRI')),
             'reference count')
    markers=[];segments=[];special=[];dashed=[]
    for j in (0,1):
        for i,key in enumerate(('single_PRI','archive')):
            start=82+572*i;top=184+350*j
            X,Y=p.ticks(start,top,start+466,top+218,13,4,24)
            for b,c in enumerate(colors):
                style=(c,'6 4' if b==4 else 'none')
                last=None
                for r in sorted(store[key,b]):
                    x,y=r[0],r[j+1]
                    if r[-1] and j==0:
                        u,v=X(x),Y(y)
                        special.extend([(style,u-4,v-4,u+4,v+4),(style,u-4,v+4,u+4,v-4)])
                        last=None
                        continue
                    if y is None:continue
                    a,t=X(x),Y(y)
                    markers.append((c,a,t))
                    if last:(dashed if b==4 else segments).append((style,*last,a,t))
                    last=a,t
    path=_segments(p)
    _segments_compare(p,path[2.6],segments)
    _segments_compare(p,[s for s in path[1.7]if s[2]>145],dashed)
    _segments_compare(p,[s for s in path[2.5]if s[2]>145],special)
    for (c,x,y),(u,v,z)in zip(markers,[item for item in p.dots if item[1]>145],strict=True):
        need(styles(z)[0]==c,'marker colour',n)
        p.measure((x,y),u,v)


def gain_charts(root=ROOT,figures=(2,3,4)):
    base=root/'mis';folder=base/'figures';report=[]
    for n in figures:
        data=read(folder/f'echo-{n:02}-gain.csv')
        plotted=read(folder/f'echo-{n:02}.csv')
        for suffix in (('','-recovered')if n in (2,3)else ('',)):
            p=Page(folder/f'echo-{n:02}-gain{suffix}.svg')
            law='archive' if suffix else 'single_PRI'
            rows=_pick(data,scale=law)
            ref=plotted if n==4 else _pick(plotted,scale=law)
            need(len(rows)==len(ref)==9,'paired states')
            for j,(a,b) in enumerate(zip(rows,ref,strict=True)):
                need(int(a['target'])==j and int(a['slot'])==int(b['slot']) and
                     int(a['azimuth'])==45*(j%3) and int(a['polar'])==30+20*(j//3),
                     'same gain and echo direction')
                a.update(row=b['row'],column=b['column'])
                if n==4:
                    need(a['design']==b['design'] and
                         abs(float(a['grid60_regularized_dB'])-float(b['grid60_dB']))<1.e-7 and
                         abs(float(a['grid60_no_epsilon_dB'])-float(b['grid60_dB']))<1.e-6,
                         'gain map refers to same two-way grid')
                elif n==3:need(a['trial']==b['trial'],'same trial')
            count=_map(p,rows,base,n,law,gain=True)
            report.append(p.summary(dict(physical_map_cells=count)))
    return report


def linear_charts(root=ROOT,kinds=('linear','replayed')):
    folder=root/'mis'/'figures';report=[]
    for kind in kinds:
        series=('Python','MATLAB') if kind=='linear'else ('Single PRI','Recovered')
        for n in (5,6):
            stem=f'echo-{n:02}-{kind}'
            data=read(folder/(stem+'.csv'))
            p=Page(folder/(stem+'.svg'))
            need(len(data)==120,'thirty steps and four linear series')
            lines=[];dots=[]
            for i,s in enumerate(series):
                for j,g in enumerate(('mean','selected')):
                    rows=_pick(data,series=s,group=g)
                    need([int(v['outer'])for v in rows]==list(range(1,31)) and
                         all(int(v['count'])==(1 if j else 6000)for v in rows),'linear series selection')
                    if j:need(len({r['trial']for r in rows})==1,'single selected trial')
                    samples=[]
                    for v in rows:
                        y=float(v['value'])if n==5 else math.log10(max(1.e-12,float(v['value'])))
                        need(abs(y-float(v['display']))<1.e-8,'linear residual scale')
                        samples.append((v['outer'],y))
                    x,y=91+570*j,190+314*i
                    xy=p.ticks(x,y,x+453,y+182,13,4,24)
                    color='#b3482a'if j else '#006f60'
                    lines.extend(_broken(xy,(color,'none'),samples))
                    dots.extend((color,xy[0](u),xy[1](v))for u,v in samples)
            _segments_compare(p,_segments(p)[2.6],lines)
            for (c,u,v),(x,y,z)in zip(dots,p.dots[2:],strict=True):
                need(z.get('fill')==c==z.get('stroke'),'series colour')
                p.measure((u,v),x,y)
            report.append(p.summary())
    return report


def offset(root=ROOT):
    d=root/'mis/sensing-theory'
    p=Page(d/'offset-profile.svg')
    tab=read(d/'phase-offset.csv')
    profile=read(d/'offset-profile.csv')
    need(len(tab)==592 and len(profile)==722,'phase counts')
    need(len(p.dots)==3 and 'Medians' in p.text,'markers')
    for i,law in enumerate(('single_PRI','archive')):
        values=_pick(profile,law=law)
        top=184+283*i
        xy=p.ticks(81,top,507,top+178,13,4,24)
        need([int(r['degree'])for r in values]==list(range(361)),'phase degree order')
        p.curve(xy,[(r['degree'],r['geometric_dB'])for r in values],'#006f60','none')
        z,=_pick(tab,law=law,index='0',choice='round')
        a,b,q=p.dots[i+1]
        need(q.get('stroke')=='#b3482a','choice indicator')
        p.measure((xy[0](math.degrees(float(z['phase_rad']))),xy[1](z['achieved_dB'])),a,b)
        xy=p.ticks(656,top,1114,top+178,13,4,24)
        for method,color,dash in [('round','#006f60','none'),('scan','#315995','7 5')]:
            cases=_pick(tab,law=law,source='revised',choice=method)
            need(len(cases)==90,'finite chirps')
            gains=sorted(float(o['achieved_dB'])-float(o['start_dB'])for o in cases)
            p.curve(xy,enumerate(gains,1),color,dash)
    return [p.summary()]


def sense(root=ROOT):
    base=root/'mis';folder=base/'figures'
    report=[]
    colors=['#006f60','#b3482a','#315995','#67448c']
    for n in range(2,17):
        data=read(folder/f'echo-{n:02}.csv')
        for suffix in (('','-recovered')if n in (2,3)else ('',)):
            p=Page(folder/f'echo-{n:02}{suffix}.svg')
            meta={}
            if n<5:
                law='archive'if suffix else 'single_PRI'
                a=data if n==4 else _pick(data,scale=law)
                meta['physical_map_cells']=_map(p,a,base,n,law)
            elif n<=6:
                for j,kind in enumerate(('history','mean')):
                    for i,law in enumerate(('single_PRI','archive')):
                        a=_pick(data,scale=law,group=kind)
                        need([int(v['outer'])for v in a]==list(range(1,31)),'outer sweeps')
                        x,y=83+574*i,185+318*j
                        xy=p.ticks(x,y,x+462,y+190,13,4,24)
                        fields=(('minimum_dB','best_dB','epigraph_dB')if n==5 else
                                ('violation','multiplier_change','gradient'))
                        for k,field in enumerate(fields):
                            def scale(a):
                                return float(a)if n==5 else math.log10(max(float(a),1.e-12))
                            p.curve(xy,[(v['outer'],scale(v[field]))for v in a],
                                    colors[k],'7 5'if (n,k)==(5,1)else 'none')
            else:
                _sweeps(p,data,n,colors)
            report.append(p.summary(meta))
    return report


def menu_cost(root=ROOT):
    base=root/'hotspot/fairness/switches'
    p=Page(base/'cost.svg')
    rows=read(base/'configs.csv')
    spans=read(base/'intervals.csv')
    lines=_segments(p)
    need(len(rows)==9 and len(p.dots)==10 and len(lines[3.2])==8,'number of budgets')
    need(len(spans)==len(lines[4.5])==5 and len(lines[28])==4,'pieces of cost envelope')
    X,Y=p.ticks(90,174,522,434,10,5,25)
    Z,W=p.ticks(660,174,1120,434,10,5,25)
    samples=[(X(i),Y(r['lower'])) for i,r in enumerate(rows,1)]
    for j,(x,y)in enumerate(samples):
        need(int(rows[j]['limit'])==j+1,'order of budgets')
        p.measure((x,y),*p.dots[j][:2])
        if j:
            _,x0,y0,x1,y1=lines[3.2][j-1]
            p.measure(samples[j-1],x0,y0)
            p.measure((x,y),x1,y1)
        if j<6:need(format(float(rows[j]['lower']),'.4f') in p.text,'budget label')
    def value(j,t,k):
        return float(rows[j-1][k])*max(0.,1.-(j if j>1 else 0)*t)
    detail=[(float(s[:-1])*.01,x,y,s)for x,y,a,s in p.words
            if y in (609,631) and a=='middle' and s.endswith('%')]
    need(len(detail)==5,'cost markers')
    S=affine([(detail[i][0],detail[i][1])for i in (0,-1)])
    last=0.
    for h,(piece,seg)in enumerate(zip(spans,lines[4.5])):
        j=int(piece['settings'])
        a,b,u,v=(float(piece[k])for k in ('left','right','verified_from','verified_to'))
        need(close(a,last) and a<=u<v<=b,'endpoint order')
        for t,key in ((a,'lower'),(b,'lower'),(u,'upper'),(v,'upper')):
            need(value(j,t,'lower')+1.e-12>=max(value(i,t,key)for i in range(1,10)if i!=j),
                 'envelope comparison',h,t,key)
        last=b
        style,x0,y0,x1,y1=seg
        p.measure((Z(100*a),W(value(j,a,'lower'))),x0,y0)
        t=min(.04,b)
        p.measure((Z(100*t),W(value(j,t,'lower'))),x1,y1)
        if h<4:
            s,x0,y0,x1,y1=lines[28][h]
            left=max(a,detail[0][0]);right=min(b,detail[-1][0])
            p.measure((S(left),572),x0,y0)
            p.measure((S(right),572),x1,y1)
            need(s[0]==style[0] and detail[h+1][3]==format(100*right,'.5f')+'%','detail encoding')
            labels=[x for x,y,k,n in p.values if y==578 and k=='middle' and j==n]
            need(len(labels)==1 and abs(labels[0]-(x0+x1)/2)<EPS,'detail class')
        else:
            p.measure((Z(100*a),W(value(j,a,'lower'))),*p.dots[9][:2])
            need(format(100*a,'.3f')+'%' in p.text,'last threshold')
    need(close(last,1.),'missing end')
    return [p.summary()]


def extension(root=ROOT):
    base=root/'isac-kkt/extension'
    p=Page(base/'progress.svg')
    a=read(base/'pairs.csv')
    colors={'ordinary':'#126c9e','near':'#7753a8','floor':'#b55723'}
    shapes={'ordinary':'circle','near':'polygon','floor':'rect'}
    u=[(math.log10(v),x)for x,y,kind,v in p.values if kind=='middle'and y==558 and v>0.]
    v=[(math.log10(t),y-4)for x,y,kind,t in p.values if kind=='end'and x==74 and t>0.]
    X=affine(u)
    Y=affine(v,-1)
    rows={(int(t['id']),int(t['seed'])):t for t in a}
    need(len(rows)==len(a)==245,'unique smooth pairs')
    pass_count=0
    for g in p.doc.iter(NS+'g'):
        anchor=g.find(NS+'title')
        if anchor is None or not anchor.text.startswith('ID '):continue
        key=re.fullmatch(r'ID (\d+), draw (\d+), ([-+e.0-9]+) to ([-+e.0-9]+)',anchor.text)
        need(key,'identity label')
        row=rows.pop((int(key[1]),int(key[2])))
        raw,after=float(row['before_residual']),float(row['after_residual'])
        need(math.isclose(raw,float(key[3]),rel_tol=6.e-6)and
             math.isclose(after,float(key[4]),rel_tol=6.e-6),'printed residual')
        xy=re.fullmatch(r'translate\(([-.0-9]+) ([-.0-9]+)\)',g.get('transform'))
        need(xy and g.get('fill')==colors[row['group']] and g.find(NS+shapes[row['group']])is not None,
             'classification mark')
        need(raw>1.e-5 and int(row['passed'])==int(after<=1.e-5),'smooth test')
        p.measure((X(math.log10(raw)),Y(math.log10(after)) if after else 536),
                  float(xy[1]),float(xy[2]))
        pass_count+=int(row['passed'])
    need(not rows and str(pass_count)+' of 245'in p.text,'all points and stops')
    return [p.summary()]


def windows(root=ROOT):
    import statistics as st
    base=root/'isac-kkt/sector'
    p=Page(base/'windows.svg')
    rows=read(base/'policies.csv')
    all_rows=read(base/'designs.csv')
    need(len(rows)==6 and len(all_rows)==600 and len(p.dots)==21,'design count')
    B,O,T='#2067ad','#b7451e','#006e60'
    need([s.get('fill') for x,y,s in p.dots[:3]]==[B,O,T],'legend')
    axes=[]
    for left in (270,807):
        steps=[(v,x)for x,y,a,v in p.values if a=='middle'and y==599 and left<=x<=left+401]
        X=affine(steps)
        axes.append(X)
        for v,x in steps:p.curve((X,float),[(v,182),(v,573)],'#d9e5eb')
    U,V=axes
    for j,r in enumerate(rows):
        name=r['mode']
        raw=[q for q in all_rows if q['mode']==name]
        need(sorted(int(q['seed'])for q in raw)==list(range(1,101)),name,'seed coverage')
        a,b=[st.mean(float(q[k])for q in raw) for k in ('original_grid','old_band')]
        gains=[float(q['old_band'])-float(q['new_band'])for q in raw]
        g,e=st.mean(gains),st.stdev(gains)/10
        need(all(close(r[k],v)for k,v in zip(('original_grid','old_band','nmse_reduction',
             'nmse_reduction_se'),(a,b,g,e))),name,'paired uncertainty')
        y=203+j*69
        label=name.replace('+','  /  ').replace('None','absent').replace('Rot','rotates').replace('Fix','fixed')
        need((34.,y+5,'start',label)in p.words,'row label')
        p.curve((U,float),[(a,y),(b,y)],'#466476')
        l,h=g-1.96*e,g+1.96*e
        p.curve((V,float),[(l,y),(h,y)],T)
        for x in (l,h):p.curve((V,float),[(x,y-6),(x,y+6)],T)
        for k,(x,v,f,col,dy) in enumerate([(U,a,'.3f',B,-12),(U,b,'.3f',O,23),(V,g,'.5f',T,-12)]):
            cx,cy,dot=p.dots[3+3*j+k]
            need(dot.get('fill')==col,'row color')
            p.measure((x(v),y),cx,cy)
            need((cx,y+dy,'middle',format(v,f))in p.words,'printed value')
    p.curve((float,float),[(31,630),(1239,630)])
    return [p.summary(),bracket_page(base)]


def bracket_page(base):
    import statistics as st
    raw=read(base/'checked.csv')
    records=read(base/'protected.csv')
    threshold=read(base/'widths.csv')
    p=Page(base/'protected.svg')
    total=len(raw)
    need(total==600 and len(records)==6 and len(p.dots)==30 and len(threshold)==11,'interval counts')
    X,Y=p.ticks(84,215,584,485,dx=13,dy=5,gutter=26)
    for b in range(0,601,100):
        p.curve((float,Y),[(84,b),(584,b)])
    idx=0
    for j,(name,color) in enumerate([('earlier','#b7451e'),('strict','#006e60')]):
        x=84+180*j
        p.curve((float,float),[(x,182),(x+24,182)],color)
        pts=[]
        for k,r in enumerate(threshold,-12):
            count=sum(float(v[name])<=10.**k for v in raw)
            need(int(r['exponent'])==k and float(r['threshold'])==10.**k and int(r[name])==count,'width')
            pts.append((k,count))
        p.curve((X,Y),pts,color)
        for a,b in [(x+12,182)]+[(X(a),Y(b))for a,b in pts]:
            cx,cy,d=p.dots[idx];idx+=1
            need(d.get('fill')==color,'case marker')
            p.measure((a,b),cx,cy)
    U=affine([(q,x)for x,y,a,q in p.values if x>=873 and y==511 and a=='middle'])
    for v in (0.,.003,.006,.009,.012):p.curve((U,float),[(v,197),(v,485)])
    color='#2067ad'
    for j,r in enumerate(records):
        seq=[v for v in raw if v['mode']==r['mode']]
        need(sorted(int(v['seed'])for v in seq)==list(range(1,101)),'mode seeds')
        gains=[float(v['old_band'])-float(v['final_band'])for v in seq]
        a=st.mean(gains);e=st.stdev(gains)/10
        need(close(a,r['gain']) and close(e,r['se']),'paired changes')
        y=218+49*j
        lo,hi=a-1.96*e,a+1.96*e
        p.curve((U,float),[(lo,y),(hi,y)],color)
        for x in (lo,hi):p.curve((U,float),[(x,y-6),(x,y+6)],color)
        cx,cy,d=p.dots[idx];idx+=1
        need(d.get('fill')==color and (cx,cy-10,'middle',f'{a:.5f}')in p.words,'annotation')
        p.measure((U(a),y),cx,cy)
    p.curve((float,float),[(33,573),(1227,573)])
    return p.summary()


def commands(root=ROOT):
    base=root/'isac-kkt/commands'
    p=Page(base/'ticks.svg')
    r=read(base/'resolution.csv')
    need(len(r)==8 and all(t['n']=='100' for t in r),'command conditions')
    colors=('#006e60','#b7451e','#2067ad')
    rect=[e for e in p.doc.iter(NS+'rect')if e.get('stroke')==colors[1]]
    tri=list(p.doc.iter(NS+'polygon'))
    need(len(p.dots)==len(rect)==len(tri)==9,'markers')
    for j,col in enumerate(colors):
        x=32+j*(1230-64)/3
        p.curve((float,float),[(x,115),(x+31,115)],col)
    for i,left in enumerate((92,694)):
        steps=[(v,y-4)for x,y,a,v in p.values if a=='end'and x==left-11 and 219<=y<=457]
        Y=affine(steps,-1)
        for v,y in steps:p.curve((float,Y),[(left,v),(left+474,v)],'#466476'if v==0 else '#d9e5eb')
        labels=[(x,s)for x,y,a,s in p.words if a=='middle'and y==477 and left<x<left+474]
        need(len(labels)==4,'degree steps')
        for j,(x,name)in enumerate(labels):
            k=4*i+j
            d=r[k]
            need(str(i*2)==d['b'] and name==format(float(d['degrees']),'g')+'°','setting')
            need((x,536,'middle',d['nearest_changed']+' / 100')in p.words,'mask count')
            for h,col in enumerate(colors):
                field=('rounding','choice','final')[h]
                a=float(d[field+'_delta']);e=float(d[field+'_se'])
                X=x+23*(h-1)
                p.curve((float,Y),[(X,a-e),(X,a+e)],col)
                for t in (a-e,a+e):p.curve((float,Y),[(X-4,t),(X+4,t)],col)
                if h==0:
                    u,v,mark=p.dots[k+1]
                    p.measure((X,Y(a)),u,v)
                elif h==1:
                    mark=rect[k+1]
                    p.measure((X,Y(a)),float(mark.get('x'))+4.5,float(mark.get('y'))+4.5)
                else:
                    mark=tri[k+1]
                    for (u,v),(dx,dy)in zip(poly(mark),[(-5.4,4.5),(5.4,4.5),(0,-5.4)],strict=True):
                        p.measure((X+dx,Y(a)+dy),u,v)
                need(styles(mark)[0]==col,'command color')
    p.curve((float,float),[(32,565),(1198,565)])
    return [p.summary()]


def paired_panel(p,index,groups,labels):
    """Read both end caps, the estimate and the unit from a paired interval plot."""
    x0=195+596*(index%2)
    y0=196+361*(index//2)
    ticks=[(v,x) for x,y,a,v in p.values if y==y0+274 and a=='middle' and x0<=x<=x0+385]
    X=affine(ticks)
    live=iter([n for n in p.doc.iter(NS+'path')if n.get('stroke')in [g[1]for g in groups]
               and n.get('stroke-width')in ('2.00','1.60') and _on_panel(n,x0,y0)])
    dots=iter([(x,y,c)for x,y,c in p.dots if x0<=x<=x0+385 and y0<=y<=y0+252])
    for j,label in enumerate(labels):
        mid=y0+(j+.5)*252/len(labels)
        need((x0-13,round(mid+4,2),'end',label)in p.words,'interval key',p.source,label)
        for i,(values,color) in enumerate(groups):
            a,b=values[j]
            y=mid+6*(2*i-1)
            lo,hi=X(a-2*b),X(a+2*b)
            for l,h,r,s in [(lo,y,hi,y),(lo,y-4,lo,y+4),(hi,y-4,hi,y+4)]:
                v=next(live,None)
                need(v is not None and v.get('stroke')==color,'error bar color')
                coords=list(map(float,re.findall(r'-?[\d.]+',v.get('d'))))
                need(len(coords)==4,'bar coordinates')
                p.measure((l,h),*coords[:2]);p.measure((r,s),*coords[2:])
            q=next(dots,None)
            need(q and q[2].get('stroke')==color,'estimate color')
            p.measure((X(a),y),*q[:2])
    need(next(live,None) is None and next(dots,None) is None,'spurious interval')


def _on_panel(node,x,y):
    q=list(map(float,re.findall(r'-?[\d.]+',node.get('d'))))
    return len(q)==4 and x<=q[0]<=x+385 and y<=q[1]<=y+252


def placement(root=ROOT):
    """Derived layout contrasts and fast-fading uncertainty."""
    import statistics as st
    out=[];groups=[]
    for area,summary,by_layout in [('controls','contrasts.csv','per-layout.csv'),
                                    ('robust','paired.csv','layouts.csv')]:
        base=root/'ma'/area
        rows=read(base/summary)
        catalog={q['key']:q for q in rows}
        by=defaultdict(list)
        for v in read(base/by_layout):by[v['key']].append(v)
        need(len(rows)==64 and len(catalog)==len(by)==61,area,'parameter coverage')
        pol=[('proportional','#007362','none'),('mrt','#245b9a','none'),
             ('equal','#b14c30','7 5'),('zf','#744995','2 6')]
        for k,q in catalog.items():
            need(sorted(int(v['layout'])for v in by[k])==list(range(50)),'layout ids')
            for tag,c,d in pol:
                x=[float(v['mobile_'+tag])-float(v['fixed_'+tag])for v in by[k]]
                need(close(st.mean(x),q[tag]) and close(st.stdev(x)/math.sqrt(50),q[tag+'_se']),
                     'paired statistics',area,k,tag)
        groups.append(catalog)
        for name,axes in [('power',[(5,6),(6,6),(7,6),(8,4)]),
                          ('users',[(11,6),(11,8),(12,6),(12,8)])]:
            p=Page(base/(name+'.svg'))
            dot=0
            for j,(fig,n) in enumerate(axes):
                left=82+600*(j%2);top=193+361*(j//2)
                xy=p.ticks(left,top,left+514,top+258)
                group=[v for v in rows if int(v['figure'])==fig and int(v['panel'])==n]
                need(group and f'Fig. {fig}'in p.text,'panel')
                for tag,col,dash in pol:
                    values=[(float(z['x']),float(z[tag]))for z in group]
                    p.curve(xy,values,col,dash)
                    if len(values)<=25 and len({y for x,y in values})>1:
                        for a,b in values:
                            cx,cy,v=p.dots[dot];dot+=1
                            need(v.get('stroke')==col,'curve markers')
                            p.measure((xy[0](a),xy[1](b)),cx,cy)
            need(dot==len(p.dots),'placement marker count')
            out.append(p.summary())
    p=Page(root/'ma/robust/factor.svg')
    labels=[f'{d} dB'for d in range(-20,1,5)]
    for j,tag in enumerate(('mrt','zf')):
        for i,n in enumerate((6,4)):
            rows=[]
            for g,color in zip(groups,('#b14c30','#007362'),strict=True):
                v=[g[f'k-{n}-{d+20}']for d in range(-20,1,5)]
                rows.append(([(float(b[tag]),float(b[tag+'_se']))for b in v],color))
            paired_panel(p,2*j+i,rows,labels)
    out.append(p.summary())
    return out


def inverse(root=ROOT):
    """Recompute the means, paired scatter and conditional errors before decoding coordinates."""
    import statistics as st
    d=root/'ma/inverse'
    raw=read(d/'paired.csv')
    summary=read(d/'summary.csv')
    levels=list(range(-20,31,5))
    need([int(z['db'])for z in summary]==levels and len(raw)==550,'Rician factor sweep')
    pairs={'e_short':('short','placement'),'e_raw':('physical','placement'),
           'e_rotated':('aligned','placement'),'placement':('original','fixed'),
           'delta_inverse':('inverse','original'),'delta_rate':('rate','original'),
           'delta_cold':('lattice','original'),'delta_seeded':('warm','original'),
           'delta_frame':('common','lattice'),'delta_warm':('warm','lattice'),
           'gain':('portfolio','original')}
    for a in summary:
        v=[r for r in raw if a['db']==r['db']]
        need([int(z['layout'])for z in v]==list(range(50)),'array geometry')
        for k in ('L0','L1','Lstar','original','upper',*pairs):
            if k in pairs:
                i,j=pairs[k]
                need(all(close(float(z[i])-float(z[j]),z[k])for z in v),'paired sign',k)
            t=[float(z[k])for z in v]
            need(close(st.mean(t),a[k]) and close(st.stdev(t)/math.sqrt(50),a[k+'_se_layout']),
                 'array rates',k)
            if k+'_wins'in a:need(sum(h>1.e-7 for h in t)==int(a[k+'_wins']),'wins',k)
        for z in v:
            choices=('fixed','original','repeat','inverse','rate','lattice','common','warm')
            need(close(max(float(z[k])for k in choices),z['portfolio']),'best available')
        for k in ('raw','rotated'):
            err=math.sqrt(sum(float(z['se_'+k])**2 for z in v))/50
            need(close(float(a['e_'+k])/err,a[k+'_standardized_error']),'standard error')
    b,g,t,r,h,w='#245b9a','#007362','#455d68','#b14c30','#966a13','#744995'
    line,dash,dots='none','7 5','2 6'
    out=[]
    bounds=[('L0',r,line),('L1',h,dash),('Lstar',b,line),('original',g,line),('upper',w,dots)]
    gain=[('delta_inverse',b,dash),('delta_rate',g,line),('delta_cold',r,dash),
          ('delta_seeded',w,line),('gain',h,dots)]
    panel_sets={
        'bounds':[bounds,bounds],
        'sampling':[[(0.,t,dots),('e_short',r,dash),('e_raw',b,line),('e_rotated',g,line)],
                    [(0.,t,dots),(-2.,h,dots),(2.,h,dots),
                     ('raw_standardized_error',b,line),('rotated_standardized_error',g,line)]],
        'choices':[gain,[(k+'_wins',c,l)for k,c,l in gain]]}
    for name,panels in panel_sets.items():
        p=Page(d/(name+'.svg'))
        count=0
        for j,items in enumerate(panels):
            xy=p.ticks(82+600*j,193,596+600*j,471)
            for field,color,shape in items:
                vals=[]
                for a in summary:
                    v=float(a[field])if isinstance(field,str)else field
                    if name=='bounds'and j:v=abs(v-float(a['original']))
                    vals.append((int(a['db']),v))
                p.curve(xy,vals,color,shape)
                if len({round(v,11)for x,v in vals})>1:
                    for x,y in vals:
                        cx,cy,node=p.dots[count];count+=1
                        need(node.get('stroke')==color,'array markers')
                        p.measure((xy[0](x),xy[1](y)),cx,cy)
        need(count==len(p.dots),'marker count')
        out.append(p.summary())
    p=Page(d/'starts.svg')
    for j,fields in enumerate([[('delta_inverse',b),('delta_rate',g)],
                               [('delta_frame',r),('delta_warm',w)]]):
        for i,data in enumerate((summary[:6],summary[6:])):
            labels=[a['db']+' dB'for a in data]
            paired_panel(p,2*j+i,[([(float(a[k]),float(a[k+'_se_layout'])) for a in data],c)
                                     for k,c in fields],labels)
    out.append(p.summary())
    return out


def received(root=ROOT):
    return _isac(root,'coordinates','received')


def multi(root=ROOT):
    """Recover the two plateaus from the actual starts and individual user ceilings."""
    import statistics as st
    d=root/'ma/inverse'
    both=read(d/'multistart.csv')
    summary=read(d/'comparison-eight.csv')
    old=read(d/'paired.csv')
    levels=list(range(-20,31,5))
    need([int(r['db'])for r in both]==2*levels and [int(r['db'])for r in summary]==levels,'levels')
    paired=defaultdict(list)
    for j,name in enumerate(('window','other')):
        refs=json.loads((d/f'reference-{name}.json').read_bytes())
        need(len(refs)==50,'bound count')
        for idx,ref in enumerate(refs):
            layout=50*j+idx
            row=json.loads((d/'multi'/f'start-{layout:02d}.json').read_bytes())
            need(row['layout']==ref['layout']==layout,'bank')
            for k,(a,h,db) in enumerate(zip(row['levels'],ref['values'],levels,strict=True)):
                need(a['db']==h['db']==db,'geometry alignment')
                seeds=[a[branch]['scores']for branch in ('weak','strong')]
                need(all(len(values)==32 for values in seeds),'sets')
                start=lambda n:max(max(seq[:n])for seq in seeds)
                val=max(a[b]['rate']for b in ('weak','strong'))
                result={p:sum(h[p])for p in ('simple','orthogonal','box','spaced')}
                result.update({'gain'+str(n):start(n)-start(1)for n in (4,16,32)})
                result.update(total=val-start(1),gap=result['spaced']-val,rate=val)
                if not j:
                    z=old[50*k+idx]
                    need(int(z['layout'])==layout and int(z['db'])==db,'matched')
                    result.update({'vs_'+tag:val-float(z[src])for tag,src in (
                        ('original','original'),('warm','warm'),('eight','portfolio'))})
                    result['add_to_eight']=max(0.,result['vs_eight'])
                paired[j,k].append(result)
    for (j,k),arr in paired.items():
        s=both[j*11+k]
        need(s['panel']==('main','additional')[j],'set order')
        for field in arr[0]:
            values=[v[field]for v in arr]
            if field.startswith('vs_')or field=='add_to_eight':
                need(close(summary[k][field],st.mean(values)) and
                     close(summary[k][field+'_se'],st.stdev(values)/math.sqrt(50)),'paired difference')
            else:need(close(s[field],st.mean(values)),'proposed comparison',field)
    b,g,r,h,w='#245b9a','#007362','#b14c30','#966a13','#744995'
    full,dash,dot='none','7 5','2 6'
    figures={'nested':[('gain4',h,dot),('gain16',b,dash),('gain32',w,full),('total',g,full)],
             'ceilings':[('simple',r,dash),('orthogonal',h,full),('box',b,dot),('spaced',g,full)]}
    out=[]
    for fig,curves in figures.items():
        p=Page(d/(fig+'.svg'))
        count=0
        for j,rows in enumerate((both[:11],both[11:])):
            xy=p.ticks(82+600*j,193,596+600*j,471)
            for field,color,style in curves:
                vals=[(int(s['db']),float(s[field])-(float(s['rate'])if fig=='ceilings'else 0.))for s in rows]
                p.curve(xy,vals,color,style)
                if len({round(v,11)for _,v in vals})>1:
                    for x,y in vals:
                        cx,cy,node=p.dots[count];count+=1
                        need(node.get('stroke')==color,'series markers')
                        p.measure((xy[0](x),xy[1](y)),cx,cy)
        need(count==len(p.dots),'budget marker count')
        out.append(p.summary())
    p=Page(d/'matched.svg')
    for j,columns in enumerate([[('vs_original',b),('vs_warm',h)],[('vs_eight',r),('add_to_eight',g)]]):
        for i,part in enumerate((summary[:6],summary[6:])):
            paired_panel(p,2*j+i,[([(float(a[k]),float(a[k+'_se']))for a in part],c)
                                   for k,c in columns],[s['db']+' dB'for s in part])
    out.append(p.summary())
    return out


def mount(root=ROOT):
    """Recover both single-spacecraft arrays and form the cooperation ratios independently."""
    d=root/'coop/mount'
    rules={'sphere':('#526672','7 5'),'rotated':('#7648aa','3 5'),'front':('#a94910','8 4'),
           'narrow':('#175baf','8 3 2 3'),'tilted':('#007367','none')}
    data={}
    for tag in rules:
        part=read(d/('rates-'+tag+'.csv'))
        need(len(part)==384,'all profiles')
        for r in part:
            z=[float(r[f'sinr_{k}'])for k in range(1,7)]
            v=min(z);sumlog=math.fsum(math.log2(1.+t)for t in z)
            need(tag==r['profile'] and close(v,r['minimum']) and close(sumlog,r['sum_rate']),
                 'six-terminal objectives')
            k=(tag,r['scheme'],int(float(r['leo_db'])),float(r['limit']),float(r['latitude']),int(r['rows']))
            need(k not in data and int(r['cells'])==25,'unique panel outcome')
            data[k]=(v,sumlog)
    out=[]
    for fig,latitude,metric in [('thresholds',0,0),('near',1.25,0),('far',2.5,0),('rates',1.25,1)]:
        p=Page(d/(fig+'.svg'))
        mn=5
        for j,(method,db) in enumerate((('AP-AO',20),('MR-TTS-TS',20),('AP-AO',0),('MR-TTS-TS',0))):
            left=106+690*(j%2);y=454+357*(j//2)
            xy=p.ticks(left,y-217,left+572,y)
            grid=[]
            if latitude:
                grid.append(([(.01,1.),(.12,1.)],'#879b9a','2 6'))
            for tag,(color,dash)in rules.items():
                values=[]
                for k in range(1,13):
                    trial=(tag,method,db,k/100.)
                    m=data[trial+(0,4)][metric]
                    if latitude:
                        s=max([data[trial+(latitude,t)]for t in (6,4)],key=lambda a:a[0])
                        m/=s[metric]
                    values.append((k/100.,m))
                grid.append((values,color,dash))
            for points,color,dash in grid:
                p.curve(xy,points,color,dash)
                for a,b in points:
                    x0,y0,t=p.markers[mn];mn+=1
                    need(t.get('stroke')==color,'series color')
                    p.measure((xy[0](a),xy[1](b)),x0,y0)
        need(mn==len(p.markers),'RIS markers')
        out.append(p.summary())
    return out


def rounds(root=ROOT):
    return _isac(root,'coordinates','rounds')


def matched(root=ROOT):
    return _multisat(root/'coop/spherical/pool/matched',True,False)


def finished(root=ROOT):
    return _multisat(root/'coop/spherical/pool/finish',True,False)


def balanced(root=ROOT):
    return _multisat(root/'coop/spherical/pool/matched/finish',True,False)


def pooled(root=ROOT):
    return _multisat(root/'coop/spherical/pool',True,False)


def combined(root=ROOT):
    return _isac(root,'coordinates','final')


def aperture(root=ROOT):
    """Obtain both rates and signs of all paired differences from the saved endpoints."""
    import statistics as st
    d=root/'ma/inverse/aperture'
    both=read(d/'means.csv')
    old=read(d.parent/'paired.csv')
    levels=list(range(-20,31,5))
    need([int(r['db'])for r in both]==2*levels,'levels')
    measures=defaultdict(list)
    for i in range(100):
        x=json.loads((d/f'states/layout-{i:02d}.json').read_bytes())
        wide=json.loads((d.parent/f'multi/start-{i:02d}.json').read_bytes())
        need(i==x['layout']==wide['layout'] and x['extra']==0,'joint geometry')
        for k,(a,v,db) in enumerate(zip(x['levels'],wide['levels'],levels,strict=True)):
            need(a['db']==v['db']==db,'layout and level')
            chosen=max(v[m]['rate']for m in ('weak','strong'))
            base=max(v[m]['scores'][0]for m in ('weak','strong'))
            selected=max(chosen,a['rate'])
            known=selected
            if i<50:
                o=old[k*50+i]
                need(int(o['layout'])==i and int(o['db'])==db,'paired')
                known=max(known,float(o['portfolio']))
            measures[i//50,k].append(dict(raw_vs_one=a['raw']-base,single_vs_one=a['rate']-base,
                    several=chosen-base,union=selected-base,
                    previous_gap=a['bound']['previous']-known,unresolved=a['bound']['upper']-known))
    for j,row in enumerate(both):
        arr=measures[divmod(j,11)]
        need(len(arr)==50,'draw count')
        row.update(several=float(row['multi'])-float(row['pair1']),union=float(row['best_two'])-float(row['pair1']))
        for key in arr[0]:
            need(close(st.mean(a[key]for a in arr),row[key]),'paired mean '+key)
    b,g,r,h='#245b9a','#007362','#b14c30','#966a13'
    full,dash,dot='none','7 5','2 6'
    figures={'selection':[('raw_vs_one',h,dot),('single_vs_one',b,full),('several',r,dash),('union',g,full)],
             'gap':[('previous_gap',r,dash),('unresolved',g,full)]}
    out=[]
    for fig,curves in figures.items():
        p=Page(d/(fig+'.svg'))
        count=0
        for j,rows in enumerate((both[:11],both[11:])):
            xy=p.ticks(82+600*j,193,596+600*j,471)
            for field,color,style in curves:
                vals=[(int(s['db']),float(s[field]))for s in rows]
                p.curve(xy,vals,color,style)
                if len({round(v,11)for _,v in vals})>1:
                    for x,y in vals:
                        cx,cy,node=p.dots[count];count+=1
                        need(node.get('stroke')==color,'series markers')
                        p.measure((xy[0](x),xy[1](y)),cx,cy)
        need(count==len(p.dots),'budget marker count')
        out.append(p.summary())
    return out


def prices(root=ROOT):
    d=root/'coop/spherical/pool/finish/global'
    bounds={x['case']:x for x in read(d/'bounds.csv')}
    table=read(d/'pairs.csv')
    source=d/'price-ratio.svg'
    top=XML.parse(source).getroot()
    keys=[(lat,db)for lat in (1.25,2.5)for db in (0,20)]
    report=[]
    n=0
    for i,(lat,db) in enumerate(keys):
        page=top.find(NS+'g[@id="p%d"]'%(i+1))
        rows=[r for r in table if (float(r['latitude']),int(r['leo_db']))==(lat,db)]
        x=affine((float(t.text),float(t.get('x'))) for t in page.findall(NS+'text[@class="xt"]'))
        y=affine(((float(t.text),float(t.get('y'))-5) for t in page.findall(NS+'text[@class="yt"]')),-1)
        marks=page.findall(NS+'g')
        need(len(rows)==len(marks)==24,'bars')
        for index,g in enumerate(marks):
            limit=(index//2+1)/100
            high=index%2
            row,=[r for r in rows if int(r['rows'])==(6 if high else 4)and float(r['limit'])==limit]
            a,b=(bounds[row[k]]for k in ('multi','single'))
            lo=float(a['lower'])/float(b['upper'])
            hi=float(a['upper'])/float(b['lower'])
            seen=float(a['achieved'])/float(b['achieved'])
            need(lo<=seen<=hi and (lo>1 if lat<2 else hi<1),'bound')
            need(close(lo,row['ratio_low']) and close(hi,row['ratio_high']) and close(seen,row['observed']),'ratios')
            bar,=g.findall(NS+'line[@class="range"]')
            marker,=g.findall('*[@class="value"]')
            need(bar.get('stroke')==marker.get('fill')==('#ad481c'if high else'#1c5f90'),'colors')
            need(marker.tag==NS+('rect' if high else 'circle'),'marker shape')
            axis=x(limit)+(6 if high else -6)
            xx,yy=((float(marker.get('x'))+float(marker.get('width'))/2,
                    float(marker.get('y'))+float(marker.get('height'))/2) if high else
                   (float(marker.get('cx')),float(marker.get('cy'))))
            report.extend([abs(axis-xx),abs(y(seen)-yy)])
            for k,z in enumerate((lo,hi),1):
                report.extend([abs(axis-float(bar.get('x'+str(k)))),abs(y(z)-float(bar.get('y'+str(k))))])
            n+=3
    need(n==288 and max(report)<EPS,'96 intervals and observations')
    return [dict(file=str(source.relative_to(root)),coordinates=n,curves=8,largest_pixel_error=max(report))]


def active(root=ROOT):
    d=root/'isac-kkt/receiving/active'
    source=d/'effects.svg'
    rows=read(d/'comparison.csv')
    page=XML.parse(source).getroot()
    ticks=[(float(t.text),float(t.get('x'))) for t in page.iter(NS+'text')
           if t.get('y') in ('245','856') and number(t.text)]
    need(len(ticks)==12,'gain tick labels')
    x=affine(ticks)
    errors=[]
    color={'band':'#a74624','physical':'#075ca3','neighbor':'#01765e','legacy':'#675299'}
    for row in rows:
        name=row['role']
        v,s=float(row['delta_utility']),float(row['delta_utility_se'])
        need(close(v,float(row['utility'])-float(row['old_utility'])),'retained gains')
        el,=[q for q in page.iter(NS+'g') if q.get('id')=='setting-'+row['id']+'-'+name]
        part=el.findall(NS+'path')
        line=part[0]
        matched=re.fullmatch(r'M([0-9.]+) ([0-9.]+)L([0-9.]+) ([0-9.]+)',line.get('d'))
        need(matched and line.get('stroke')==color[name],'error bar')
        a,h,b,h2=map(float,matched.groups())
        if name=='physical':
            mark=float(el.find(NS+'circle').get('cx'))
        elif name=='neighbor':
            mark=float(el.find(NS+'rect').get('x'))+4.5
        else:
            mark=float(part[-1].get('d')[1:].split(' ')[0])
        labels=[t.text for t in el.findall(NS+'text')]
        need(labels==[f'{v:.4f} ± {s:.4f}',row['promoted'],row['clear']+' / '+row['starts']],'gain labels')
        errors.extend([abs(a-x(v-s)),abs(b-x(v+s)),abs(mark-x(v)),abs(h-h2)])
    need(len(rows)==40 and max(errors)<EPS,'active paths',max(errors))
    return [dict(file=str(source.relative_to(root)),coordinates=120,curves=4,largest_pixel_error=max(errors))]


def unknown_pitch(root=ROOT):
    d=root/'hotspot/pitch/static'
    source=d/'fixed.svg'
    top=XML.parse(source).getroot()
    curve=read(d/'curve.csv')
    test=read(d/'thresholds.csv')
    errs=[]
    n=0
    for c in (500,950):
        g=top.find(NS+f'g[@id="s{c}"]')
        rows=[v for v in curve if int(v['centre_mm'])==c]
        rec,=[v for v in test if int(v['centre_mm'])==c]
        x=affine((float(t.text),float(t.get('x')))for t in g.findall(NS+'text[@class="xt"]'))
        y=affine(((float(t.text),float(t.get('y'))-5)for t in g.findall(NS+'text[@class="yt"]')),-1)
        markers=g.findall(NS+'circle[@class="achieved"]')
        bars=g.findall(NS+'line[@class="bracket"]')
        need(len(markers)==len(bars)==len(rows),'power brackets')
        for t,m,b in zip(rows,markers,bars):
            px=x(t['radius_mm'])
            low,high=map(float,(t['watts_low'],t['watts_high']))
            need(low<=high and (low>100. or high<100.),'power bounds')
            errs.extend((abs(float(m.get('cx'))-px),abs(float(m.get('cy'))-y(high)),
                         abs(float(b.get('x1'))-px),abs(float(b.get('y1'))-y(high)),
                         abs(float(b.get('x2'))-px),abs(float(b.get('y2'))-y(low))))
            n+=2
        mark,=g.findall(NS+'circle[@class="transition"]')
        need(float(rec['sufficient_watts'])<100.<float(rec['necessary_watts']) and
             0.<float(rec['excluded_mm'])-float(rec['admitted_mm'])<.0001,'width threshold')
        errs.extend((abs(float(mark.get('cx'))-x(rec['admitted_mm'])),abs(float(mark.get('cy'))-y(100))))
        n+=1
    g=top.find(NS+'g[@id="edge"]')
    x=affine((float(t.text),float(t.get('x')))for t in g.findall(NS+'text[@class="xt"]'))
    goal,=g.findall(NS+'line[@class="target"]')
    errs.append(abs(x(10**.3)-float(goal.get('x1'))))
    for i,t in enumerate(read(d/'ends.csv')):
        need(float(t['full_sample'])<10.**.3<float(t['edge_snr']),'threshold change')
        for key,name in [('inside','full_sample'),('endpoints','edge_snr')]:
            dot=g.findall(NS+f'circle[@class="{key}"]')[i]
            errs.append(abs(x(t[name])-float(dot.get('cx'))))
            n+=1
    need(n==48 and max(errs)<EPS,'two common-pitch ranges and two edge tests')
    return [dict(file=str(source.relative_to(root)),coordinates=n,curves=4,largest_pixel_error=max(errs))]


def linked_angles(root=ROOT):
    d=root/'isac-kkt/receiving/coupled'
    rows=read(d/'coordinates.csv')
    checks=[]
    for file in sorted((d/'charts').glob('paired*.svg')):
        group=XML.parse(file).getroot().find(NS+'g')
        pts=[t for t in rows if int(t['figure'])==int(file.stem[-2:])]
        active=set(t['scheme']for t in pts if int(t['adopted']))
        names=list(dict.fromkeys(t['scheme']for t in pts))
        need(len(names)==6 and active,'ISAC schemes')
        labels=group.findall(NS+'text')
        title,=[t.text for t in labels if '×10' in t.text]
        exp=int(title.split('×10')[-1].split(')')[0].translate(str.maketrans('⁻⁰¹²³⁴⁵⁶⁷⁸⁹','-0123456789')))
        factor=10.**exp
        def tick(t):
            return float(t.text.replace('−','-'))
        marks=group.findall(NS+'g')
        bars=[t for t in group.findall(NS+'path') if t.get('stroke-width')=='1.45']
        colors=[list(t)[-1].get('stroke') for t in marks[:6]]
        need(len(set(colors))==6,'legend keys')
        todo=marks[6:]
        err=[]
        n=0
        for side in (0,1):
            x=affine((tick(t),float(t.get('x'))) for t in labels
                   if float(t.get('y'))==591 and int(float(t.get('x'))>640)==side)
            y=affine(((tick(t),float(t.get('y'))-5) for t in labels if float(t.get('x'))==80+636*side and
                       t.get('text-anchor')=='end'),-1)
            for i in reversed(range(6)):
                scheme=names[i]
                if side and scheme not in active:
                    continue
                for row in pts:
                    if row['scheme']!=scheme:
                        continue
                    mark=todo.pop(0)
                    pix=mark.get('transform').replace('translate(','').replace(')','')
                    px,py=map(float,pix.split())
                    need(list(mark)[-1].get('stroke')==colors[i],'curve key')
                    title=mark.find(NS+'title').text
                    need('setting '+row['id']+','in title,'plotted control')
                    u=x(row['x'])
                    v=float(row['delta_y'])/factor if side else float(row['y'])
                    err.extend((abs(px-u),abs(py-y(v))))
                    n+=1
                    if side:
                        se=float(row['delta_y_se'])/factor
                        for positions in ((u,y(v+se),u,y(v-se)),
                                          (u-4,y(v+se),u+4,y(v+se)),(u-4,y(v-se),u+4,y(v-se))):
                            line=bars.pop(0)
                            vals=line.get('d')[1:].replace('L',' ').split()
                            need(len(vals)==4 and line.get('stroke')==colors[i],'paired error bar')
                            err.extend(abs(float(a)-b)for a,b in zip(vals,positions))
                        n+=2
        need(not todo and not bars and max(err)<EPS,'coupled chart geometry',file.name,max(err))
        checks.append(dict(file=str(file.relative_to(root)),coordinates=n,curves=len(active)+6,
                           largest_pixel_error=max(err)))
    need(len(checks)==9,'ISAC extra-budget plots')
    return checks


def limited_routes(root=ROOT):
    folder=root/'mis/travel/joint'
    series=read(folder/'points.csv')
    def group(f):
        return sorted([r for r in series if int(r['figure'])==f],key=lambda t:int(t['point']))
    def points(n):
        return Page(folder/('visit-%02d.svg'%n))
    p=points(9)
    colors=['#f8c39d','#d6eddf','#96d2bd','#49aa9d','#197b80','#113b5e']
    cells=[q for q in p.doc.iter(NS+'rect')if q.get('fill')in colors][6:]
    need(len(cells)==591,'slider heatmap')
    n=0
    for i,m in enumerate([6,8,10]):
        for j,k in enumerate([8,16,32]):
            x0,y0=106+375*j,216+299*i
            xmap=affine([(v,x)for x,y,a,v in p.values if abs(y-y0-245)<.1 and x0<x<x0+226])
            ymap=affine([(v,y-5)for x,y,a,v in p.values if abs(x-x0+10)<.1 and y0<y<y0+231],-1)
            rows=[z for z in group(9) if int(z['first_cells'])==m*m and int(z['users'])==k]
            for row in rows:
                h,w=map(int,row['code'].split('-')[1].split('x'))
                box=cells[n]
                x,y,dx,dy=[float(box.get(t))for t in ('x','y','width','height')]
                p.measure((xmap(w),ymap(h)),x+.5*(dx+1),y+.5*(dy+1))
                a,b=float(row['joint_1']),float(row['comparator_upper'])
                ci=0 if a<=b+1.e-6 else 1+sum(a>b*r for r in (1.15,1.35,1.6,2.))
                need(box.get('fill')==colors[ci]and abs(dx+1-226/m)<EPS and dx==dy,'bin')
                n+=1
    tests=[p.summary()]
    p=points(10)
    dots=[(x,y,m) for x,y,m in p.dots if y>160]
    need(len(dots)==216,'split markers')
    at=0
    for i,units in enumerate([64,100,144]):
        for j,k in enumerate([8,16,32]):
            rows=[z for z in group(10) if int(z['first_cells'])+int(z['second_cells'])==units and int(z['users'])==k]
            left,top=78+409*j,191+259*i
            X,Y=p.ticks(left,top,left+334,top+176)
            for ii,z in enumerate(rows,1):
                for key,dx,tint in [('locked_1',-8,'#b3482a'),('joint_1',0,'#006f60'),('joint_4',8,'#315995')]:
                    u,v,dot=dots[at]
                    at+=1
                    need(dot.get('stroke')==tint,'split series')
                    p.measure((X(ii)+dx,Y(float(z[key])/float(z['comparator_upper']))),u,v)
            for tag,hue in [('comparator','#9d6b00'),('comparator_upper','#112f45')]:
                lines=[a for a in p.doc.iter(NS+'path') if styles(a)==(hue,'7 5') and a.get('d').startswith('M%.2f '%left)]
                ys=[float(a.get('d').split('L')[0].split()[1])for a in lines]
                v,=[y for y in ys if top<=y<=top+176]
                p.measure((left,Y(float(rows[0][tag])/float(rows[0]['comparator_upper']))),left,v)
    tests.append(p.summary())
    p=points(11)
    for i,base in enumerate(['1x64','8x8']):
        for j,n in enumerate([36,16,4]):
            rows=[z for z in group(11)if z['code'].startswith(base+'-')and int(z['second_cells'])==n]
            left,top=68+408*j,194+289*i
            xy=p.ticks(left,top,left+342,top+199)
            for field,tint in zip(('locked_1','joint_1','joint_4','comparator_upper'),('#b3482a','#006f60','#315995','#9d6b00')):
                p.curve(xy,[(int(z['users']),float(z[field]))for z in rows],tint)
    tests.append(p.summary())
    p=Page(folder/'distance.svg')
    lengths=read(folder/'distances.csv')
    for i,f in enumerate([9,10,11]):
        left=73+406*i
        xy=p.ticks(left,202,left+334,440)
        rows=[z for z in lengths if int(z['figure'])==f]
        for tag,hue in zip(['main_95_old','menu_95_old','menu_95_best','menu_100_best'],['#b3482a','#006f60','#315995','#67448c']):
            from collections import Counter
            counted=Counter(int(z[tag])/int(z['trip'])for z in rows)
            total=0
            coords=[]
            for v in sorted(set(counted)|{0.,5.}):
                if v>5:break
                coords.append((v,100.*total/len(rows)))
                total+=counted[v]
                coords.append((v,100.*total/len(rows)))
            p.curve(xy,coords,hue)
    return tests+[p.summary()]


def mr_bounds(root=ROOT):
    base=root/'coop/spherical/pool/finish/matching-bound'
    v=Page(base/'architecture-bounds.svg')
    info=read(base/'refined.csv')
    ids={a.get('id'):a for a in v.doc.iter() if a.get('id')}
    for i,(db,lat) in enumerate(itertools.product((0,20),(1.25,2.5))):
        x0=117+728*(i%2)
        y0=484+386*(i//2)
        X,Y=v.ticks(x0,y0-236,x0+583,y0,dx=34,gutter=25)
        for m in [6,4]:
            rows=[r for r in info if float(r['leo_dB'])==db and float(r['latitude'])==lat and int(r['rows'])==m]
            rows.sort(key=lambda r:float(r['limit']))
            need(len(rows)==12,'matched limit sweep')
            v.curve((X,Y),[(r['limit'],r['nominal_ratio'])for r in rows])
            for r in rows:
                bar=ids['range-'+r['single']]
                x=X(r['limit'])
                for j,name in enumerate(['ratio_high','ratio_low'],1):
                    v.measure((x,Y(r[name])),float(bar.get('x%d'%j)),float(bar.get('y%d'%j)))
    out=[v.summary()]
    v=Page(base/'sign-gains.svg')
    signs={r['case']:r for r in read(base/'signs.csv')}
    ids={a.get('id'):a for a in v.doc.iter() if a.get('id')}
    for j in range(2):
        left=117+j*728
        xy=v.ticks(left,252,left+583,494,dx=39,gutter=28)
        B,H=v.ticks(left,656,left+583,850,dx=39,gutter=29)
        rows=[signs['S%03d'%(2+j+4*i)]for i in range(12)]
        for name in ['matched','matched_best']:
            v.curve(xy,[((i+1)/100,r[name])for i,r in enumerate(rows)])
        for i,row in enumerate(rows):
            bar=ids['gain-'+row['case']]
            delta=100*(float(row['matched_best'])/float(row['matched'])-1)
            v.measure((B((i+1)/100),H(max(0.,delta))),
                      float(bar.get('x'))+.5*float(bar.get('width')),float(bar.get('y')))
            need(abs(float(bar.get('y'))+float(bar.get('height'))-H(0))<EPS,'bar baseline')
    return out+[v.summary()]


def paths_illumination(root=ROOT):
    """Recover all 2-D plots from per-method outcomes and direct coordinates."""
    base=root/'mis/illumination'
    rows=read(base/'comparison.csv')
    fields=read(base/'distances.csv')
    get=lambda u,k:float(u[k])
    plane={(int(u['figure']),int(u['point']),u['scale'],u['law']):u for u in rows}
    near={(int(u['figure']),int(u['point']),u['scale'],u['mode']):u for u in fields}
    need(len(plane)==len(rows)==72 and len(fields)==len(near)==48,'illumination settings')
    dark,red,lav,blue='#006f60','#b3482a','#67448c','#315995'
    charts=[]
    for t in ('physical-15','physical-16','improvements','margins','phase','spread'):
        page=Page(base/(t+'.svg'))
        physics=t.startswith('physical')
        if physics:
            need('Two-leg plane wave' in page.text and 'path minus reference (dB)' in page.text,
                 t,'illumination sign')
        if t=='margins':need('Feasible MIS minus the upper bound' in page.text,t,'margin direction')
        if t in ('phase','spread'):
            need(('Phase only' if t=='phase'else 'Phase and relative spreading')in page.text,t,'spreading')
        indices=[(0,0),(1,0),(0,1),(1,1)] if physics else [(0,0),(0,1),(1,0),(1,1)]
        for r,col in indices:
            x,g=[(96,'archived'),(680,'declared')][col]
            y=(192,569)[r]
            f=int(t[-2:])if physics else 15+r
            area=page.ticks(x,y,x+435,y+219)
            label='Recovered gain'if g=='archived'else 'Single-PRI assumption'
            need(any(label in item for a,b,_,item in page.words if abs(a-x)<1 and abs(b-y+22)<1),t,'gain identity')
            values=[]
            for j in range(6):
                key=f,j,g
                p=plane[key+('path',)]
                xval=int(p['power_dBm']if f==15 else p['targets'])
                need(xval==(15+3*j if f==15 else j+1),t,'axis value')
                v=lambda name:get(p,name)
                after=lambda i:v(f'b{i}_after')
                mis=v('mis_after')
                if physics and r==0:
                    series=[after(0),after(2),after(1),mis]
                    spec=[(blue,1),(lav,0),(red,0),(dark,0)]
                elif physics:
                    series=[after(i)-get(plane[key+(law,)],f'b{i}_after')
                            for law in ('program','normal')for i in (1,2)]
                    spec=[(red,0),(lav,0),(red,1),(lav,1)]
                elif t=='improvements':
                    series=[mis-v('mis_before'),after(1)-v('b1_before'),after(2)-v('b2_before')]
                    spec=[(dark,0),(red,0),(lav,1)]
                elif t=='margins':
                    series=[mis-v(f'b{i}_upper')for i in (1,2,0)]
                    spec=[(red,0),(lav,0),(blue,1)]
                else:
                    d=near[key+(t,)]
                    series=[get(d,'mis_fixed')-mis,get(d,'mis')-mis]+[
                            get(d,f'b{i}_final')-after(i)for i in (1,2)]
                    spec=[(dark,1),(dark,0),(red,0),(lav,0)]
                values.append([(xval,num) for num in series])
            for sample,(color,dash) in zip(zip(*values),spec,strict=True):
                page.curve(area,sample,color,'7 5' if dash else 'none')
        charts.append(page.summary())
    return charts


def strict_routes(root=ROOT):
    folder=root/'mis/travel/joint/interval'
    p=Page(folder/'separation.svg')
    table={(int(t['figure']),t['mode']):t for t in read(folder/'summary.csv')}
    categories=['separated','weaker_command','equal_optima','open']
    colors=['#007566','#4277ab','#a2abbb','#e9ab4a']
    shapes=[z for z in p.doc.iter(NS+'rect')if z.get('fill','').lower()in colors][4:]
    count=0
    for i,n in enumerate([9,10,11]):
        for j,mode in enumerate(['free','locked_1','joint_1','locked_2','joint_2','locked_4','joint_4']):
            y=194+243*i+27*j
            record=table[n,mode]
            total=int(record['entries'])
            done=0
            for k,item in enumerate(categories):
                a=int(record[item])
                need((708+116*k,y,'middle',float(a))in p.values,'category count',n,mode,item)
                if a:
                    box=shapes[count];count+=1
                    need(box.get('fill').lower()==colors[k],'strict color',n,item)
                    p.measure((182+448*done/total,y-12),float(box.get('x')),float(box.get('y')))
                    p.measure((448*a/total,13),float(box.get('width')),float(box.get('height')))
                done+=a
            need(done==total,'balanced categories')
    need(count==len(shapes),'category geometry')
    q=Page(folder/'two-travel.svg')
    segments=[z for z in q.doc.iter(NS+'path') if z.get('stroke-width')=='2.8']
    need(len(segments)==6,'two-direction curves')
    ar=read(folder/'two-travel.csv')
    info={t['code']:t for t in read(folder/'two-directions.csv')}
    for i,(x,ident) in enumerate([(70,'1x64-1x{}-4'),(648,'8x8-{0}x{0}-2')]):
        X,Y=q.ticks(x,158,x+480,398,dx=13,gutter=24)
        for j,side in enumerate(([36,16,4],[6,4,2])[i]):
            label=ident.format(side)
            series=[row for row in ar if row['code']==label]
            a=segments[3*i+j]
            need(styles(a)==(['#007566','#3f5aaf','#bc5a23'][j],['none','10 4','2 3'][j]),'two direction legend')
            item=a.get('d')
            pos=re.findall(r'(?:M|H)([\d.]+) V?([\d.]+)',item)
            need(len(pos)==len(series)>0 and item.endswith(' H'+str(x+480)),label,'steps')
            for pair,t in zip(pos,series):
                q.measure((X(t['steps']),Y(t['lower'])),*map(float,pair))
            for h,key in enumerate(['beat_static','above_95_percent','within_margin']):
                target=info[label][key]
                need((x+71+162*j,563+32*h,'middle',target) in q.words,'travel threshold',label,key)
    return [p.summary(),q.summary()]


def bridge_charts(root=ROOT):
    d=root/'isac-kkt/bridge'
    p=Page(d/'effects.svg')
    schemes=('Rot+Rot','Rot+Fix','Fix+Rot','Fix+Fix')
    tests={ (int(v['b']),v['scheme'],v['method']):v for v in read(d/'paired.csv')if v['contrast']=='H-T'}
    bars=defaultdict(list)
    dots=defaultdict(list)
    for x,y,a in p.dots:
        if y>205:dots[(y,a.get('fill'))].append(x)
    for a in p.doc.iter(NS+'rect'):
        if a.get('width')=='9.00' and float(a.get('y'))>205:
            dots[(float(a.get('y'))+4.5,a.get('fill'))].append(float(a.get('x'))+4.5)
    for a in p.doc.iter(NS+'path'):
        m=re.fullmatch(r'M([.\d]+) ([.\d]+) L([.\d]+) ([.\d]+)',a.get('d',''))
        if m and a.get('stroke-width')=='2':
            x,y,u,v=map(float,m.groups())
            if y==v:
                bars[(y,a.get('stroke'))].append((x,u))
        m=re.fullmatch(r'M([.\d]+) ([.\d]+) l6 6 -6 6 -6 -6 Z',a.get('d',''))
        if m and float(m[2])+6>205:
            dots[(float(m[2])+6,a.get('fill'))].append(float(m[1]))
    # Infer each horizontal scale from its own printed numbers. Distinguish
    # both blue markers by panel, even when their ordinates coincide.
    for j,names in enumerate((('fixed','digital','align'),('cold','antithetic'))):
        def inside(x):return (x>700)==bool(j)
        axis=affine((v,x)for x,y,a,v in p.values if y==189 and inside(x))
        inks=('#AD4123','#2557A4','#006E63')if not j else ('#2557A4','#743991')
        for h,b in enumerate((2,0)):
            for k,name in enumerate(schemes):
                for i,rule in enumerate(names):
                    t=tests[b,name,rule]
                    mid=float(t['mean'])
                    half=2*float(t['se'])
                    y=272+298*h+64*k+16*(i-(len(names)-1)*.5)
                    key=(y,inks[i])
                    x,=[x for x in dots[key]if inside(x)]
                    (lo,hi),=[v for v in bars[key]if inside(v[0])]
                    for z,v in ((mid,x),(mid-half,lo),(mid+half,hi)):
                        p.measure((axis(z),y),v,y)
    need(sum(map(len,bars.values()))==sum(map(len,dots.values()))==40,'updates')
    results=[p.summary()]
    q=Page(d/'visibility.svg')
    labels={(a,b):s for a,b,_,s in q.words}
    pieces=defaultdict(list)
    for v in q.doc.iter(NS+'rect'):
        if float(v.get('height'))==13:
            pieces[float(v.get('y'))+7].append((float(v.get('x')),float(v.get('width')),v.get('fill')))
    stats={(int(v['b']),v['scheme'],v['contrast']):v for v in read(d/'activity.csv')}
    need(len(pieces)==16,'bar count')
    for h,b in enumerate((2,0)):
        for k,name in enumerate(schemes):
            for j,tag in enumerate(('H-T','T-H')):
                entry=stats[b,name,tag]
                y=212+273*h+59*k+22*j
                need(labels[158,y+5]==tag[0] and labels[40,y+15-22*j]==name,'pose')
                c=0
                row=iter(sorted(pieces[y]))
                for i,field in enumerate(('zero','one','two')):
                    size=int(entry[field])
                    need(int(labels[779+67*i,y+5])==size,'counts')
                    if size:
                        x,w,color=next(row)
                        need(color==('#BBC6CC','#6492B8','#006E63')[i],'visible code')
                        q.measure((205+5.18*c,5.18*size),x,w)
                    c+=size
                need(next(row,None)is None and c==100,'bar total')
                need(labels[1083,y+5]==entry['floor_count']+' / '+entry['two'],'separation')
    return results+[q.summary()]


def bridge_gains(root=ROOT):
    d=root/'isac-kkt/bridge/continuation'
    p=Page(d/'gains.svg')
    labels={(x,y):t for x,y,_,t in p.words}
    rects=[(float(a.get('x',0)),float(a.get('y',0)),float(a.get('width')),float(a.get('height')),a.get('fill'))
           for a in p.doc.iter(NS+'rect')]
    gains={(r['family'],r['stage'],r['cutoff']):r for r in read(d/'gains.csv')}
    trials=read(d/'selected.csv')
    need(len(gains)==21 and len(trials)==220,'complete trade-offs')
    columns={round(x+w/2,4):(y,h,c)for x,y,w,h,c in rects if w==24}
    need(len(columns)==sum(w==24 for x,y,w,h,c in rects),'distinct columns')
    for j,tag in enumerate(('cold','restart')):
        left=85+611*j
        axis=affine(((z,y-5)for x,y,a,z in p.values if a=='end'and x==left-36),-1)
        controls=[v for v in trials if int(v['family'])==j]
        for stage,offset,ink in ([('matched',-15,'#385390')]if j else [])+[('extra',15*j,'#006C68')]:
            key='matched_'if stage=='matched'else'rescue_'
            def delta(r,m):
                return float(r[key+m])-float(r['initial_'+m])
            for i in range(7):
                x=left+81*i
                cutoff=labels[x,452]
                need(float(cutoff)==10.**(i-6),'threshold scale')
                v=gains[tag,stage,cutoff]
                accepted=[r for r in controls if delta(r,'utility')>float(cutoff)]
                n=len(accepted)
                need(int(v['improved'])==n,'gain group')
                if n:
                    y,h,c=columns.pop(x+offset)
                    need(c==ink,'budget color')
                    p.measure((axis(n),axis(0)),y,y+h)
                (y,z),=[(y,z)for u,y,a,z in p.values if u==x+offset and 155<y<437]
                need(z==n,'printed value')
                p.measure((axis(n),x+offset),y+7,x+offset)
                if stage=='extra'and i==0:
                    lo=sum(delta(r,'rate') < -1e-6 for r in accepted)
                    hi=sum(delta(r,'nmse') > 1e-6 for r in accepted)
                    pieces=iter(sorted((x,w,c)for x,y,w,h,c in rects if y==608+49*j and h==22))
                    m=0
                    for k,count in enumerate((lo,hi,n-lo-hi)):
                        need(int(labels[925+111*k,624+49*j])==count,'breakdown')
                        x,w,c=next(pieces)
                        need(c==('#B34A24','#72448E','#006C68')[k],'loss type')
                        p.measure((258+578*m/n,578*count/n),x,w)
                        m+=count
                    need(next(pieces,None)is None,'strip')
    need(not columns,'all columns')
    return [p.summary()]


def hardware(root=ROOT):
    from fractions import Fraction as F
    import decimal
    d=root/'mis/illumination/ceiling/comparison'
    t=Page(d/'hardware.svg')
    rows={(r['model'],r['coefficient'],int(r['bits']),int(r['figure']),int(r['point'])):r
          for r in read(d/'winners.csv')}
    words={(x,y):s for x,y,_,s in t.words}
    boxes=[v for v in t.doc.iter(NS+'rect')if v.get('height')=='36']
    need(len(rows)==len(boxes)==144,'complete hardware map')
    models=('planar','phase','spread')
    for j,b in enumerate(boxes):
        row,col=divmod(j,12)
        y=269+166*(row//3)+40*(row%3)
        x=336+92*col+(25 if col>=6 else 0)
        t.measure((x,y),float(b.get('x'))+float(b.get('width'))/2,float(b.get('y'))+18)
        label,number=words[x,y+6].split()
        r=rows[models[row%3],('declared','archived')[row//3%2],1+row//6,15+col//6,col%6]
        need(words[x,212]==r['dBm' if col<6 else 'targets'],'hardware axes')
        symbol,color=('M','#DCF1EB')if r['winner']=='MIS'else('E','#FAE8DE')
        need(label==symbol and b.get('fill')==color,'color and winner')
        true=100*(F(r['feasible_lower'])/F(r['other_upper'])-1)
        z=F(number)
        step=F(1,10**len(number.split('.')[1]))
        need(0<z<=true<z+step and step in (F(1,10),F(1,100),F(1,1000)),'directed rounding')
    p=Page(d/'guarantee.svg')
    pcs=[v for v in p.doc.iter(NS+'rect')if v.get('height')=='16']
    bars=[v for v in p.doc.iter(NS+'rect')if v.get('height')=='5']
    need(len(pcs)==12 and len(bars)==6,'hardware endpoints')
    labels={(x,y):v for x,y,_,v in p.words}
    attained={r['model']:r for r in read(d.parent/'priced/attained.csv')}
    for h,(base,field)in enumerate(((219,'mis_dB_lo'),(570,'mis_ceiling_dB'))):
        axis=affine((v,x)for x,y,_,v in p.values if y==base+216)
        for j,m in enumerate(models):
            a=attained[m]
            y=base+32+65*j
            v=bars[h*3+j]
            left=axis(float(a[field]))
            right=axis(float(a['ris2_dB_lo']))
            p.measure((left,right-left),float(v.get('x')),float(v.get('width')))
            for k,u in enumerate((left,right)):
                z=pcs[6*h+2*j+k]
                need(z.get('fill')==('#00665C','#924025')[k],'legend')
                p.measure((u,y),float(z.get('x'))+6,float(z.get('y'))+8)
            msg=labels[1202,y+6]
            if h:
                val=F(msg.split()[1])
                need(msg.startswith('≥ ')and 0<val<=F(a['guaranteed_dB_floor'])<val+F(1,100000),'strict gap')
            else:
                need(msg==f"{decimal.Decimal(a['attained_dB_lo']):.5f} dB",'observed gap')
    return [t.summary(),p.summary()]


def risk_budget(root=ROOT):
    """Calibrate log axes, decode each symbol and check paired error bars."""
    d=root/'hotspot/risk-target'
    p=Page(d/'sensitivity.svg')
    src=read(d/'frames.csv')
    q={(r['rule'],int(r['db']),int(r['U']),r['method']):r for r in src}
    methods=('NoRIS','TwoStage','AO')
    colors=('#637689','#b44f29','#007968')
    streams=[t for t in p.doc.iter() if t.get('stroke')in colors or t.get('fill')in colors
             if t.tag in {NS+s for s in ('line','rect','path','circle')}]
    need(len(q)==len(src)==108 and len(streams)==3+108*4,'marker or whisker count')
    def marker(t,j):
        need(t.get('fill')==colors[j] and t.tag==NS+('rect','path','circle')[j],'risk series')
        if j==0:
            need(t.get('width')==t.get('height')=='8','square dimensions')
            return float(t.get('x'))+4,float(t.get('y'))+4
        if j==1:
            m=re.fullmatch(r'M([0-9.]+),([0-9.]+) l5,10 h-10 Z',t.get('d'))
            need(m,'triangle orientation')
            return float(m[1]),float(m[2])+6
        need(t.get('r')=='4.5','circle dimensions')
        return float(t.get('cx')),float(t.get('cy'))
    words={(x,y):s for x,y,anchor,s in p.words}
    for j,legend in enumerate(('Direct','Two-stage','AO')):
        a,b=marker(streams[j],j)
        need(words.get((a+14,b+6))==legend,'risk legend')
    blocks=iter(streams[3:])
    for row,rule in enumerate(('Individual','Frame')):
        top=157+row*300
        need(rule in words[39,top-48],'risk assignment')
        for col,db in enumerate((0,10,20)):
            left=100+369*col
            need(words[left+135,top-13]==f'{db} dB satellite factor','link factor')
            xx=affine((v,x)for x,y,anchor,v in p.values
                      if y==top+211 and left<=x<=left+277 and anchor=='middle')
            yy=affine(((math.log10(v),y-5)for x,y,anchor,v in p.values
                      if x==left-8 and top<=y<top+199 and anchor=='end'),-1)
            for u in range(1,7):
                for j,name in enumerate(methods):
                    r=q.pop((rule,db,u,name))
                    mean=float(r['limit_minus_goal'])
                    err=1.96*float(r['limit_minus_goal_se'])
                    need(int(r['draws'])==1000 and mean>err>=0,'paired gain')
                    need(abs(float(r['limit_lo_rate'])-float(r['goal_lo_rate'])-mean)<1e-12,'paired means')
                    x=xx(u)+10*(j-1)
                    a=yy(math.log10(mean-err))
                    b=yy(math.log10(mean+err))
                    for start,end in [((x,a),(x,b)),((x-2,a),(x+2,a)),((x-2,b),(x+2,b))]:
                        t=next(blocks)
                        need(t.tag==NS+'line' and t.get('stroke')==colors[j],'whisker')
                        for k,point in zip(('1','2'),(start,end),strict=True):
                            p.measure(point,float(t.get('x'+k)),float(t.get('y'+k)))
                    p.measure((x,yy(math.log10(mean))),*marker(next(blocks),j))
    need(not q and next(blocks,None)is None,'all risk panels')
    return [p.summary()]


def phase_stops(root=ROOT):
    d=root/'coop/spherical/pool/finish/matching-bound/continuation'
    p=Page(d/'stops.svg')
    rows={(r['id'],r['mask']):r for r in read(d/'starts.csv')}
    xx=affine((math.log10(v),x)for x,y,a,v in p.values if y==574)
    yy=affine(((math.log10(v),y-5)for x,y,a,v in p.values if x==92),-1)
    expected=(xx(math.log10(5.e-8)),yy(math.log10(5.e-8)))
    gates=[z for z in p.doc.iter(NS+'line')if z.get('stroke')=='#773150']
    need(len(gates)==2,'two identical cutoffs')
    for tag in ('1','2'):
        p.measure(expected,float(gates[0].get('x'+tag)),float(gates[1].get('y'+tag)))
    labels={(x,y):s for x,y,_,s in p.words}
    tally=[[0,0,0]for _ in range(3)]
    need(len(rows)==len(p.dots)==360,'sign search starts')
    for x,y,obj in p.dots:
        title=obj.find(NS+'title').text
        match=re.fullmatch(r'([MS][0-9]{3}) mask ([0-9]+) \| status ([012])',title)
        need(match,title)
        r=rows.pop((match[1],match[2]))
        k=int(match[3])
        need(k==int(r['status'])and obj.get('fill')==('#007d82','#bd500b','#5c42a8')[k],'status code')
        a,b=float(r['returned_grad']),float(r['post_grad'])
        p.measure((xx(math.log10(a)),yy(math.log10(b))),x,y)
        for j,yes in enumerate((True,a<=5.e-8,b<=5.e-8)):
            tally[k][j]+=int(yes)
    for j,row in enumerate(tally):
        need(row==[int(labels[x,214+j*34])for x in (792,906,1030)],'initial vs continued')
    return [p.summary()]


def inspect(root=ROOT,names=('risk_budget','phase_stops','hardware','bridge_gains','bridge_charts','strict_routes','paths_illumination','mr_bounds','limited_routes','linked_angles','unknown_pitch','active','prices','finished','balanced','matched','combined','pooled','aperture','ma','fullgrid','placement','inverse','multi','isac','final_isac','joint','received','rounds','service','windows','commands','extension','coop','wave','spherical','clock9','mount','hotspot','pitch','fairness','menu_cost','comm','sense','gain','linear','offset')):
    functions={'risk_budget':risk_budget,'phase_stops':phase_stops,'hardware':hardware,'bridge_gains':bridge_gains,'bridge_charts':bridge_charts,'strict_routes':strict_routes,'paths_illumination':paths_illumination,'mr_bounds':mr_bounds,'limited_routes':limited_routes,'linked_angles':linked_angles,'unknown_pitch':unknown_pitch,'active':active,'prices':prices,'finished':finished,'balanced':balanced,'matched':matched,'pooled':pooled,'combined':combined,'aperture':aperture,'rounds':rounds,'mount':mount,'multi':multi,'received':received,'inverse':inverse,'placement':placement,'ma':ma,'fullgrid':fullgrid,'isac':isac,'final_isac':final_isac,'joint':joint,'service':service,'extension':extension,'windows':windows,'commands':commands,'coop':coop,'wave':wave,'spherical':spherical,'clock9':clock9,'hotspot':hotspot,'pitch':pitch,'fairness':fairness,'menu_cost':menu_cost,'comm':comm,'sense':sense,'gain':gain_charts,'linear':linear_charts,'offset':offset}
    return {name:functions[name](root)for name in names}


if __name__ == '__main__':
    import argparse
    mapping={'two-timescale-ma':['aperture','multi','inverse','placement','ma','fullgrid'], 'rotatable-isac':['bridge_gains','bridge_charts','linked_angles','active','combined','rounds','received','isac','final_isac','joint','service','windows','commands','extension'], 'cooperative-satcom':['phase_stops','mr_bounds','prices','finished','balanced','matched','pooled','mount','coop','wave','spherical','clock9'],
             'hotspot-satcom':['risk_budget','unknown_pitch','hotspot','pitch','fairness','menu_cost'], 'mis-communications':['strict_routes','limited_routes','comm'], 'mis-sensing':['hardware','paths_illumination','sense','gain','linear','offset']}
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--paper',choices=sorted(mapping))
    selected=parser.parse_args().paper
    recorded=read(Path(__file__).with_name('geometry.csv'))
    lookup={s['group']:s for s in recorded}
    group_rows=[(k,g)for k,groups in mapping.items()for g in groups]
    need(len(lookup)==len(recorded)==len(group_rows) and
         set(group_rows)=={(t['paper'],t['group'])for t in recorded},'group coverage')
    data=inspect(names=mapping[selected])if selected else inspect()
    need(set(data)==(set(mapping[selected]) if selected else set(lookup)),'selected chart groups')
    for name,items in data.items():
        actual=(len(items),sum(z['coordinates']for z in items),
                sum(z.get('physical_map_cells',0)for z in items))
        expected=tuple(int(lookup[name][k])for k in ('charts','coordinate_checks','field_samples'))
        need(actual==expected,'chart coverage',name,actual,expected)
        print(name,len(items),'charts,',sum(z['coordinates'] for z in items),
              'coordinates,',sum(z.get('physical_map_cells',0) for z in items),'field samples,',
              'max coordinate error (pixels)',max(z['largest_pixel_error']for z in items))
