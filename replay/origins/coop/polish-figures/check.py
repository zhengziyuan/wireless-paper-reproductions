"""Verify the actual SVG geometry and summaries against the primary and refined six-user states."""
import argparse
from copy import deepcopy
import csv
import io
import json
import math
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
NS = '{http://www.w3.org/2000/svg}'
POLICIES = [('ap','AP-AO'), ('s','MR-S-TS'), ('tts','MR-TTS-TS')]
OLD, NEW, SAME, ALL = '#657989','#006856','#184f84','#96cdc6'
TOL = .002  # SVG units. The file prints four fractional digits.


def require(ok,*why):
    if not ok:
        raise ValueError(why)


def read_csv(path):
    with path.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def near(a,b):
    return math.isclose(float(a),float(b),rel_tol=2.e-11,abs_tol=2.e-10)


def bottom(r):
    """Replay the minimum from the six user entries at a saved endpoint."""
    need = min(r['sinr'])
    require(len(r['sinr'])==6 and need>0 and near(need,r['value']),'weakest user')
    return need


def reference(fig):
    """Use full endpoint records, independently of the table read by the drawing script."""
    folder = HERE.parent
    curves = {(r['case'],r['scheme']):r for r in read_csv(folder/'propagation/curves.csv')
              if int(r['figure'])==fig}
    earlier = {(r['case'],r['method']):r for r in read_csv(folder/'propagation/adjacent.csv')
               if int(r['figure'])==fig}
    expected = []
    for j in range(12):
        tag = f'M{(35 if fig==4 else 55)+j:03d}'
        x = (j+1)*.01
        line = dict(figure=fig,case=tag,limit=x,leo_db=20 if fig==4 else 0)
        for k,method in POLICIES:
            c,a = curves[tag,method],earlier[tag,method]
            raw = json.loads((folder/'polish'/'records'/f'{tag}-{method}.json').read_bytes())
            anchor = raw['settings']
            require(raw['figure']==fig and raw['case']==tag and raw['method']==method and
                    anchor['ground_db']==10 and anchor['signed'] and anchor['power']==50 and
                    anchor['leo_db']==line['leo_db'] and near(anchor['limit'],x) and
                    anchor['cells']==25 and not anchor['single'] and near(c['x'],x),'model settings')
            before = min(float(c[f'sinr_{i}']) for i in range(1,7))
            paths = raw['paths']
            own = bottom(paths['own']['end'])
            chosen = paths[raw['selected']]
            e = chosen['end']
            after = bottom(e)
            passed = e['gradient_inf']<=5.e-8 and (k!='ap' or e['ap_max_block']<=5.e-6)
            require(passed==e['balanced']==(chosen['stop']=='gradient') and chosen['stop'] in
                    ('gradient','backtrack'),'stopping classification')
            require(max(e['power'])<=50+1.e-7 and e['gt']<=x+1.e-8 and
                    -1.e-9<=e['gap']<=2.e-7,'refined budgets')
            require(near(before,bottom(paths['own']['start'])) and near(before,a['fresh']) and
                    near(after,max(bottom(z['end']) for z in paths.values())),'selected value')
            if k=='ap':
                carry = min(float(a[f'sinr_{i}']) for i in range(1,7))
                require(near(carry,bottom(paths.get('neighbor',paths['own'])['start'])) and
                        a['selected_phase']==raw['retained_source'],'phase transfer')
                line.update(ap_retained=carry,ap_prior=a['selected_phase'],
                            ap_gain=after-before,ap_added=after-carry)
            line[k+'_before'] = before
            line[k+'_after'] = after
            line[k+'_own'] = own
            line[k+'_pct'] = (after/before-1)*100
            line[k+'_own_pct'] = (own/before-1)*100
            line[k+'_pass'] = int(passed)
        line['gap_before'] = line['s_before']-line['tts_before']
        line['gap_after'] = line['s_after']-line['tts_after']
        line['changed'] = int((line['gap_before']>0)!=(line['gap_after']>0))
        expected.append(line)
    return expected


def table(text,expected):
    matrix = list(csv.reader(io.StringIO(text)))
    header = matrix[0]
    require(len(matrix)==13 and len(header)==len(set(header)) and set(header)==set(expected[0]),'table keys')
    for row,values in zip(matrix[1:],expected,strict=True):
        for k,v in zip(header,row,strict=True):
            q = values[k]
            require(v==q if isinstance(q,str) else near(v,q),'table value',k,v,q)
    return len(header)*12


def children(node,tag):
    return node.findall(NS+tag)


def color_key(line,stroke,dash='none'):
    require(line.get('stroke')==stroke and line.get('stroke-dasharray','none')==dash,
            'series style',stroke,dash)


def points(node):
    return [tuple(map(float,s.split(','))) for s in node.get('points').split()]


def tick_map(ticks,sign):
    """Recover the data-to-page transform just from the printed values."""
    pairs = sorted(ticks)
    require(len(pairs)>=2,'ticks')
    (a,b),(c,d) = pairs[0],pairs[-1]
    slope = (d-b)/(c-a)
    require(sign*slope>0,'axis orientation')
    project = lambda n:b+(n-a)*slope
    require(all(abs(project(t)-z)<TOL for t,z in pairs),'nonlinear tick spacing')
    return project


class Chart:
    def __init__(self,fig,source,rows):
        self.f = fig
        self.rows = rows
        root = ET.fromstring(source)
        require(root.tag==NS+'svg' and root.get('viewBox')=='0 0 1440 1160' and
                root.get('width')=='1440' and root.get('height')=='1160','viewport')
        allowed = {NS+s for s in ('svg','title','desc','rect','g','line','circle','text','polyline')}
        for e in root.iter():
            require(e.tag in allowed and not any(q.startswith('on') or 'href' in q or
                    q in ('transform','opacity','style','display','visibility') or 'url(' in v
                    for q,v in e.attrib.items()),'restricted vector elements')
        groups = children(root,'g')
        self.group = {e.get('id'):e for e in groups}
        require(len(groups)==len(self.group)==11,'panel count')
        require(len(list(root.iter(NS+'polyline')))==11 and len(list(root.iter(NS+'circle')))==137,
                'unexpected traces or circles')
        self.labels = {(float(e.get('x')),float(e.get('y'))):e.text for e in root.iter(NS+'text')}
        require(len(self.labels)==len(list(root.iter(NS+'text'))),'overprinted label position')
        self.worst = 0.
        self.vertices = self.centers = self.bars = self.tick_count = self.measures = 0

    def close(self,got,expected):
        d = abs(float(got)-float(expected))
        require(d<TOL,'SVG distance',got,expected,d)
        self.worst = max(self.worst,d)

    def label(self,x,y,expected):
        require(self.labels.get((x,y))==expected,'visible text',x,y,expected,self.labels.get((x,y)))
        self.measures += 1

    def calibration(self,name,levels):
        node = self.group[name]
        words = children(node,'text')
        tx = [(float(t.text),float(t.get('x'))) for t in words if t.get('text-anchor')=='middle']
        ty = [(float(t.text),float(t.get('y'))-5.) for t in words if t.get('text-anchor')=='end']
        require(len(tx)==12 and [round(a*100) for a,_ in tx]==list(range(1,13)) and
                all(near(a,(i+1)/100) for i,(a,_) in enumerate(tx)),'limit labels')
        require(len(ty)==len(levels) and all(near(a,b) for (a,_),b in zip(ty,levels)),'vertical scale')
        x,y = tick_map(tx,1),tick_map(ty,-1)
        lines = children(node,'line')
        require(len(lines)==len(tx)+len(ty)==len(words),'grid coverage')
        for line,(_,u) in zip(lines[:12],tx,strict=True):
            for k in ('x1','x2'):
                self.close(line.get(k),u)
            self.close(line.get('y1'),y(levels[-1]))
            self.close(line.get('y2'),y(levels[0]))
        for line,(_,v) in zip(lines[12:],ty,strict=True):
            for k in ('y1','y2'):
                self.close(line.get(k),v)
            self.close(line.get('x1'),x(.01))
            self.close(line.get('x2'),x(.12))
        self.tick_count += len(words)
        return node,x,y

    def trace(self,line,dots,x,y,key,color,ring):
        color_key(line,color,'6 5' if ring else 'none')
        points_ = points(line)
        require(len(points_)==len(dots)==12,'sample count',key)
        for row,(u,v),dot in zip(self.rows,points_,dots,strict=True):
            target = (x(row['limit']),y(row[key]))
            self.close(u,target[0])
            self.close(v,target[1])
            self.vertices += 1
            self.close(dot.get('cx'),target[0])
            self.close(dot.get('cy'),target[1])
            require(dot.get('fill')==('#ffffff' if ring else color) and
                    dot.get('stroke')==(color if ring else '#ffffff') and
                    float(dot.get('r'))==(5.5 if ring else 3.8),'marker style')
            self.centers += 1

    def pair(self,name,levels,before,after):
        panel,x,y = self.calibration(name,levels)
        lines = children(panel,'polyline')
        dots = children(panel,'circle')
        require((len(lines),len(dots))==(2,24),'pairing')
        self.trace(lines[0],dots[:12],x,y,before,OLD,True)
        self.trace(lines[1],dots[12:],x,y,after,NEW,False)
        if name=='gap':
            rects = children(panel,'rect')
            require(len(rects)==2,'gap highlights')
            for element,limit in zip(rects,(.05,.08)):
                self.close(float(element.get('x'))+float(element.get('width'))/2,x(limit))
                self.close(element.get('y'),y(levels[-1]))
                self.close(element.get('height'),y(levels[0])-y(levels[-1]))
                require(element.get('fill')=='#fff0d6','shading')

    def gain(self,k,mid):
        if k=='ap':
            scale = [0,.3,.6,.9,1.2] if self.f==4 else [0,.1,.2,.3,.4]
        else:
            scale = [0,2,4,6,8] if self.f==4 else [0,.4,.8,1.2,1.6]
        node,x,y = self.calibration('gain-'+k,scale)
        bars = children(node,'rect')
        require(len(bars)==12,'gain samples')
        for r,bar in zip(self.rows,bars,strict=True):
            self.close(float(bar.get('x'))+float(bar.get('width'))*.5,x(r['limit']))
            self.close(bar.get('y'),y(r[k+'_pct']))
            self.close(float(bar.get('y'))+float(bar.get('height')),y(0))
            require(bar.get('fill')==ALL,'bar key')
            self.bars += 1
        [path] = children(node,'polyline')
        self.trace(path,children(node,'circle'),x,y,k+'_own_pct',SAME,False)
        ordered = sorted(r[k+'_pct'] for r in self.rows)
        avg = (ordered[5]+ordered[6])/2
        require(avg>=-1.e-10,'median gain sign')
        value = '< 0.00001%' if avg<=1.e-5 else ('+%.3f%%' if self.f==4 else '+%.4f%%')%avg
        self.label(mid,891,'Median gain  '+value)


    def captions(self):
        rows = self.rows
        for name in ('gap','level','gain'):
            group = self.group['legend-'+name]
            texts = [z.text for z in children(group,'text')]
            lines = children(group,'line')
            if name=='gain':
                require(texts==['All eligible starts','Original start only'] and
                        children(group,'rect')[0].get('fill')==ALL,'gain legend')
                color_key(lines[0],SAME)
            else:
                require(texts==['Original','Refined'],'phase legend')
                color_key(lines[0],OLD,'6 5')
                color_key(lines[1],NEW)
        self.label(42,43,f'FIGURE {self.f}    /    ADDITIONAL PHASE SEARCH')
        self.label(1398,43,f"COOPERATIVE DOWNLINK    /    LEO K = {rows[0]['leo_db']} dB")
        self.label(42,117,'Six users   ·   Three satellites, 50 W cap each   ·   25 phases per user'
                         '   ·   RIS-to-user K = 10 dB   ·   Spherical terminal link')
        changed = [r for r in rows if r['changed']]
        if self.f==4:
            require([r['case'] for r in changed]==['M039','M042'] and
                    all(r['gap_before']<0<r['gap_after'] for r in changed),'ranking changes')
            self.label(42,85,'MR-S overtakes MR-TTS at two sampled limits')
        else:
            require(not changed and all(r['tts_'+s]>max(r['ap_'+s],r['s_'+s])
                    for r in rows for s in ('before','after')),'MR-TTS leadership')
            self.label(42,85,'MR-TTS stays ahead at all twelve limits')
        self.label(86,175,'Minimum SINR gap, MR-S minus MR-TTS')
        self.label(493,486,'Protected-terminal interference limit / noise')
        self.label(86,560,'Minimum SINR across six users, linear scale')
        self.label(86,854,'Gain over the original (%)')
        for y,r in zip((237,266),(rows[4],rows[7])):
            self.label(1030,y,'%.2f'%r['limit'])
            self.label(1199,y,'%+.6f'%r['gap_before'])
            self.label(1380,y,'%+.6f'%r['gap_after'])
        self.label(962,318,'AP gains above 0.000001')
        self.label(1380,348,'After carryover')
        events = [r for r in rows if r['ap_gain']>1.e-6]
        require(len(events)==(1 if self.f==4 else 2),'AP count')
        for n,r in enumerate(events):
            require(r['ap_prior']<r['case'],'tighter AP origin')
            y = 377+29*n
            self.label(1030,y,'%.2f'%r['limit'])
            self.label(1199,y,'%.7f'%r['ap_gain'])
            self.label(1380,y,'%.8f'%r['ap_added'])
        passed = sum(r[p+'_pass'] for r in rows for p,_ in POLICIES)
        self.label(43,1144,f'{passed} of 36 best scores passed the angular stopping tests. '
                   'All feasible winners are shown, including any that stopped at the backtracking limit.')
        return dict(reversals=[r['limit'] for r in changed],large_ap=[r['limit'] for r in events],
                    passed=passed)

    def audit(self):
        gap = [-.04,0,.04,.08,.12] if self.f==4 else [-1,-.8,-.6,-.4,-.2,0]
        self.pair('gap',gap,'gap_before','gap_after')
        titles = ['AP   /   Adaptive precoding','MR-S   /   Mean channel','MR-TTS   /   Instantaneous channel']
        for (k,_),mid,title in zip(POLICIES,[275,737,1199],titles,strict=True):
            self.label(mid,600,title)
            self.pair('level-'+k,[0,3,6,9,12,15] if self.f==4 else [0,1,2,3,4],k+'_before',k+'_after')
            self.gain(k,mid)
        result = self.captions()
        require((self.vertices,self.centers,self.bars)==(132,132,36),'plotted samples')
        return dict(figure=self.f,profiles=36,ticks=self.tick_count,vertices=self.vertices,
                    markers=self.centers,bars=self.bars,labels=self.measures,
                    max_pixel_error=round(self.worst,9),**result)


def controls(source,table_text,rows):
    """Negative controls on temporary in-memory copies only."""
    root = ET.fromstring(source)

    def point(svg):
        node = next(svg.iter(NS+'polyline'))
        pairs = points(node)
        a,b = pairs[4]
        pairs[4] = a,b+.2
        node.set('points',' '.join(f'{u},{v}' for u,v in pairs))

    def legend(svg):
        next(svg.iter(NS+'polyline')).set('stroke',NEW)

    def bar(svg):
        panel = next(n for n in children(svg,'g') if n.get('id')=='gain-ap')
        b = children(panel,'rect')[3]
        b.set('height',str(float(b.get('height'))+1.))

    def printed(svg):
        text = next(t for t in svg.iter(NS+'text') if t.text.startswith('Median gain'))
        text.text = 'Median gain  +20%'

    for mutate,reason in ((point,'SVG distance'),(legend,'series style'),
                          (bar,'SVG distance'),(printed,'visible text')):
        copy = deepcopy(root)
        mutate(copy)
        try:
            Chart(4,ET.tostring(copy),rows).audit()
        except ValueError as exc:
            require(reason in str(exc),'wrong control',exc)
        else:
            raise ValueError('failed to reject altered SVG')
    matrix = list(csv.reader(io.StringIO(table_text)))
    matrix[5][matrix[0].index('gap_after')] = '-1'
    stream = io.StringIO()
    csv.writer(stream).writerows(matrix)
    try:
        table(stream.getvalue(),rows)
    except ValueError as exc:
        require('table value' in str(exc),'negative table control')
    else:
        raise ValueError('altered comparison table accepted')
    return 5


def verify(files):
    report = []
    for fig in (4,5):
        s = files[f'figure-{fig:02d}.svg']
        t = files[f'figure-{fig:02d}.csv']
        expected = reference(fig)
        result = Chart(fig,s,expected).audit()
        result['table_fields'] = table(t,expected)
        report.append(result)
        if fig==4:
            tests = controls(s,t,expected)
    return dict(pages=report,rejected_controls=tests)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,default=HERE)
    args = parser.parse_args()
    names = ('figure-04.svg','figure-05.svg','figure-04.csv','figure-05.csv')
    data = {name:(args.folder/name).read_text(encoding='utf8') for name in names}
    print(json.dumps(verify(data),indent=2,allow_nan=False))
