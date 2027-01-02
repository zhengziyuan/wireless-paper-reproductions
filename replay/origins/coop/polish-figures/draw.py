"""Rebuild the paired cooperative phase-search charts using only a released numerical table."""
import argparse
import csv
from html import escape
import io
import math
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
TABLE = HERE.parent/'polish'/'results.csv'
POLICIES = dict(ap='AP-AO', s='MR-S-TS', tts='MR-TTS-TS')
TITLES = dict(ap='AP   /   Adaptive precoding', s='MR-S   /   Mean channel',
              tts='MR-TTS   /   Instantaneous channel')
INK, GRAY, OLD, NEW = '#122f40','#475e6c','#657989','#006856'
GRID, RULE, BLUE, SKY = '#dce6ea','#aebfc8','#184f84','#96cdc6'
OCHRE, SAND, WHITE = '#9b471d','#fff0d6','#ffffff'
EPS = 1.e-6


def need(ok, message):
    if not ok:
        raise ValueError(message)


def comparison(figure):
    """Pair identical limits and preserve the realized, selectable minimum SINR."""
    with TABLE.open(encoding='utf-8',newline='') as stream:
        data = [r for r in csv.DictReader(stream) if int(r['figure']) == figure]
    lookup = {(float(r['limit']),r['method']): r for r in data}
    need(len(data)==len(lookup)==36, 'figure coverage')
    rows = []
    for j in range(1,13):
        x = j/100
        tag = lookup[x,'AP-AO']['case']
        row = dict(figure=figure,case=tag,limit=x,leo_db=20 if figure==4 else 0)
        for p,method in POLICIES.items():
            a = lookup[x,method]
            main = float(a['main'])
            own = float(a['primary_refined'])
            final = float(a['selected'])
            need(tag==a['case'] and 0<main<=own+1.e-9 and own<=final+1.e-9, 'phase search')
            need(abs(min(float(a[f'sinr_{u}']) for u in range(1,7))-final)<1.e-9, 'weakest user')
            need(a['selected_pass'] in ('True','False'), 'stopping test')
            if p=='ap':
                row.update(ap_retained=float(a['retained']),ap_prior=a['retained_from'],
                           ap_gain=final-main,ap_added=final-float(a['retained']))
            row[p+'_before'] = main
            row[p+'_after'] = final
            row[p+'_own'] = own
            row[p+'_pct'] = 100.*(final-main)/main
            row[p+'_own_pct'] = 100.*(own-main)/main
            row[p+'_pass'] = int(a['selected_pass']=='True')
        for stage in ('before','after'):
            row['gap_'+stage] = row['s_'+stage]-row['tts_'+stage]
        a,b = row['gap_before'],row['gap_after']
        need(min(abs(a),abs(b))>EPS, 'ambiguous MR ordering')
        row['changed'] = int(a*b<0)
        rows.append(row)
    need([r['limit'] for r in rows if r['changed']]==([.05,.08] if figure==4 else []),
         'review the ordering caption')
    need(figure==4 or all(max(r['gap_before'],r['gap_after'])<0 for r in rows),
         'review the second caption')
    return rows


def wide_csv(rows):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream,list(rows[0]),lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k:format(z,'.15g') if isinstance(z,float) else z for k,z in row.items()})
    return stream.getvalue()


def number(value):
    return f'{value:.4f}'.rstrip('0').rstrip('.') or '0'


class Page:
    def __init__(self,title,desc):
        self.lines = [
            '<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="1160" viewBox="0 0 1440 1160" '
            'role="img" aria-labelledby="heading details" font-family="Segoe UI, Arial, sans-serif" '
            'stroke-linejoin="round" stroke-linecap="round">',
            f'<title id="heading">{escape(title)}</title>',
            f'<desc id="details">{escape(desc)}</desc>']

    def finish(self):
        return '\n'.join(self.lines+['</svg>',''])

    def start(self,key):
        self.lines.append(f'<g id="{key}">')

    def end(self):
        self.lines.append('</g>')

    def rect(self,x,y,w,h,color,rounding=0):
        need(w>=0 and h>=0,'rectangle extent')
        self.lines.append(f'<rect x="{x:.4f}" y="{y:.4f}" width="{w:.4f}" height="{h:.4f}" '
                          f'fill="{color}" rx="{rounding}"/>')

    def text(self,x,y,text,size=16,color=INK,bold=False,anchor='start'):
        self.lines.append(f'<text x="{x:.4f}" y="{y:.4f}" font-size="{size}" fill="{color}" '
                          f'font-weight="{700 if bold else 400}" text-anchor="{anchor}">{escape(text)}</text>')

    def line(self,x1,y1,x2,y2,color=GRID,width=1,dashed=False):
        dash = ' stroke-dasharray="6 5"' if dashed else ''
        self.lines.append(f'<line x1="{x1:.4f}" y1="{y1:.4f}" x2="{x2:.4f}" y2="{y2:.4f}" '
                          f'stroke="{color}" stroke-width="{width}"{dash}/>')

    def curve(self,points,color,dashed=False):
        dash = ' stroke-dasharray="6 5"' if dashed else ''
        coords = ' '.join(f'{x:.4f},{y:.4f}' for x,y in points)
        self.lines.append(f'<polyline points="{coords}" stroke="{color}" fill="none" '
                          f'stroke-width="{2.2 if dashed else 2.6}"{dash}/>')

    def dot(self,x,y,color,open_ring=False):
        edge = color if open_ring else WHITE
        fill = WHITE if open_ring else color
        self.lines.append(f'<circle cx="{x:.4f}" cy="{y:.4f}" r="{5.5 if open_ring else 3.8}" '
                          f'stroke="{edge}" stroke-width="{1.8 if open_ring else 1.1}" fill="{fill}"/>')


def legend(page,name,x,y,relative=False):
    page.start('legend-'+name)
    if relative:
        page.rect(x,y-6,26,13,SKY)
        page.text(x+37,y+6,'All eligible starts',16,INK,True)
        x += 202
        page.line(x,y,x+36,y,BLUE,2.6)
        page.dot(x+18,y,BLUE)
        page.text(x+47,y+6,'Original start only',16,INK,True)
    else:
        for offset,label,color,ring in ((0,'Original',OLD,True),(145,'Refined',NEW,False)):
            a = x+offset
            page.line(a,y,a+38,y,color,2.4,ring)
            page.dot(a+19,y,color,ring)
            page.text(a+50,y+6,label,16,color,True)
    page.end()


def axis(page,name,left,right,top,bottom,levels,paired=False):
    """Return the coordinate maps, including explicitly printed horizontal and vertical ticks."""
    page.start(name)
    X = lambda v:left+(right-left)*(v-.01)/.11
    Y = lambda v:bottom-(bottom-top)*(v-levels[0])/(levels[-1]-levels[0])
    if paired:
        for v in (.05,.08):
            page.rect(X(v)-17,top,34,bottom-top,SAND)
    for i in range(1,13):
        x = X(i/100)
        page.line(x,top,x,bottom,'#e8eff1')
        page.text(x,bottom+24,f'{i/100:.2f}',16 if paired else 14,GRAY,False,'middle')
    for v in levels:
        y = Y(v)
        page.line(left,y,right,y,GRAY if v==0 else GRID,1.5 if v==0 else 1)
        page.text(left-13,y+5,number(v),15,GRAY,False,'end')

    def coords(rows,key):
        need(all(math.isfinite(r[key]) and levels[0]-1.e-9<=r[key]<=levels[-1]+1.e-9 for r in rows),
             f'review {key} scale')
        return [(X(r['limit']),Y(r[key])) for r in rows]
    return coords


def overlay(page,rows,coords,old,new):
    base = coords(rows,old)
    after = coords(rows,new)
    page.curve(base,OLD,True)
    page.curve(after,NEW)
    for x,y in base:
        page.dot(x,y,OLD,True)
    for x,y in after:
        page.dot(x,y,NEW)
    page.end()


def ranking(page,figure,rows):
    page.rect(30,138,890,368,WHITE,9)
    page.text(53,175,'A',21,NEW,True)
    page.text(86,175,'Minimum SINR gap, MR-S minus MR-TTS',21,INK,True)
    legend(page,'gap',623,169)
    levels = [-.04,0,.04,.08,.12] if figure==4 else [-1,-.8,-.6,-.4,-.2,0]
    coords = axis(page,'gap',113,872,212,430,levels,True)
    overlay(page,rows,coords,'gap_before','gap_after')
    page.text(493,486,'Protected-terminal interference limit / noise',17,INK,True,'middle')
    page.text(139,244,'Positive favors MR-S' if figure==4 else 'Negative favors MR-TTS',15,GRAY,True)
    if figure==4:
        page.text(139,418,'Negative favors MR-TTS',15,GRAY,True)

    page.start('examples')
    page.rect(938,138,472,368,WHITE,9)
    page.text(962,175,'MR gap at the two shaded limits',20,INK,True)
    for x,s in zip((1030,1199,1380),('Limit','Original','Refined')):
        page.text(x,208,s,15,GRAY,True,'end')
    for j,row in enumerate((rows[4],rows[7])):
        y = 237+29*j
        page.text(1030,y,f"{row['limit']:.2f}",18,INK,True,'end')
        for x,k,color in ((1199,'gap_before',OLD),(1380,'gap_after',NEW)):
            page.text(x,y,f'{row[k]:+.6f}',18,color,True,'end')
    page.line(960,286,1388,286,RULE)
    page.text(962,318,'AP gains above 0.000001',20,INK,True)
    for x,s in zip((1030,1199,1380),('Limit','Total gain','After carryover')):
        page.text(x,348,s,15,GRAY,True,'end')
    cases = [r for r in rows if r['ap_gain']>EPS]
    need(len(cases) in (1,2) and all(r['ap_prior']!=r['case'] for r in cases), 'AP caption')
    for j,row in enumerate(cases):
        for x,val,digits in ((1030,'limit',2),(1199,'ap_gain',7),(1380,'ap_added',8)):
            page.text(x,377+29*j,f'{row[val]:.{digits}f}',17,INK,True,'end')
    page.text(962,446,'Carryover reuses a phase from a tighter limit.',16,GRAY)
    page.text(962,474,'The last column shows the gain beyond that step.',16,GRAY)
    page.end()


def percent(page,figure,rows,method,left):
    values = [r[method+'_pct'] for r in rows]
    m = median(values)
    suffix = f'+{m:.{3 if figure==4 else 4}f}%' if m>.00001 else '< 0.00001%'
    page.text(left+181,891,'Median gain  '+suffix,17,NEW,True,'middle')
    if method=='ap':
        high = 1.2 if figure==4 else .4
    else:
        high = 8 if figure==4 else 1.6
    coords = axis(page,'gain-'+method,left,left+362,914,1038,[i*high/4 for i in range(5)])
    for x,y in coords(rows,method+'_pct'):
        page.rect(x-9,y,18,max(0.,1038-y),SKY)
    own = coords(rows,method+'_own_pct')
    page.curve(own,BLUE)
    for x,y in own:
        page.dot(x,y,BLUE)
    page.end()


def chart(figure,rows):
    title = ('MR-S overtakes MR-TTS at two sampled limits' if figure==4
             else 'MR-TTS stays ahead at all twelve limits')
    subtitle = ('Six users   ·   Three satellites, 50 W cap each   ·   25 phases per user'
                '   ·   RIS-to-user K = 10 dB   ·   Spherical terminal link')
    description = ('The first panel plots MR-S minus MR-TTS. The lower panels compare minimum SINR '
                   'and percentage gain with or without extra initial phases. '
                   'Lines connect the computed samples. The thresholds are relative to noise.')
    page = Page(title,description)
    page.rect(0,0,1440,1160,'#f3f7f8')
    page.rect(0,0,1440,7,NEW)
    page.text(42,43,f'FIGURE {figure}    /    ADDITIONAL PHASE SEARCH',16,NEW,True)
    page.text(1398,43,f"COOPERATIVE DOWNLINK    /    LEO K = {rows[0]['leo_db']} dB",16,GRAY,True,'end')
    page.text(42,85,title,33,INK,True)
    page.text(42,117,subtitle,18,GRAY)
    ranking(page,figure,rows)

    page.rect(30,522,1380,562,WHITE,9)
    page.text(53,560,'B',21,NEW,True)
    page.text(86,560,'Minimum SINR across six users, linear scale',21,INK,True)
    legend(page,'level',1112,553)
    page.line(482,580,482,807)
    page.line(945,580,945,807)
    for i,p in enumerate(POLICIES):
        left = 94+462*i
        page.text(left+181,600,TITLES[p],18,INK,True,'middle')
        levels = [0,3,6,9,12,15] if figure==4 else [0,1,2,3,4]
        coords = axis(page,'level-'+p,left,left+362,623,774,levels)
        overlay(page,rows,coords,p+'_before',p+'_after')

    page.line(52,818,1385,818,RULE)
    page.text(53,854,'C',21,NEW,True)
    page.text(86,854,'Gain over the original (%)',21,INK,True)
    page.text(385,854,'AP uses a separate scale',16,GRAY)
    legend(page,'gain',966,848,True)
    page.line(482,871,482,1066)
    page.line(945,871,945,1066)
    for i,p in enumerate(POLICIES):
        percent(page,figure,rows,p,94+462*i)

    passed = sum(r[p+'_pass'] for r in rows for p in POLICIES)
    page.text(43,1117,'All horizontal axes show the protected-terminal interference limit divided by noise.',16,INK,True)
    page.text(1395,1117,'Lines connect samples. Extra starts add computation.',16,GRAY,False,'end')
    page.text(43,1144,f'{passed} of 36 best scores passed the angular stopping tests. '
              'All feasible winners are shown, including any that stopped at the backtracking limit.',16,GRAY)
    return page.finish()


def products():
    result = {}
    for f in (4,5):
        rows = comparison(f)
        result[f'figure-{f:02d}.csv'] = wide_csv(rows)
        result[f'figure-{f:02d}.svg'] = chart(f,rows)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True,help='new directory')
    args = parser.parse_args()
    data = products()
    args.out.mkdir(parents=True)
    for name,text in data.items():
        with (args.out/name).open('x',encoding='utf-8',newline='\n') as stream:
            stream.write(text)
        print(name)
