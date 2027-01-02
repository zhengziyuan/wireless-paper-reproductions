"""Draw absolute and paired curves without reading a published ordinate."""
from html import escape
import math
from collections import defaultdict

from records import require

DARK = '#172d43'
MUTE = '#4c6579'
GRID = '#d7e2e9'
COLORS = ('#006657','#2055af','#b55212','#973468','#485063','#747d89')
MARKS = ('disc','square','up','diamond','plus','cross')
DASH = ('','9 4','3 3','12 3 3 3','7 6','2 4')
SCHEMES = {
    'Rot+Rot':'Both rotate', 'Rot+Fix':'BS rotates, RIS fixed',
    'Rot+None':'Rotating BS only', 'Fix+Rot':'BS fixed, RIS rotates',
    'Fix+Fix':'Both fixed', 'Fix+None':'Fixed BS only',
    'BS/90':'BS sweep, RIS ±90°', 'BS/45':'BS sweep, RIS ±45°',
    'BS/0':'BS sweep, RIS fixed', 'BS/no RIS':'BS sweep, no RIS',
    'RIS/45':'RIS sweep, BS ±45°', 'RIS/0':'RIS sweep, BS fixed'}
AXES = {'power0':'Transmit power (dBm)','array':'BS antenna count',
        'range':'Euler angle limit on each swept axis (degrees)'}
PARAMS = {'power0':'2 × 2 BS   ·   2 users   ·   b = 0   ·   ρ = 10',
          'array':'Linear BS   ·   3 users   ·   b = 0   ·   30 dBm   ·   ρ = 10',
          'range':'2 × 2 BS   ·   2 users   ·   b = 2   ·   30 dBm   ·   ρ = 10'}
LABELS = {'utility':'Weighted utility', 'rate':'Sum rate (bit/s/Hz)', 'nmse':'Beampattern NMSE'}


def ticks(a,b):
    width = max(b-a,1.e-12)
    q = 10.**math.floor(math.log10(width/5.))
    gap = q*next(t for t in (1.,2.,2.5,5.,10.) if t*q>=width/5.)
    low,high = math.floor(a/gap),math.ceil(b/gap)
    return [j*gap for j in range(low,high+1)]


def label(x):
    return f'{x:.6g}'.replace('-','−')


class Canvas:
    def __init__(self,title,description):
        self.out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="740" '
                    'viewBox="0 0 1280 740" role="img">',
                    f'<title>{escape(title)}</title><desc>{escape(description)}</desc>',
                    '<rect width="1280" height="740" fill="#ffffff"/>',
                    '<g font-family="Arial,Helvetica,sans-serif">']

    def text(self,x,y,s,size=16,weight=400,color=DARK,anchor='start'):
        self.out.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" '
                        f'fill="{color}" font-size="{size}" font-weight="{weight}">{escape(s)}</text>')

    def line(self,x,y,u,v,color=GRID,width=1.,pattern=''):
        dash = f' stroke-dasharray="{pattern}"' if pattern else ''
        self.out.append(f'<path d="M{x:.2f} {y:.2f}L{u:.2f} {v:.2f}" '
                        f'stroke="{color}" stroke-width="{width:.2f}"{dash}/>')

    def marker(self,x,y,k,desc=''):
        shape = MARKS[k]
        col = COLORS[k]
        d = dict(square='M-4 -4H4V4H-4Z',up='M0 -5.3L5 4H-5Z',diamond='M0 -5L5 0 0 5 -5 0Z',
                 plus='M-5 0H5M0 -5V5',cross='M-4 -4L4 4M-4 4L4 -4')
        attr = f'fill="white" stroke="{col}" stroke-width="2.4"'
        mark = f'<circle r="4" {attr}/>' if k==0 else f'<path d="{d[shape]}" {attr}/>'
        self.out.append(f'<g transform="translate({x:.2f} {y:.2f})">'
                        f'<title>{escape(desc)}</title>{mark}</g>')

    def svg(self):
        return ('\n'.join(self.out+['</g>','</svg>'])+'\n').encode('utf8')


def figure(number,rows):
    axis = rows[0]['axis']
    field = rows[0]['quantity']
    require(axis in AXES and all(t['figure']==number and t['quantity']==field for t in rows),
            'plotted sweep')
    groups = defaultdict(list)
    for r in rows:
        groups[r['scheme']].append(r)
    require(len(groups)==6,'six series')
    names = list(groups)
    xx = sorted(set(t['x'] for t in rows))
    for g in groups.values():
        require([v['x'] for v in g]==xx,'one chronological series')
    heading = f'Figure {number}   /   {LABELS[field]}'
    canvas = Canvas(heading,'Supplementary ISAC simulation. The left panel shows revised means. '
                    'The right panel shows within-channel differences and one standard error.')
    canvas.text(48,40,'ISAC    /    COUPLED ANGLES    /    EXTRA SEARCH',15,700,COLORS[0])
    canvas.text(48,83,heading,31,700)
    canvas.text(1230,46,PARAMS[axis],17,500,MUTE,'end')
    canvas.text(1230,78,'6 × 6 RIS when present   ·   100 draws per setting',16,400,MUTE,'end')
    canvas.line(48,104,1232,104)
    for k,name in enumerate(names):
        x,y = 86+394*(k%3),136+34*(k//3)
        canvas.line(x,y,x+53,y,COLORS[k],2.4,DASH[k])
        canvas.marker(x+26.5,y,k,SCHEMES[name])
        canvas.text(x+68,y+6,SCHEMES[name],17,500)
    canvas.line(48,199,1232,199)
    raw = [t['y'] for t in rows]
    delta = [0.]+[t['delta_y']+s*t['delta_y_se'] for t in rows for s in (-1,1)]
    scale = math.floor(math.log10(max(map(abs,delta))))
    factor = 10.**scale
    suffix = str(scale).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
    for side in (0,1):
        data = [v/factor for v in delta] if side else raw
        yy = ticks(min(data),max(data))
        left = 92+636*side
        right = left+495
        top,bot = 281,564
        xcoord = lambda u:left+10+(right-left-20)*(u-xx[0])/(xx[-1]-xx[0])
        ycoord = lambda v:bot-(bot-top)*(v-yy[0])/(yy[-1]-yy[0])
        canvas.text(left,238,'B     Change from frozen mean  (×10'+suffix+')' if side
                    else 'A     Mean after the additional search',19,700)
        canvas.text(left,260,'Paired differences with ±1 standard error' if side
                    else 'Unchanged draws included',15,400,MUTE)
        for v in yy:
            y = ycoord(v)
            canvas.line(left,y,right,y,'#8fa4b4' if side and v==0. else GRID,
                        1.7 if side and v==0. else 1.)
            canvas.text(left-12,y+5,label(v),15,400,MUTE,'end')
        for u in xx:
            x = xcoord(u)
            canvas.line(x,bot,x,bot+6,MUTE)
            canvas.text(x,bot+27,label(u),15,400,MUTE,'middle')
        canvas.line(left,top,left,bot,MUTE)
        canvas.line(left,bot,right,bot,MUTE)
        canvas.text(.5*(left+right),625,AXES[axis],17,500,DARK,'middle')
        for k,name in reversed(list(enumerate(names))):
            if side and not any(t['adopted'] for t in groups[name]):
                continue
            old = None
            for t in groups[name]:
                x = xcoord(t['x'])
                y = ycoord(t['delta_y']/factor if side else t['y'])
                if old:
                    canvas.line(*old,x,y,COLORS[k],2.5,DASH[k])
                old = x,y
            for t in groups[name]:
                x = xcoord(t['x'])
                y = ycoord(t['delta_y']/factor if side else t['y'])
                if side:
                    h = (bot-top)*t['delta_y_se']/((yy[-1]-yy[0])*factor)
                    canvas.line(x,y-h,x,y+h,COLORS[k],1.45)
                    for s in (-1,1):
                        canvas.line(x-4,y+s*h,x+4,y+s*h,COLORS[k],1.45)
                desc = (f"{SCHEMES[name]}, {t['x']:g}, setting {t['id']}, "
                        f"mean {t['y']:.10g}, paired difference {t['delta_y']:.6g}, "
                        f"SE {t['delta_y_se']:.6g}, {t['adopted']} changes.")
                canvas.marker(x,y,k,desc)
    canvas.line(48,653,1232,653)
    canvas.text(48,684,'Select only feasible changes that pass all side and probe checks and improve weighted utility by more than 10⁻⁷.',
                16,500,DARK)
    canvas.text(48,711,'Panel B omits groups with zero changes. Positive rate and utility changes and negative NMSE changes are favorable.',
                16,400,MUTE)
    return canvas.svg()


def diagrams(coordinates):
    figures = sorted(set(t['figure'] for t in coordinates if t['adopted']))
    return {f'charts/paired-{j:02d}.svg':figure(j,[t for t in coordinates if t['figure']==j])
            for j in figures}
