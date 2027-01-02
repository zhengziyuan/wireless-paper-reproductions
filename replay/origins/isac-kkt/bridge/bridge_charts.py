"""Draw paired bridge effects and actual visibility counts from table rows."""
from html import escape
from math import ceil, floor, log10
from bridge_model import NAMES, need

INK = '#132F3C'
QUIET = '#3F5D69'
PAPER = '#F7F8F4'
GRID = '#C8D7DA'
BLUE = '#2557A4'
TEAL = '#006E63'
RUST = '#AD4123'
VIOLET = '#743991'
GOLD = '#D59634'


class Page:
    def __init__(self,width,height,title,desc):
        self.data = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title>',
            f'<desc id="desc">{escape(desc)}</desc>',
            f'<rect width="{width}" height="{height}" fill="{PAPER}"/>',
            '<g font-family="DejaVu Sans,Arial,sans-serif">']

    def text(self,x,y,s,size=15,color=INK,align='start',weight=400):
        self.data.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" '
                         f'font-weight="{weight}" fill="{color}" text-anchor="{align}">'
                         f'{escape(str(s))}</text>')

    def line(self,x,y,u,v,color=GRID,width=1,dash=''):
        attr = f' stroke-dasharray="{dash}"' if dash else ''
        self.data.append(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" '
                         f'stroke="{color}" stroke-width="{width}"{attr}/>')

    def rect(self,x,y,w,h,fill):
        self.data.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" '
                         f'height="{h:.2f}" fill="{fill}"/>')

    def dot(self,x,y,ink,j):
        if j==0:
            self.data.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5" fill="{ink}"/>')
        elif j==1:
            self.rect(x-4.5,y-4.5,9,9,ink)
        else:
            self.data.append(f'<path d="M{x:.2f} {y-6:.2f} l6 6 -6 6 -6 -6 Z" fill="{ink}"/>')

    def end(self):
        return '\n'.join(self.data+['</g></svg>',''])


def scale(items):
    left = min(0.,min(t['mean']-2*t['se'] for t in items))
    right = max(0.,max(t['mean']+2*t['se'] for t in items))
    radius = max(right-left,.2)
    a,b = left-.045*radius,right+.045*radius
    raw = (b-a)/6
    unit = 10.**floor(log10(raw))
    step = unit*next(k for k in (1,2,2.5,5,10) if k*unit>=raw)
    n,m = floor(a/step),ceil(b/step)
    return n*step,m*step,[j*step for j in range(n,m+1)]


def effects(rows):
    title = 'How much does the bridge convention change utility?'
    page = Page(1300,930,title,'Mean utility changes on paired draws. '
                'Keep a command, adjust one block, or solve the full problem again.')
    page.text(34,44,title,28,weight=700)
    page.text(34,78,'T minus H    /    30 dBm    /    100 matched channels per setting    /    Utility = sum rate − 10 × normalized error',16,QUIET)
    index = {(v['b'],v['scheme'],v['method']):v for v in rows if v['contrast']=='H-T'}
    for j,b in enumerate((2,0)):
        y = 207+j*298
        page.rect(26,y,1248,30,'#E5ECEB')
        page.text(42,y+21,'b = '+str(b)+('    ·    Cosine amplitude' if b else '    ·    Uniform front hemisphere'),15,weight=600)
        for k,name in enumerate(NAMES[:4]):
            a = y+65+64*k
            page.text(42,a+5,name,16,weight=600)
            if k<3:
                page.line(40,a+32,1260,a+32)

    for x,w,label,names,tags,colors in (
        (183,455,'Reuse the H command',('fixed','digital','align'),
         ('Unchanged','Beam only','Phase fit'),(RUST,BLUE,TEAL)),
        (785,432,'Solve separately',('cold','antithetic'),
         ('Original draws','Mirror average'),(BLUE,VIOLET))):
        page.text(x,122,label,21,weight=600)
        for j,(tag,c) in enumerate(zip(tags,colors)):
            u = x+j*(165 if len(tags)==3 else 217)
            page.dot(u,151,c,j)
            page.text(u+14,156,tag,14,c,weight=600)
        group = [v for (b,name,rule),v in index.items() if rule in names]
        need(len(group)==8*len(names),'eight rows in effect panel')
        low,high,marks = scale(group)
        def point(v):
            return x+w*(v-low)/(high-low)
        for tick in marks:
            xp = point(tick)
            page.text(xp,189,f'{tick:g}',14,QUIET,'middle')
            for j in range(2):
                y = 237+j*298
                page.line(xp,y,xp,y+254,QUIET if tick==0 else GRID,1.6 if tick==0 else 1)
        for j,b in enumerate((2,0)):
            for k,name in enumerate(NAMES[:4]):
                for t,(method,c) in enumerate(zip(names,colors)):
                    v = index[b,name,method]
                    y = 272+298*j+64*k+16*(t-(len(names)-1)/2)
                    a,bx = point(v['mean']-2*v['se']),point(v['mean']+2*v['se'])
                    page.line(a,y,bx,y,c,2)
                    for z in (a,bx):
                        page.line(z,y-4,z,y+4,c,1.4)
                    page.dot(point(v['mean']),y,c,t)
    page.line(34,798,1266,798,QUIET)
    page.text(34,827,'Bars show two paired standard errors on either side of the mean. The two panels use different scales.',16,QUIET)
    page.text(34,855,'Beam only uses 32 digital updates. Phase fit minimizes bridge mismatch. Both start from the same H solution.',15,QUIET)
    page.text(34,883,'Mirror averages are paired within each draw. A fixed surface yields exact cancellation under this symmetry.',15,QUIET)
    page.text(34,909,'The first label refers to the base station. Fix holds orientation constant. Electronic phases remain adjustable.',15,QUIET)
    return page.end()


def visibility(rows):
    title = 'Which bridge paths are visible at the chosen poses?'
    page = Page(1240,853,title,'Visible bridge paths after independent designs. '
                 'The last column counts numerical lower bounds against all rephasings.')
    page.text(32,46,title,28,weight=700)
    page.text(32,78,'100 draws per row    /    Visibility requires a positive normal projection at both ends of a path',16,QUIET)
    colors = ('#BBC6CC','#6492B8',TEAL)
    for j,word in enumerate(('Blocked','One visible','Both visible')):
        x = 198+162*j
        page.rect(x,103,22,12,colors[j])
        page.text(x+30,115,word,15)
    page.text(64,154,'BS + RIS',14,QUIET,weight=600)
    page.text(166,154,'Sign',14,QUIET,'end',600)
    page.text(205,154,'Share of 100 draws',14,QUIET,weight=600)
    for j,word in enumerate(('Zero','One','Two')):
        page.text(779+j*67,154,word,14,QUIET,'middle',600)
    page.text(1083,154,'Separated / two visible',14,RUST,'middle',600)
    items = {(v['b'],v['scheme'],v['contrast']):v for v in rows}
    for i,b in enumerate((2,0)):
        top = 168+273*i
        page.rect(26,top,1188,25,'#E5ECEB')
        page.text(40,top+18,'b = '+str(b),14,weight=600)
        for j,name in enumerate(NAMES[:4]):
            y = top+44+59*j
            page.text(40,y+15,name,16,weight=600)
            for u,arm in enumerate(('H-T','T-H')):
                z = items[b,name,arm]
                yy = y+22*u
                page.text(158,yy+5,arm[0],14,INK,'middle',700)
                offset = 0
                for h,key in enumerate(('zero','one','two')):
                    width = int(z[key])*5.18
                    if width:
                        page.rect(205+offset,yy-7,width,13,colors[h])
                    page.text(779+67*h,yy+5,z[key],15,INK,'middle',500)
                    offset += width
                need(abs(offset-518)<1.e-9 and z['floor_count']<=z['two'],'row counts')
                page.text(1083,yy+5,f"{z['floor_count']} / {z['two']}",15,RUST,'middle',600)
            if j<3:
                page.line(36,y+40,1204,y+40)
    page.line(32,720,1208,720,QUIET)
    page.text(32,749,'Separated indicates a positive numerical lower bound on the full channel mismatch after switching H and T.',15,QUIET)
    page.text(32,777,'The test keeps the pose and digital beam fixed. Any unit-modulus setting of all 36 surface phases is allowed.',15,QUIET)
    page.text(32,805,'It tests equality of complex fields, including all 66 sensing directions. It says nothing about equality of utility.',15,QUIET)
    page.text(32,833,'With zero or one visible path a phase adjustment can match all fields. Visibility can change after redesign.',15,QUIET)
    return page.end()


def figures(rows,activity):
    return {'effects.svg':effects(rows),'visibility.svg':visibility(activity)}
