"""Small, deterministic SVG line charts for the ISAC sweeps."""
from html import escape
from math import floor,ceil,log10

INK = '#123449'
SLATE = '#466476'
LIGHT = '#d9e5eb'
BLUE = '#2067ad'
ORANGE = '#b7451e'
TEAL = '#006e60'
GOLD = '#926300'
PURPLE = '#74438d'
BRICK = '#973949'
STYLE = [(TEAL,'',0),(ORANGE,'',1),(BLUE,'',2),(PURPLE,'8 4',0),(GOLD,'8 4',1),(BRICK,'8 4',2)]


class Chart:
    def __init__(self,w,h,title,summary):
        self.w = w
        self.h = h
        self.data = [f'<svg xmlns="http'+'://www.w3.org/2000/svg" '+f'width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
                     '<title>'+escape(title)+'</title><desc>'+escape(summary)+'</desc>',
                     '<rect width="100%" height="100%" fill="white"/>',
                     '<g font-family="DejaVu Sans,Segoe UI,sans-serif">']
        self.box(0,0,w,6,TEAL)
        self.label(32,46,title,25,bold=True)
        self.label(32,75,summary,15,SLATE)

    def box(self,x,y,w,h,color):
        self.data.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{color}"/>')

    def label(self,x,y,text,size=14,color=INK,anchor='start',bold=False):
        weight = 700 if bold else 400
        self.data.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" fill="{color}" '
                         f'font-size="{size}" font-weight="{weight}">'+escape(str(text))+'</text>')

    def path(self,pairs,color=LIGHT,stroke=1.,dashes=''):
        value = ' '.join(f'{x:.2f},{y:.2f}'for x,y in pairs)
        dash = f' stroke-dasharray="{dashes}"'if dashes else ''
        self.data.append(f'<polyline points="{value}" fill="none" stroke="{color}" '
                         f'stroke-width="{stroke}" stroke-linejoin="round"{dash}/>')

    def point(self,x,y,j,r=3.8):
        c,d,s = STYLE[j]
        a = f'fill="{"white"if d else c}" stroke="{c}" stroke-width="1.8"'
        if s==0:
            self.data.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" {a}/>')
        elif s==1:
            self.data.append(f'<rect x="{x-r:.2f}" y="{y-r:.2f}" width="{2*r:.2f}" height="{2*r:.2f}" {a}/>')
        else:
            self.data.append(f'<polygon points="{x-r*1.2:.2f},{y+r:.2f} {x+r*1.2:.2f},{y+r:.2f} '
                             f'{x:.2f},{y-r*1.2:.2f}" {a}/>')

    def legend(self,labels,y=115):
        width = (self.w-64)/len(labels)
        for j,label in enumerate(labels):
            x = 32+j*width
            color,dash,_ = STYLE[j]
            self.path([(x,y),(x+31,y)],color,2.5,dash)
            self.point(x+15.5,y,j)
            self.label(x+41,y+5,label,14,color,bold=True)

    def end(self):
        return '\n'.join(self.data+['</g></svg>\n'])


def nice(values,n=6):
    lo,hi = min(values),max(values)
    size = max((hi-lo)/n,1.e-4)
    power = 10.**floor(log10(size))
    step = next(x*power for x in (1.,1.5,2.,2.5,3.,4.,5.,7.5,10.) if x*power>=size)
    left = floor(lo/step)
    right = ceil(hi/step)
    if left==right:
        right += 1
    return [i*step for i in range(left,right+1)]


def panel(svg,left,top,width,height,title,xticks,yticks,curves,xlabel,trade=False):
    def horizontal(x):
        return left+9+(width-18)*(x-xticks[0])/(xticks[-1]-xticks[0])
    def vertical(y):
        return top+height-5-(height-10)*(y-yticks[0])/(yticks[-1]-yticks[0])
    svg.label(left,top-19,title,17,bold=True)
    for y in yticks:
        t = vertical(y)
        svg.path([(left,t),(left+width,t)],SLATE if y==0 and min(yticks)<0 else LIGHT)
        svg.label(left-12,t+4,'{:g}'.format(y),13,SLATE,'end')
    for x in xticks:
        u = horizontal(x)
        svg.path([(u,top+height),(u,top+height+6)],SLATE)
        svg.label(u,top+height+26,'{:g}'.format(x),14,SLATE,'middle')
    svg.path([(left,top),(left,top+height),(left+width,top+height)],SLATE,1.2)
    svg.label(left+width/2,top+height+53,xlabel,15,INK,'middle')
    for index,xx,yy in reversed(curves):
        pairs = [(horizontal(x),vertical(y))for x,y in zip(xx,yy,strict=True)]
        c,d,_ = STYLE[index]
        svg.path(pairs,c,2.2,d)
        for u,v in pairs:
            svg.point(u,v,index,2.3 if trade else 3.5)
