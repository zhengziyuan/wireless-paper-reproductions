"""Recreate the chart consistency, support and sensing-limit panels."""
from html import escape
from relationships import read,HERE,QUANTITIES
from paper_axes import ROTATE,TRADE,need

INK='#172D46'
SOFT='#476074'
GRID='#D1DDE2'
BLUE='#056790'
GREEN='#087261'
AMBER='#A34212'


class Chart:
    def __init__(self,height,title,subtitle):
        self.svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="%s" viewBox="0 0 1100 %s">'%(height,height),
                  f'<title>{escape(title)}</title><desc>{escape(subtitle)}</desc>',
                  '<rect width="1100" height="100%" fill="white"/><g font-family="Segoe UI,Arial,sans-serif">']
        self.text(34,45,title,27,weight=670)
        self.text(35,76,subtitle,16,SOFT)
    def text(self,x,y,label,size=15,fill=INK,align='start',weight=400):
        self.svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{fill}" text-anchor="{align}">{escape(str(label))}</text>')
    def line(self,x,y,a,b,color=GRID,width=1):
        self.svg.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{a:.2f}" y2="{b:.2f}" stroke="{color}" stroke-width="{width}"/>')
    def mark(self,x,y,r,color,fill='white'):
        self.svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{fill}" stroke="{color}" stroke-width="1.8"/>')
    def finish(self):
        return '\n'.join(self.svg+['</g></svg>\n'])


def consistency(data):
    rows=[v for v in data['objective']if v['panel']==14]
    misses=sum(not t['passes']for t in rows)
    g=Chart(591,'Figures 14–16    /    Does utility equal rate minus ten times NMSE?',
            f'Each cell is utility − rate + 10 × NMSE, read at the same rotation limit. {misses} of {len(rows)} exceed the reading allowance.')
    g.text(37,128,'Swept / other',16,weight=620)
    for j in range(11):
        g.text(229+78*j,128,str(j*9)+'°',16,INK,'middle',620)
    for k,tag in enumerate(ROTATE):
        y=151+k*53
        g.text(37,y+28,tag.replace('/','  /  '),16,weight=610)
        for j,t in enumerate(rows[11*k:11*k+11]):
            need(t['x']==9*j and t['tag']==tag,'rotation order')
            x=229+78*j
            color='#F1F5F7'if t['passes']else AMBER if t['residual']>0 else BLUE
            g.svg.append(f'<rect x="{x-37}" y="{y}" width="74" height="45" rx="4" fill="{color}"/>')
            label='·'if t['passes']else f"{t['residual']:+.3f}"
            g.text(x,y+28,label,21 if t['passes']else 16,SOFT if t['passes']else 'white','middle',550)
    g.line(35,481,1060,481)
    g.text(37,512,'·   Within allowance',16,SOFT)
    g.text(260,512,'Positive residual',16,AMBER,weight=650)
    g.text(470,512,'Negative residual',16,BLUE,weight=650)
    g.text(37,550,'The 120 triples from the power, antenna-count and user-count panels all satisfy the identity within plotting precision.',16)
    return g.finish()


def support(src,data):
    g=Chart(756,'Figure 17    /    Scores at the 37 disclosed weights',
          'Each circle is a recorded vertex. Filled circles can maximize the weighted score among the points on that same line.')
    for i,tag in enumerate(TRADE):
        a=67+530*(i%2);b=153+288*(i//2)
        t=data['tradeoff'][tag]
        names={'Rot':'rotatable','Fix':'fixed'}
        u,v=tag.split('+')
        label=f'BS {names[u]}    /    RIS {names[v]}'
        g.text(a,b-27,label,17,weight=615)
        g.text(a+453,b-27,f"{t['vertices']-t['unsupported']} of {t['vertices']} supported",15,GREEN,'end',560)
        X=lambda x:a+451*(1-x)/.7
        Y=lambda y:b+190-19*y
        for x in [1.,.9,.8,.7,.6,.5,.4,.3]:
            g.line(X(x),b,X(x),b+190)
            g.text(X(x),b+210,f'{x:.1f}',13,SOFT,'middle')
        for y in [0,2,4,6,8,10]:
            g.line(a,Y(y),a+451,Y(y))
            g.text(a-9,Y(y)+5,y,14,SOFT,'end')
        s=src['figures']['17']['series'][tag]
        for x,y,c in zip(s['x'],s['y'],t['tests'],strict=True):
            ok=bool(c['compatible'])
            g.mark(X(x),Y(y),3.7,GREEN if ok else AMBER,GREEN if ok else 'white')
    g.line(34,679,1060,679)
    g.text(36,716,'Horizontal axis · NMSE, decreasing       Vertical axis · sum rate in bit/s/Hz       A local solution can be unsupported.',16)
    return g.finish()


def sensing(result):
    g=Chart(838,'Fixed BS without a reflected path    /    NMSE',
        'Open circles are lower bounds for any transmit covariance on the reconstructed sensing grid. Solid dots are readings from v2.')
    X=lambda x:205+588*(x-.45)/.50
    for z in range(5,10):
        x=X(z/10)
        g.line(x,124,x,730)
        g.text(x,115,f'{z/10:.1f}',14,SOFT,'middle')
    g.text(35,115,'Figure   /   Setting',15,SOFT)
    g.text(920,115,'v2',15,SOFT,'end')
    g.text(1045,115,'Lower limit',15,SOFT,'end')
    for j,r in enumerate(result['fixed']):
        k=j//5
        y=145+j*27+9*k
        if j%5==0 and j:g.line(35,y-17,1050,y-17)
        f=[6,7,10,13,16][k]
        name=[f"{r['x']} dBm"]*2+[f"M = {r['x']}",f"K = {r['x']}",'0°']
        g.text(36,y+5,f,15,weight=650)
        g.text(106,y+5,name[k],15)
        s=r['nmse']; v=r['bridge_off_min']
        color=AMBER if r['bridge_off_shortfall']>0 else BLUE
        g.line(X(s),y,X(v),y,color,2)
        g.mark(X(s),y,4.1,color,color)
        g.mark(X(v),y,4.5,INK)
        g.text(920,y+5,f'{s:.4f}',15,color,'end',540)
        g.text(1045,y+5,f'{v:.4f}',15,INK,'end')
    g.line(35,744,1050,744)
    g.text(35,774,f"{result['below_minimum']} of {len(result['fixed'])} readings below the limit",17,AMBER,weight=660)
    g.text(35,804,'The limit depends on the chosen sectors, orientation and disabled sensing bridge. Figure 16 repeats a power setting.',15,SOFT)
    return g.finish()


def charts(src,comparisons,results):
    return dict(residuals=consistency(comparisons),pareto=support(src,comparisons),sensing=sensing(results))


if __name__=='__main__':
    files=[read(HERE/k)for k in ('readings.json','relationships.json','limits.json')]
    for k,s in charts(*files).items():
        need((HERE/(k+'.svg')).read_text(encoding='utf-8')==s,'recomputed '+k)
    print('Checked all three panels.')

