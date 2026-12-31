"""Original vector charts from released numerical results."""
import math
from html import escape

INK='#112f45';MUTED='#456171';GREY='#d8e6e8';BG='#edf4f6'
GREEN='#006f60';ORANGE='#b3482a';BLUE='#315995';GOLD='#9d6b00';PURPLE='#67448c'
NAMES={'NoRIS':'No RIS','RandRIS':'Random','TwoStage':'Two-stage','AO':'Alternating','Aligned':'Augmented two-stage',
       'NoRIS20':'No RIS','RandRIS20':'Random','AO20':'AO20','AO100':'AO100'}
C={'NoRIS':BLUE,'RandRIS':GOLD,'TwoStage':ORANGE,'AO':GREEN,'Aligned':PURPLE,
   'NoRIS20':BLUE,'RandRIS20':GOLD,'AO20':ORANGE,'AO100':GREEN}


class Canvas:
    def __init__(self,w,h,title,subtitle):
        self.out=['<svg xmlns="http'+'://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d">'%(w,h,w,h),
            '<title>'+escape(title)+'</title><desc>'+escape(subtitle)+'</desc>',
            '<rect width="100%" height="100%" fill="white"/>','<g font-family="DejaVu Sans,Segoe UI,sans-serif">']
        self.label(32,42,title,25,bold=True)
        self.label(32,72,subtitle,15,MUTED)

    def label(self,x,y,text,size=14,colour=INK,anchor='start',bold=False):
        self.out.append(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{anchor}" font-size="{size}" '
                        f'font-weight="{700 if bold else 400}" fill="{colour}">{escape(str(text))}</text>')

    def line(self,x,y,z,t,color=GREY,width=1,dash='none'):
        self.out.append(f'<path d="M{x:.2f} {y:.2f}L{z:.2f} {t:.2f}" stroke="{color}" '
                        f'stroke-dasharray="{dash}" stroke-width="{width}" fill="none"/>')

    def dot(self,x,y,col,r=4,open_dot=False):
        self.out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" stroke="{col}" '
                        f'stroke-width="1.8" fill="{"white"if open_dot else col}"/>')

    def legend(self,x,y,name):
        self.line(x,y,x+28,y,C[name],2.8)
        self.dot(x+14,y,C[name],3.5)
        self.label(x+37,y+5,NAMES[name],14,C[name],bold=True)

    def finish(self):
        return ''.join(self.out+['</g></svg>'])


from pathlib import Path
import json
HERE=Path(__file__).resolve().parent
INSTANT=HERE.parents[1]/'strict/validation/hotspot-instantaneous-20261229'
NAMES.update(Refined='Refined AO',NoRIS1='No RIS',RandRIS1='Random',Service='Equal service')
C.update(Refined='#122937',NoRIS1=BLUE,RandRIS1=GOLD,Service=PURPLE)


def read(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


def axis(c,x,y,w,h,title,xticks,yticks,label,origin=None):
    left,right=origin or (xticks[0],xticks[-1])
    low=yticks[0];upper=yticks[-1]
    def X(a):return x+(a-left)*w/(right-left)
    def Y(b):return y+h-(b-low)*h/(upper-low)
    c.label(x,y-29,title,16,bold=True)
    for b in yticks:
        c.line(x-4,Y(b),x+w+4,Y(b),GREY,1.2)
        c.label(x-13,Y(b)+4,f'{b:g}',13,MUTED,'end')
    for a in xticks:c.label(X(a),y+h+24,a,13,MUTED,'middle')
    c.label(x+w/2,y+h+51,label,14,MUTED,'middle',True)
    return X,Y


def curve(c,xy,pairs,col,style='points',rad=3.8):
    X,Y=xy;last=None
    for a,b in pairs:
        if b is None:
            last=None
            continue
        x=X(a);y=Y(b)
        if last and style!='paper':
            c.line(*last,x,y,col,2.6 if style!='dashed'else 1.7,
                   '6 4'if style=='dashed'else 'none')
        if style in ('points','paper','dashed'):
            c.dot(x,y,col,rad,style!='points')
        last=x,y


def header(title,sub,methods,h,ref=True):
    c=Canvas(1152,h,title,sub)
    x=35
    for m in methods:
        c.legend(x,111,m);x+=max(140,58+9*len(NAMES[m]))
    if ref:
        c.dot(963,111,MUTED,6.5,True)
        c.label(978,116,'Paper reading',14,MUTED)
    return c


def stat_figure():
    z=read('statistical')['comparisons']
    methods=('NoRIS','TwoStage','AO')
    c=header('Figure 10    |    Historical scores and journal readings',
        'Historical score in bit/s/Hz     ·     Solid dots show numerical returns. The open rings show digitized values.',methods,594)
    for i,db in enumerate([0,10,20]):
        xy=axis(c,69+373*i,200,300,259,f'Satellite factor   {db} dB',range(1,7),range(0,16,3),'Hotspot users')
        for m in methods:
            data=[t for t in z if t['scheme']==m and t['db']==db]
            curve(c,xy,[(t['U'],t['reference'])for t in data],C[m],'paper',7.1)
            curve(c,xy,[(t['U'],t.get('returned'))for t in data],C[m])
    c.label(34,550,'The two RIS methods use saved terminal values. The direct control was solved afresh with one active hotspot beam.',15,INK)
    c.label(34,575,'The gap at five users marks three missing AO records. This display uses SIR. The corrected model includes receiver noise.',14,MUTED)
    return c.finish()


def instant():
    z=read('instant')['comparison']
    methods=('NoRIS20','RandRIS20','AO20','AO100')
    c=header('Figure 4    |    More users, two different layouts',
        'Instantaneous sum rate in bit/s/Hz     ·     Each mean counts a repeated numerical trajectory only once.',methods,620)
    for i,(name,subtitle,y) in enumerate([('4a','Wide layout     /     11.76 dB',range(0,36,5)),
                                        ('4b','Close layout     /     19.96 dB',range(0,25,4))]):
        xy=axis(c,76+569*i,200,468,284,subtitle,range(1,7),y,'Hotspot users')
        for m in methods:
            t=[v for v in z if v['panel']==name and v['method']==m]
            curve(c,xy,[(v['U'],v['paper'])for v in t],C[m],'paper',7.2)
            curve(c,xy,[(v['U'],v['mean'])for v in t],C[m])
    c.label(32,574,'47 of 48 numerical means fit the reading intervals. The exception is AO100 at three users in the wide layout.',15,INK)
    c.label(32,599,'The recovered Rician factors are linear 15 and 99. These archive settings are kept apart from the journal reconstruction.',14,MUTED)
    return c.finish()


def other():
    q=read('other-panels')
    methods=('NoRIS20','RandRIS20','AO20','AO100')
    c=header('Figures 2 and 5    |    The effect of iteration count',
        'Six users in the close layout     ·     Instantaneous CSI at a satellite Rician factor of 99 (linear)',methods,628)
    a=axis(c,79,200,457,290,'Fig. 2     /     Mean sum rate (bit/s/Hz)',range(0,121,20),range(0,25,4),'Iteration')
    b=axis(c,651,200,454,290,'Fig. 5     /     Empirical CDF',range(6,23,2),[0,.2,.4,.6,.8,1],'Sum rate (bit/s/Hz)')
    for m,v in q['bank'].items():
        curve(c,a,[(z['index'],z['paper'])for z in q['report']['series']if z['method']==m],C[m],'paper',6)
        curve(c,a,enumerate(v['mean_path'],1),C[m],'line')
        seq=sorted(v['final']);n=len(seq)
        pts=' '.join(f'{b[0](x):.3f},{b[1](p):.3f}' for t,x in enumerate(seq)for p in (t/n,(t+1)/n))
        c.out.append(f'<polyline points="{pts}" stroke="{C[m]}" stroke-width="2.3" fill="none"/>')
        curve(c,b,[(z['paper'],z['probability'])for z in q['report']['cdf']if z['method']==m],C[m],'paper',5.5)
    c.label(32,579,'Curves end at the recorded lengths. AO20 and AO100 use different counts of distinct trajectories.',15,INK)
    c.label(32,604,'The right panel uses empirical ranks. Its open rings mark three independently read quantiles for each method.',14,MUTED)
    return c.finish()


def sweeps():
    data=read('other-panels')['report']['axes']
    ref=json.loads((INSTANT/'reference.json').read_bytes())['readings']
    methods=('NoRIS20','RandRIS20','AO20','AO100')
    c=header('Figures 8 and 9    |    Recovered operating points',
        'Instantaneous sum rate in bit/s/Hz     ·     A missing numeric record breaks its curve.',methods,603)
    groups=[
        ('8a','8a     /     Six users',range(0,28,3),range(0,51,10),'Nominal Rician factor (dB)',methods),
        ('8b','8b     /     Single user',range(0,22,3),range(0,16,3),'Nominal Rician factor (dB)',('NoRIS1','RandRIS1','AO20')),
        ('9','9     /     Seven settings',range(1,8),range(16,33,4),'Point index only',methods[:3])]
    for i,(key,title,xt,yt,lab,keys) in enumerate(groups):
        xy=axis(c,69+373*i,201,300,258,title,xt,yt,lab)
        for m in keys:
            lookup={z['nominal']//(4000 if key=='9' else 1):z for z in data if z['panel']==key and z['method']==m}
            j={'NoRIS20':0,'RandRIS20':1,'NoRIS1':0,'RandRIS1':1,'AO20':2,'AO100':4}[m]
            paper=ref[key]['values'][j]
            curve(c,xy,zip([x//(4000 if key=='9'else 1) for x in ref[key]['x']],paper,strict=True),C[m],'paper',6.5)
            curve(c,xy,[(x,lookup.get(x,{}).get('mean'))for x in xt],C[m])
    c.label(32,553,'8a and 8b use powers of two in the archive. The nominal 3 dB steps differ by up to 0.10 dB.',15,INK)
    c.label(32,580,'9 compares the order of the points. The old geometry used 20 elements and a different gain scale.',14,MUTED)
    return c.finish()


def comparison():
    c=header('Corrected statistical design    |    One protection target for all 18 layouts',
        'Solid lines give a moment score in bit/s/Hz. The lower row evaluates each selected beam on 1,000 paired channels.',
        ('NoRIS','TwoStage','AO','Aligned'),932,False)
    target=read('admission')['common']
    c.label(1115,116,f'Protected target   {target:.5f}',14,MUTED,'end')
    for i,db in enumerate([0,10,20]):
        z=read('physical-common-'+str(db))['rows']
        top=axis(c,69+i*373,199,300,235,f'{db} dB     /     Moment score',range(1,7),range(0,21,4),'Hotspot users')
        bottom=axis(c,69+i*373,594,300,212,f'{db} dB     /     Mean realized rate',range(1,7),range(0,21,4),'Hotspot users')
        for m in ('NoRIS','TwoStage','Aligned','AO'):
            a=[(y['U'],y['points'][m]['moment'])for y in z]
            b=[(y['U'],y['points'][m]['mc']['mean'])for y in z]
            for axis_xy,values in ((top,a),(bottom,b)):
                curve(c,axis_xy,values,C[m],'dashed' if m=='Aligned'else 'points',7. if m=='Aligned'else 3.4)
    c.label(32,899,'Open violet markers show the two-stage candidate set with steering-vector alignment added. Several curves coincide.',15,MUTED)
    return c.finish()


def scheduled():
    c=header('Serving every hotspot user    |    Time sharing at a fixed surface',
        'Moment sum rate in bit/s/Hz     ·     Scheduling splits time inversely to the rates of the single-user slots.',
        ('Refined','Service','NoRIS'),606,False)
    for i,db in enumerate([0,10,20]):
        items=read('physical-common-'+str(db))['rows']
        xy=axis(c,69+i*373,202,300,255,f'Satellite factor   {db} dB',range(1,7),range(0,21,4),'Hotspot users')
        curve(c,xy,[(z['U'],z['points']['Refined']['moment'])for z in items],C['Refined'])
        for m,label in [('NoRIS','NoRIS'),('Refined','Service')]:
            curve(c,xy,[(z['U'],z['scheduled'][m]['sum'])for z in items],C[label])
    c.label(32,551,'The top objective maximizes sum rate. It can switch users off. Both scheduling curves give each user the same positive rate.',15,INK)
    c.label(32,580,'Each slot has its own active beams and the same protected-user target. Surface coefficients stay fixed across slots.',14,MUTED)
    return c.finish()


def make():
    return dict(historical=stat_figure(),users=instant(),cdf=other(),sweeps=sweeps(),corrected=comparison(),
                scheduled=scheduled())


if __name__=='__main__':
    for label,svg in make().items():
        path=HERE/(label+'.svg')
        if path.exists():
            if path.read_text('utf8')!=svg:raise ValueError('unexpected chart '+label)
        else:
            with path.open('x',encoding='utf8',newline='\n')as f:f.write(svg)
        print(path.name)
