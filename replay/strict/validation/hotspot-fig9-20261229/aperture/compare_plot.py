"""Plot six endpoints on common rate axes and show the independent-stream differences."""
from pathlib import Path
import sys
import math
HERE=Path(__file__).resolve().parent
if __name__=='__main__':
    sys.path[:0]=[str(HERE.parent),str(HERE.parents[1]/'hotspot-instantaneous-20261229')]
from figures import Chart,INK,GRAY,TEAL,ORANGE,BLUE,LABELS
from instant import read,need


def chart(result):
    ticks=list(range(4,29,4))
    methods=('NoRIS','RandRIS','TwoStage','AO20','AO100','AO')
    names=dict(LABELS,AO='AO at termination')
    c=Chart('Hotspot sum rate by reflector size',
        'Figure 9    /    12 dB satellite link, 6 hotspot and 10 protected users. Each point includes 1,000 realizations.',1156)
    c.legend(38,109,TEAL,'Python')
    c.legend(190,109,BLUE,'MATLAB','6 3')
    c.legend(342,109,ORANGE,'Chapter')
    c.label(1036,114,'Horizontal axis in thousands of elements per subsurface',14,GRAY,'end')
    c.label(40,154,'Mean rate  /  bit/s/Hz',18,INK,weight=650)
    wide=max(abs(q['curves'][k]['difference'])for k in methods for q in result['differences'])
    wide=max(wide,max(2*t['curves'][k]['independent_se']for k in methods for t in result['differences']))
    h=math.ceil(20*wide)/20
    for i,k in enumerate(methods):
        left=68+(i%3)*340
        top=202+(i//3)*304
        X,Y=c.axes(left,top,286,152,ticks,[0,10,20,30],names[k])
        for lang,color,dash in [('py',TEAL,''),('mt',BLUE,'6 3'),('chapter',ORANGE,'')]:
            if k=='AO' and lang=='chapter':continue
            group=result['py' if lang=='chapter'else lang]['series']
            vals=[t['curves'][k]['reading' if lang=='chapter'else 'mean'] for t in group]
            need(0<=min(vals)<=max(vals)<=30,'plot range')
            pts=[(X(x),Y(y))for x,y in zip(ticks,vals,strict=True)]
            c.line(pts,color,2.6 if lang=='py'else 2.,dash)
            for x,y in pts:
                c.dot(x,y,color,4 if lang=='py' else 2.5)
        y=top+225
        c.label(left,top+199,'Python − MATLAB',12,GRAY)
        c.line([(left,y),(left+286,y)],'#9CB2BD',1)
        for v,t in zip(ticks,result['differences'],strict=True):
            delta=t['curves'][k]
            a=delta['difference']*22/h
            e=2*delta['independent_se']*22/h
            c.line([(X(v),y-e),(X(v),y+e)],'#B9CCD3',6)
            c.dot(X(v),y-a,INK,3.)
    c.label(42,802,f'Small panels span ±{h:g} bit/s/Hz. The pale bars show ±2 standard errors around zero for two independent streams.',14,GRAY)
    c.label(42,826,'Each dot is a difference of sample means. The figure gives no reading for the final AO iterate.',14,GRAY)
    c.line([(42,852),(1038,852)],'#DCE4E9',1)
    c.label(42,888,'Original stopping conditions',20,weight=650)
    c.label(42,915,'Realizations passing all beam and phase stops out of 1,000. The rate curves retain runs at an iteration limit.',14,GRAY)
    for j,(key,lab)in enumerate([('elements','Elements'),('py','Python'),('mt','MATLAB')]):
        y=955+j*40
        c.label(44,y,lab,16,INK,weight=650)
        for t,k in enumerate(ticks):
            val=k*1000 if j==0 else result[key]['series'][t]['passed']
            c.label(237+t*126,y,f'{val:,}',16,INK if j==0 else TEAL if j==1 else BLUE,'middle',600)

    c.line([(42,1063),(1038,1063)],'#DCE4E9',1)
    c.label(42,1097,'The initial phase and fading are paired across aperture sizes within each language. The two random streams differ.',14,GRAY)
    c.label(42,1123,'No RIS uses a single shared solution per realization. AO 20 and AO 100 keep the terminal state after an early stop.',14,GRAY)
    return c.finish()


if __name__=='__main__':
    svg=chart(read(HERE/'summary.json'))
    need(svg==(HERE/'comparison.svg').read_text(encoding='utf8'),'chart data')

