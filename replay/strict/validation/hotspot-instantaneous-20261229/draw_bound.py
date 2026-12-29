"""Compare fixed and variable-phase limits to the reference, preserving scale."""
from figures import Chart, FIVE, INK, GRAY, TEAL, ORANGE, BLUE, LABELS
from instant import need,read
from chapter_summary import HERE


def diagram(q):
    c=Chart('What can a different optimizer change?',
        'Upper bounds on mean sum rates for 1,000 channels per setting. The limits use only the reconstructed channel inputs.',1017)
    c.legend(42,111,TEAL,'Numerical upper bound')
    c.dot(333,111,ORANGE,5)
    c.label(349,116,'Chapter reading',15)
    c.label(1040,116,'Sum rate in bit/s/Hz',14,GRAY,'end')
    c.label(42,166,'Figure 4b   /   20 dB, six hotspot users',18,weight=650)
    panel=q['figures']['20'][0]
    x=lambda v:174+28*v
    for j in range(0,21,4):
        c.line([(x(j),198),(x(j),391)],'#DEE6EB',1)
        c.label(x(j),414,j,13,GRAY,'middle')
    for a,t in ((845,'Upper bound'),(942,'Reading'),(1037,'Margin')):
        c.label(a,186,t,13,GRAY,'end',600)
    for i,k in enumerate(FIVE):
        d=panel['methods'][k]
        h=212+41*i
        c.label(40,h+5,LABELS[k],16,weight=600)
        c.line([(x(0),h),(x(d['ceiling']),h)],TEAL,7)
        c.line([(x(d['ceiling']),h),(x(d['reading']),h)],'#8A99A3',1.5,'3 4')
        c.dot(x(d['reading']),h,ORANGE,5)
        for a,key in ((845,'ceiling'),(942,'reading'),(1037,'margin')):
            c.label(a,h+5,format(d[key],'.3f'),15,INK,'end')
    c.label(42,456,'Margin subtracts the reading allowance and the upper bound from the chapter value.',14,GRAY)
    c.line([(36,485),(1044,485)],'#CCD8E0',1)
    c.label(42,526,'Figure 9   /   12 dB, six hotspot users',18,weight=650)
    series=q['figures']['12']
    for i,(title,keys) in enumerate((('No RIS and random RIS',['NoRIS','RandRIS']),
                                      ('Optimized phase',['AO20','TwoStage','AO100']))):
        left=74+511*i
        X,Y=c.axes(left,601,432,248,list(range(4,29,4)),[0,5,10,15,20,25,30],title)
        for j,k in enumerate(keys):
            values=[(X(p['elements']/1000),p['methods'][k])for p in series]
            if i==0 or j==0:
                c.line([(a,Y(d['ceiling']))for a,d in values],TEAL,3,'5 4'if i==0 and j==0 else '')
            for a,d in values:
                c.dot(a,Y(d['reading']),ORANGE,3.8)
    c.label(540,901,'Reflecting elements per subsurface, in thousands',15,GRAY,'middle')
    c.label(41,942,'The dashed bound holds without RIS. The solid bound on the right covers every unit-modulus phase choice.',15,weight=600)
    c.label(41,977,'Dots include all five methods. These bounds apply to this finite channel bank. The original channel files remain unavailable.',14,GRAY)
    return c.finish()


if __name__=='__main__':
    q=read(HERE/'bounds.json')['report']
    need(diagram(q)==(HERE/'limits.svg').read_text(encoding='utf8'),'bound chart')
    print('Bounds chart verified.')
