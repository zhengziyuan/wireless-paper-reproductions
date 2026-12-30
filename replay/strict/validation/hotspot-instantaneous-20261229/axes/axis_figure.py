"""Display the chapter coordinates against independent finite-bank upper bounds."""
from axis_report import HERE,read,need,FIVE
from figures import Chart,INK,GRAY,TEAL,ORANGE,BLUE,LABELS
from math import ceil


def grid(title,panels,report):
    c=Chart(title,'Upper bounds on 1,000 channels per setting. Dots show chapter readings. Rate units are bit/s/Hz.',1020)
    c.legend(40,113,TEAL,'Upper bound')
    c.dot(254,113,ORANGE,5)
    c.label(268,118,'Reading above the bound',14)
    c.dot(532,113,BLUE,5)
    c.label(546,118,'Inconclusive',14)
    c.dot(703,113,GRAY,5)
    c.label(717,118,'No feasible full bank',14)
    cols=[(FIVE[0],),(FIVE[1],),tuple(FIVE[2:])]
    for row,label in enumerate(panels):
        top=161+row*411
        v=report['axes'][label]
        points=v['points']
        if label[0]=='4':
            key='U'
            name=f"{points[0]['db']} dB   /   Hotspot users"
        else:
            key='db'
            name=f"{points[0]['U']} hotspot "+('user'if label=='8b'else 'users')+'   /   Satellite Rician factor in dB'
        c.label(38,top,'Figure '+label+'   /   '+name,18,INK,weight=650)
        c.label(1035,top,f"{v['above']} of {v['comparable']} comparable readings above",15,GRAY,'end')
        ticks=[p[key]for p in points]
        hmax=max(max(d['ceiling'] or 0,d['reading'])for p in points for d in p['methods'].values())
        step=2 if hmax<=12 else 5 if hmax<=30 else 10
        height=step*ceil(hmax/step)
        for j,s in enumerate(cols):
            x=68+342*j
            X,Y=c.axes(x,top+70,275,212,ticks,list(range(0,height+1,step)),
                       LABELS[s[0]] if len(s)==1 else 'Optimized phases')
            line=[]
            for p in points+[None]:
                if p is None or p['infeasible']:
                    if len(line)>=2:c.line(line,TEAL,2.75)
                    if len(line)==1:c.dot(*line[0],TEAL,3)
                    line=[]
                else:
                    line.append((X(p[key]),Y(p['methods'][s[0]]['ceiling'])))
            for p in points:
                for tag in s:
                    t=p['methods'][tag]
                    c.dot(X(p[key]),Y(t['reading']),GRAY if t['outside'] is None else ORANGE if t['outside']else BLUE,3.3)
        c.line([(38,top+355),(1042,top+355)],'#CCD8E0',1)
    c.label(37,961,'One uniform phase bound covers AO20, AO100 and two-stage updates. Some points coincide.',15,weight=600)
    c.label(37,990,'A break in the bound indicates at least one draw needs more than 100 W for the protected users alone.',14,GRAY)
    return c.finish()


def curves(q):
    return dict(users=grid('User-count sweep at 10 and 20 dB',['4a','4b'],q),
                rician=grid('Satellite Rician factors for six users and one user',['8a','8b'],q))


if __name__=='__main__':
    for name,svg in curves(read(HERE/'results.json')).items():
        need(svg==(HERE/(name+'.svg')).read_text(encoding='utf8'),'figure')
    print('Checked both sweeps.')
