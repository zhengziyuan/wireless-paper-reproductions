"""Render comparisons on the published abscissas with geometry-level uncertainty."""
import math
from charts import Chart, INK, TEAL, ORANGE, GRAY
from area import read, directory, METHODS, need, RELEASED


def subplot(c, data, label, x, y, w, h, xticks, yticks):
    X,Y=c.axes(x,y,w,h,xticks,yticks,label)
    python=[v for v in data if v['language']=='python']
    matlab=[v for v in data if v['language']=='matlab']
    for v in python:
        a=X(v['point'])
        lo,hi=Y(v['mean']-v['se']),Y(v['mean']+v['se'])
        c.line([(a,lo),(a,hi)],'#76B5B1',1.3)
        for height in [lo,hi]:
            c.line([(a-4,height),(a+4,height)],'#76B5B1',1.3)
    for subset,key,color,dash in [(python,'reference',INK,''),(python,'mean',TEAL,''),(matlab,'mean',ORANGE,'4 5')]:
        path=[(X(q['point']),Y(q[key])) for q in subset]
        need(all(x-1e-6<=u<=x+w+1e-6 and y<=v<=y+h for u,v in path),'visible points')
        c.line(path,color,3 if color==TEAL else 2,dash)
        if color!=ORANGE:
            for u,v in path:
                c.dot(u,v,color,3)

def ticks(group, user):
    if user:
        return list(range(0,51,10))
    low=min(min(v['mean']-v['se'],v['reference']) for v in group)
    high=max(max(v['mean']+v['se'],v['reference']) for v in group)
    step=1 if high-low<=5 else 2 if high-low<=10 else 3
    return list(range(step*math.floor(low/step),step*math.ceil(high/step)+1,step))


def render(f):
    data=read(directory(f)/'area-means.json')
    summary=read(directory(f)/'area-checks.json')
    user=f==12
    title='User count' if user else 'Motion region'
    caption='κ = 6, users on the horizontal axis' if user else (
        ('N = 6, M = 5' if f==9 else 'N = 4, M = 3')+', region factor A on the horizontal axis')
    c=Chart('Figure '+str(f)+'   /   '+title, caption+'     /     Sum rate in bit/s/Hz     /     100 geometries × 1,000 draws',1110 if user else 925)
    for x,color,name,dash in [(45,INK,'EPS readings',''),(258,TEAL,'Python',''),(445,ORANGE,'MATLAB','4 5')]:
        c.legend(x,109,color,name,dash)
    c.label(1030,114,'Whiskers show ±1 SE for Python',14,GRAY,'end')

    for j,m in enumerate(METHODS[:4 if user else 2]):
        group=[v for v in data if v['method']==m]
        axis=ticks(group,user)
        key='N' if user else 'kappa'
        for col,level in enumerate([6,8] if user else [6,100]):
            pts=[q for q in group if q[key]==level]
            tag='N' if user else 'κ'
            xx=list(range(1,level)) if user else [x/10 for x in range(5,14)]
            subplot(c,pts,f'{m}    /    {tag} = {level}',75+515*col,178+(209 if user else 292)*j,430,132 if user else 206,xx,axis)
    y=990 if user else 750
    c.line([(39,y),(1041,y)],'#D1DADE',1)
    c.label(43,y+32,'Largest difference from the published readings',18,weight=650)
    for j,lang in enumerate(['python','matlab']):
        v=summary['graphic_errors'][lang]['worst']
        method='Python' if j==0 else 'MATLAB'
        setup=f"N = {v['N']}, M = {v['M']}" if user else f"κ = {v['kappa']}, A = {v['point']}"
        c.label(43+518*j,y+64,f"{method}    /    {v['method']}    /    {setup}",15,GRAY)
        c.label(43+518*j,y+91,f"Mean {v['mean']:.4f}      EPS {v['reference']:.4f}      Δ {v['signed']:+.4f}",16,weight=600)
    if not user:
        c.label(43,y+136,'The fixed-array comparisons are in the numerical table. Only the two mobile methods have published lines.',15,GRAY)
    return c.finish()


if __name__=='__main__':
    for fig in RELEASED:
        need((directory(fig)/'area.svg').read_text(encoding='utf8')==render(fig),'comparison graphic')
        print('Rebuilt Figure',fig)

