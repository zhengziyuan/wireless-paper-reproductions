"""SVG of all four fixed-orientation, bridge-off sweeps."""
import math
from html import escape


def chart(q):
    ink='#122e42'; grey='#536c7e';rule='#dbe6eb';sea='#006b66';blue='#2665aa';orange='#b04322'
    svg=['<svg xmlns="http'+'://www.w3.org/2000/svg" width="1180" height="1240" viewBox="0 0 1180 1240">',
         '<title>Fixed BS without a reflected path</title>',
         '<desc>Four settings with utility, sum rate and normalized sensing error. Each replay marker uses all 100 returned channel states.</desc>',
         '<rect width="1180" height="1240" fill="#fff"/><g font-family="Segoe UI,Arial,sans-serif">']
    def label(x,y,t,size=15,color=ink,weight=400,align='start'):
        svg.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{weight}" fill="{color}" text-anchor="{align}">{escape(str(t))}</text>')
    def line(x,y,u,v,c,w=1):
        svg.append(f'<path d="M{x:.2f} {y:.2f}L{u:.2f} {v:.2f}" fill="none" stroke="{c}" stroke-width="{w}"/>')
    def dot(x,y,c,r):
        if c==blue:
            svg.append(f'<rect x="{x-r:.2f}" y="{y-r:.2f}" width="{2*r}" height="{2*r}" fill="none" stroke="{c}" stroke-width="1.8"/>')
        else:
            svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}"/>')
    label(37,44,'ISAC   /   Fixed BS without a reflected path',29,weight=700)
    label(37,76,'All returned states, including iteration limits    ·    100 channels at each point    ·    Both reflections disabled',17,grey)
    for x,text,c,r in [(43,'Preprint v2',orange,5),(235,'Python mean ± 1 SE',sea,4),(493,'MATLAB mean',blue,6)]:
        dot(x,110,c,r);label(x+14,115,text,16)
    label(1130,115,'Overlapping markers retain both results',15,grey,align='end')
    axes=('Power (dBm)   ·   b = 0','Power (dBm)   ·   b = 2','BS elements   ·   b = 0','Users   ·   b = 2')
    for i,axis in enumerate(axes):
        y=145+i*250
        line(38,y,1142,y,rule)
        label(38,y+28,axis,19,weight=650)
        for j,(key,head) in enumerate(zip(('utility','rate','nmse'),('Utility','Sum rate (bit/s/Hz)','NMSE'))):
            values=[z for z in q['scores']if z['slot']//5==i and z['metric']==key and not z['reused']]
            assert len(values)==5
            coords=[v['reading']for v in values]+[v['matlab']['mean']for v in values]
            coords+=[v['python']['mean']+sign*v['python']['spread']for sign in (-1,1)for v in values]
            x=95+378*j
            label(x,y+56,f"Fig. {values[0]['figure']}    {head}",16,weight=600)
            unit=.02 if key=='nmse'else .5
            step=unit*math.ceil((max(coords)-min(coords))/(3*unit))
            step=max(step,unit)
            low=math.floor(min(coords)/step)*step
            high=math.ceil(max(coords)/step)*step
            if (high-low)/step<2:high+=step
            X=lambda h:x+17+65*h
            Y=lambda a:y+206-132*(a-low)/(high-low)
            for h in range(round((high-low)/step)+1):
                level=low+h*step
                line(x,Y(level),x+295,Y(level),rule)
                label(x-9,Y(level)+5,format(level,'.2f'if key=='nmse'else 'g'),13,grey,align='end')
            for l,v in enumerate(values):
                label(X(l),y+228,v['x'],14,grey,align='middle')
                if l>0:
                    u=values[l-1]
                    line(X(l-1),Y(u['reading']),X(l),Y(v['reading']),orange,2)
                    line(X(l-1),Y(u['python']['mean']),X(l),Y(v['python']['mean']),sea,2.2)
            for l,v in enumerate(values):
                dot(X(l),Y(v['reading']),orange,4.7)
                mu=v['python']['mean']
                e=v['python']['spread']
                line(X(l),Y(mu-e),X(l),Y(mu+e),sea,1.4)
                for sign in (-1,1):line(X(l)-4,Y(mu+sign*e),X(l)+4,Y(mu+sign*e),sea,1.4)
                dot(X(l),Y(mu),sea,4)
                dot(X(l),Y(v['matlab']['mean']),blue,6.7)
    line(38,1148,1142,1148,rule)
    label(38,1179,'SE uses channel-to-channel variation. Stop conditions and exact differences are reported separately.',16,grey)
    label(38,1208,'Figures 14–16 at zero BS rotation repeat the 30 dBm setting with b = 2. Their readings are listed separately.',16,grey)
    svg.append('</g></svg>')
    return '\n'.join(svg)+'\n'
