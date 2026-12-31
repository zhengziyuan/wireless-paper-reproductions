"""Make the direct-link tables and independent weight-sweep figure."""
from html import escape
import math,io,csv


def table(q):
    out=io.StringIO(newline='')
    dest=csv.writer(out,lineterminator='\n')
    dest.writerow(['index','rho','language','rate','se_rate','nmse','se_nmse','utility','se_utility','all_stops',
                   'outer_stops','inner_caps','total_W_steps','blocked_full','partial_rate_min','partial_nmse_min',
                   'partial_nmse_max','better_return_count','mean_score_gain'])
    for row in q['points']:
        j=row['index']
        for lane in ('python','matlab'):
            x=row[lane]
            support=q['total'][lane]['support']
            dest.writerow([j,row['weight'],lane,*[x[m][k]for m in ('rate','nmse','utility')for k in ('mean','se')],
                           *[x[k]for k in ('full','outer_passes','caps','inner','blocked_full','minimum_rate',
                                            'minimum_nmse','maximum_nmse')],
                           support['per_weight'][j],support['mean_gains'][j]])
    return out.getvalue()


def figure(q):
    ink='#112e42';grey='#4d6878';rule='#dce7eb';sea='#00746d';blue='#305aa5';orange='#a0401a'
    out=['<svg xmlns="http'+'://www.w3.org/2000/svg" width="1180" height="790" viewBox="0 0 1180 790">',
         '<title>ISAC weight sweep with the reflecting path removed</title>',
         '<desc>Four panels cover every weight. '
         'Each weight uses one hundred channels, including all capped runs. '
         'The last panel compares feasible points from other weights on the same channel.</desc>',
         '<rect width="1180" height="790" fill="#fff"/><g font-family="Segoe UI,Arial,sans-serif">']
    def label(x,y,t,size=15,c=ink,weight=400,anchor='start'):
        out.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{c}" font-weight="{weight}" text-anchor="{anchor}">{escape(str(t))}</text>')
    def line(x,y,u,v,c=rule,w=1):
        out.append(f'<path d="M{x:.2f} {y:.2f}L{u:.2f} {v:.2f}" stroke="{c}" stroke-width="{w}" fill="none"/>')
    def marker(x,y,n):
        if n==0:
            out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.4" fill="{sea}"/>')
        else:
            out.append(f'<rect x="{x-5:.2f}" y="{y-5:.2f}" width="10" height="10" stroke="{blue}" stroke-width="1.6" fill="none"/>')
    label(37,43,'ISAC   /   How the sensing weight changes the direct-link solution',28,weight=700)
    label(38,75,'Fixed BS    ·    No reflected path    ·    2 users    ·    1 W    ·    100 common channels per point    ·    All returns included',17,grey)
    for x,t,i in ((45,'Python',0),(166,'MATLAB',1)):
        marker(x,110,i);label(x+14,115,t,16)
    label(1143,115,'Additional comparison, separate from the four original Figure 17 traces',16,orange,anchor='end')
    pts=q['points']
    names=('python','matlab')
    for n,(key,title,detail) in enumerate([
        ('rate','Mean rate  ·  bit/s/Hz','Bars show one standard error across channels in Python'),
        ('nmse','Mean sensing NMSE','Smaller values indicate less pattern error'),
        ('full','All stopping tests met  ·  channels','Both W and outer iterations must pass'),
        ('better','Improved by a different return  ·  channels','Score gain above 10⁻⁶ at the stated weight')]):
        x=38+570*(n%2);y=139+291*(n//2)
        line(x,y,x+532,y)
        label(x,y+29,title,19,weight=650);label(x,y+54,detail,15,grey)
        left=x+74;right=x+515;top=y+82;base=y+231
        X=lambda v:left+(right-left)*(math.log10(v)+1)/4
        marked=key in ('rate','nmse')
        if marked:
            z=[p[l][key]['mean']+sign*p[l][key]['se']for l in names for p in pts for sign in (-1,1)]
            a=min(z);b=max(z);width=max(.0005,b-a)
            scale=10**math.floor(math.log10(width/4))
            step=next(v*scale for v in (1,2,2.5,5,10)if v*scale>=width/4)
            lo=math.floor(a/step)*step;hi=math.ceil(b/step)*step
        else:lo=0;hi=100;step=25
        Y=lambda v:base-(base-top)*(v-lo)/(hi-lo)
        for i in range(round((hi-lo)/step)+1):
            v=lo+step*i
            line(left,Y(v),right,Y(v));label(left-11,Y(v)+5,f'{v:.5g}',14,grey,anchor='end')
        for v in (.1,1,10,100,1000):
            line(X(v),top,X(v),base)
            label(X(v),base+22,v,14,grey,anchor='middle')
        label((left+right)/2,base+45,'Sensing weight ρ  ·  log scale',15,grey,anchor='middle')
        for k,l in enumerate(names):
            values=[]
            for i,p in enumerate(pts):
                u=p[l]
                v=u[key]['mean'] if marked else (u['full'] if key=='full' else q['total'][l]['support']['per_weight'][i])
                xx=X(p['weight']);yy=Y(v);values.append((xx,yy))
                if k==0 and marked:
                    se=u[key]['se']
                    line(xx,Y(v+se),xx,Y(v-se),'#8fc5be',1.2)
            for (x1,y1),(x2,y2) in zip(values,values[1:]):line(x1,y1,x2,y2,[sea,blue][k],1.5)
            for x1,y1 in values:marker(x1,y1,k)
    label(38,755,'Each weight starts from the same initial beam on each channel. '
          'Overlapping markers retain both results.',16,grey)
    out.append('</g></svg>')
    return '\n'.join(out)+'\n'
