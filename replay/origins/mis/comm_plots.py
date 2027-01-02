"""Draw Figures 7 to 11 on both angular conventions without plotting libraries."""
import argparse
from chartformat import *
from aperture import COMM


def beam(data,reference):
    c=Canvas(1180,909,'7 – 8     |     Beams selected by the sliding layer',
        'Linear SNR at 45° polar angle.  The colored curves use the recovered column convention.  The lower row exchanges the axes.')
    for i,name in enumerate(['Offset 1','Offset 2','Offset 3','Offset 4','Stationary']):
        key(c,64+i*175,110,name,(*COLORS[:4],INK)[i],dot=False)
    key(c,956,110,'v1 sample',MUTED,'4 5',False)
    for j,(name,law) in enumerate([('columns','Column cosine'),('rows','Row cosine')]):
        for i,f in enumerate([7,8]):
            p=data[f'{name}-{f}'];x=p['x']
            values=p['values']
            uplim=[0.,.01,.02,.03,.04]if not i else [0.,.04,.08,.12,.16]
            xy=axis(c,89+i*567,191+j*346,470,220,
                f'Fig. {f}     {law}    ·    '+('1 × 2'if i==0 else '2 × 2'),
                range(-90,91,30),uplim,'Azimuth (degrees)')
            for z in reference[i]['y']:line(c,xy,x,z,'#93a4b0',1.4,False)
            for l,v in enumerate(values):
                line(c,xy,x,v,INK if l==len(values)-1 else COLORS[l],2.25 if l<len(values)-1 else 1.8)
            for a in [-60,-20,20,60]:
                ii=int(np.argmin(abs(np.array(x)-a)))
                c.dot(xy[0](x[ii]),xy[1](max(v[ii]for v in values[:-1])),INK,3.1,True)
    c.label(32,850,'Open points mark the strongest sliding-layer response near the four user directions on the display grid.',15,INK)
    c.label(32,878,'Offset colors follow row-major order. Powers in the calculations use the exact user angles. The v1 source calls these Figures 6 and 7.',14,MUTED)
    return c.finish()


def heat(rows,title='columns',readings=False):
    tag='Readings in v1 (Fig. 8)'if readings else ('Column cosine'if title=='columns'else 'Row cosine')
    rows=[r for r in rows if int(r['figure'])==9]
    side=[6,8,10]
    value='readout'if readings else 'ratio'
    largest=max(float(r[value])for r in rows)
    low=min(1.,min(float(r[value])for r in rows))
    high=max(2.,math.ceil(largest*2)/2)
    c=Canvas(1450,1586,'9     |     How the dimensions of the second layer affect the weakest user',
             tag+'     ·     Each cell shows the worst-user SNR divided by the corresponding stationary SNR.  Higher is better.')
    c.label(34,119,'MS 2 rows increase upward. Columns increase to the right.',15,INK,bold=True)
    for i in range(201):rectangle(c,956+i*2,99,2.1,15,ramp(COOL,i/200))
    for i in range(5):c.label(956+i*100,137,f'{low+i*(high-low)/4:.2f}',13,MUTED,'middle')
    for j,k in enumerate([8,16,32]):
        for i,m in enumerate(side):
            x=81+i*474;y=209+j*451
            size=371;inc=size/m
            subset=[r for r in rows if int(r['users'])==k and int(r['first_rows'])==m]
            need(len(subset)==m*m,'heat grid')
            c.label(x,y-18,f'MS 1   {m} × {m}      /      {k} users',18,INK,bold=True)
            for u in range(m):
                c.label(x+(u+.5)*inc,y+size+21,u+1,14,MUTED,'middle')
                c.label(x-14,y+size-(u+.5)*inc+5,u+1,14,MUTED,'end')
            for r in subset:
                h,w=int(r['second_rows']),int(r['second_cols'])
                z=float(r[value]);s=(z-low)/(high-low)
                z0=x+(w-1)*inc;z1=y+(m-h)*inc
                rectangle(c,z0,z1,inc-.8,inc-.8,ramp(COOL,s))
                c.label(z0+inc/2,z1+inc/2+4.2,f'{z:.2f}',{6:16,8:14,10:12}[m],
                        'white'if s>.62 else INK,'middle',s>.62)
    c.label(32,1560,'The upper right corner uses two equally sized layers. Only one placement remains. The calculation reuses the stationary solution.',15,MUTED)
    return c.finish()


def split(rows,name):
    cols=name=='columns'
    c=Canvas(1250,1174,'10     |     Splitting a fixed number of cells between layers',
            ('Column cosine' if cols else 'Row cosine')+'     ·     Worst-user SNR in linear units. The horizontal axis counts mobile cells.')
    key(c,66,110,'Narrower first layer',GREEN)
    key(c,330,110,'Shorter first layer',ORANGE)
    key(c,580,110,'All cells fixed',INK,'5 5',False)
    c.dot(836,110,MUTED,4,True)
    c.label(851,115,'v1 readings for the same split',14,MUTED)
    for j,k in enumerate([8,16,32]):
        for i,m in enumerate([8,10,12]):
            sub=[r for r in rows if int(r['figure'])==10 and int(r['users'])==k and
                     int(r['first_rows'])*int(r['first_cols'])+int(r['second_rows'])*int(r['second_cols'])==m*m]
            need(len(sub)==m+2,'splits')
            bins=range(0,m*m//2+1,m)
            yt=ticks([float(r[q])for r in sub for q in ('readout','score','sms_total')])
            xy=axis(c,73+i*405,188+j*321,322,189,f'{m*m} cells    ·    {k} users',bins,yt,'MS 2 elements')
            c.line(xy[0](0),xy[1](float(sub[0]['sms_total'])),xy[0](bins[-1]),
                    xy[1](float(sub[0]['sms_total'])),INK,1.6,'5 5')
            for scheme,col in [(1,GREEN),(2,ORANGE)]:
                trial=[r for r in sub if int(r['split'])==scheme]
                x=[int(r['second_rows'])*int(r['second_cols'])for r in trial]
                need(x==list(bins),'split labels')
                outcome(c,xy,x,[float(r['score'])for r in trial],col)
                curve(c,xy,zip(x,[float(r['readout'])for r in trial],strict=True),col,'paper',3.8)
    c.label(33,1120,'The coincident values at zero use the full stationary aperture. The right endpoint stacks two identical shapes.',15,INK)
    c.label(33,1148,'Both splits use the same total number of physical cells. The moving layer changes the number of positions and the effective aperture.',14,MUTED)
    return c.finish()


def demand(rows,name,slots):
    c=Canvas(1190,743,'11     |     How many directions can a fixed pair of layers serve?',
             ('Column cosine'if name=='columns'else 'Row cosine')+'     ·     Worst-user SNR. Solid curves use the same phase vectors across users.')
    legend(c,['36 mobile cells','16 mobile cells','4 mobile cells','Stationary'],x=76,step=210,colors=[GREEN,ORANGE,BLUE,INK])
    c.dot(920,110,MUTED,4,True);c.label(932,115,'Preprint v1',14,MUTED)
    exact={r['code']:r for r in slots}
    for i,m in enumerate([1,8]):
        sub=[r for r in rows if int(r['figure'])==11 and int(r['first_rows'])==m]
        xy=axis(c,80+i*575,200,483,367,'First layer    '+('1 × 64'if not i else '8 × 8'),
                range(2,17,2),[0,10,20,30,40,45],'Users')
        for size,col in zip([36,16,4],COLORS[:3],strict=True):
            d=[r for r in sub if int(r['second_rows'])*int(r['second_cols'])==size]
            x=[int(r['users'])for r in d];y=[float(r['score'])for r in d]
            need(x==list(range(2,17,2)),'group sizes')
            outcome(c,xy,x,y,col)
            curve(c,xy,zip(x,[float(r['readout'])for r in d],strict=True),col,'paper',4.)
            for row in d:
                if row['case']in exact:
                    zz=xy[1](exact[row['case']]['peak']);z=xy[0](int(row['users']))
                    c.line(z-7,zz,z+7,zz,col,3)
        line(c,xy,x,[float(r['sms'])for r in d],INK,1.9,False)
        c.line(xy[0](2),xy[1](40.96),xy[0](16),xy[1](40.96),MUTED,1.1,'2 4')
    c.label(32,677,'Short horizontal ticks show analytical maxima where the target set reduces to two distinct response vectors or fewer.',15,INK)
    c.label(32,707,'The dotted limit is 40.96 for a separately steered 64-cell beam. Independent phase profiles per user have a different cost.',14,MUTED)
    return c.finish()


def make():
    data=read(HERE/'patterns.json')
    ref=read(COMM/'preprint/references.json')['angles']
    z={'comm-beams':beam(data,ref)}
    for name in ('columns','rows'):
        records=load_table('comm-'+name)
        z['comm-grid-'+name]=heat(records,name)
        if name=='columns':z['comm-v1-grid']=heat(records,name,True)
        z['comm-splits-'+name]=split(records,name)
        z['comm-users-'+name]=demand(records,name,read(HERE/'slots.json')['pairs'])
    return z


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output')
    chartfile(make(),parser.parse_args().output)
