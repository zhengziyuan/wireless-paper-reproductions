"""Plot physical echo sweeps for the catalogue and preprint settings."""
import argparse
from chartformat import *
from aperture import SENSE
from sense_grid import get

SCALES=('single_PRI','archive')
TITLES=['Transmit power','Size at fixed travel','Size at fixed second layer','Number of directions']
AXES=['Power (dBm)','First-layer side (cells)','First-layer side (cells)','Azimuth count']
COMPARATORS=['MIS','RIS continuous','RIS 2-bit','RIS 1-bit']


def groups(fig,r):
    m,n=int(r['m']),int(r['n'])
    if fig in (7,8):return int(r['power']),str(n)
    if fig in (9,10):return m,str(n-m)
    if fig in (11,12):return m,str(n)
    return int(r['azimuths']),f"{n}/{r['polar']}"


def series(data,v1,fig,polar=False):
    result={}
    for r in data:
        if int(r['figure'])!=fig:continue
        x,k=groups(fig,r)
        z=result.setdefault(k,{})
        point=z.setdefault(x,{})
        point[r['scale']]=float(r['result'])if r['result']else None
        if not r['result']:point['fallback-'+r['scale']]=float(r['stationary_fallback'])
    if polar:result={k:{}for k in result}
    if fig>=13 and not polar:return result
    for row in v1:
        if int(row['v1'])+3!=fig:continue
        x=int(float(row['axis']));key=row['curve']
        need(key in result,'reference label')
        z=result[key].setdefault(x,{})
        z['reading']=float(row['readout'])
        for name in SCALES:
            val=float(row[name])if row[name]else None
            if name in z:
                need(z[name]==val or abs(z[name]-val)<1.e-7,'same grid value')
            else:
                z[name]=val
                z['addon']=not polar
    return result


def fan(plan,fig):
    if fig in (7,8):return ('Second side',('6','7','8','9'))
    if fig in (9,10):return ('Side difference',('-1','-2','-3','-4'))
    if fig==11:return ('Second side',('8','9','10'))
    if fig==12:return ('Second side',('5','6','7'))
    return ('Side / polar count',('17/2','16/2','15/2','16/3'))


def trace(c,xy,data,lane,color,readouts):
    pairs=[(x,data[x].get(lane))for x in sorted(data)]
    need(all(lane in v for v in data.values()),'complete curve')
    last=None
    for x,y in pairs:
        if y is not None:
            if last:c.line(*last,xy[0](x),xy[1](y),color,2.15)
            c.dot(xy[0](x),xy[1](y),color,2.1 if data[x].get('addon')else 3.6)
            last=xy[0](x),xy[1](y)
        else:
            if 'fallback-'+lane in data[x]:
                y=xy[1](data[x]['fallback-'+lane])
                z=xy[0](x)
                c.line(z-3,y-3,z+3,y+3,color,2)
                c.line(z-3,y+3,z+3,y-3,color,2)
            last=None
    if readouts:
        for x in sorted(data):
            if 'reading'in data[x]:
                c.dot(xy[0](x),xy[1](data[x]['reading']),color,3.4,True)


def panel(data,v1,i,polar=False):
    f=7+2*i
    need(not polar or i==3,'polar comparison')
    family=f'{f} – {f+1}'if not polar else 'v1   10 – 11'
    points='Filled markers show the simulations. Open circles mark readings from the associated preprint panel.'
    if i==3 and not polar:points='Here the azimuth count varies. The preprint varies the polar count and has a separate plot.'
    c=Canvas(1170,1020,family+'     |     '+TITLES[i],'Worst-target SINR in dB. '+points)
    for j,fig in enumerate([f,f+1]):
        curves=series(data,v1,fig,polar)
        text,keys=fan(curves,fig)
        if polar:text='Side / azimuth count'
        need(set(curves)==set(keys),'curve names')
        c.label(71,116+423*j,text,15,INK,bold=True)
        for h,keyname in enumerate(keys):
            key(c,267+185*h,111+j*423,keyname,COLORS[h])
        x=sorted({a for z in curves.values()for a in z})
        if len(x)>10:x=x[::3]
        for l,name in enumerate(SCALES):
            vals=[z[name]for g in curves.values()for z in g.values()]
            vals+=[z['fallback-'+name]for g in curves.values()for z in g.values()if 'fallback-'+name in z]
            if name=='archive':vals+=[z['reading']for g in curves.values()for z in g.values()if 'reading'in z]
            ys=ticks(vals)
            intent='Geometric shift'if fig in (8,10,14) else 'Optimized'
            subtitle='single PRI'if not l else 'recovered coefficient'
            xy=axis(c,78+l*573,191+j*423,480,230,f'Fig. {fig-3 if polar else fig}    {intent}    /    {subtitle}',x,ys,'Polar count'if polar else AXES[i])
            for h,label in enumerate(keys):trace(c,xy,curves[label],name,COLORS[h],bool(l))
    notes=['The smaller points in the lower row fill the additional 1 dB steps in v1. Both layers are square. The first layer has 10 × 10 cells.',
           'Increasing the first side also increases the second side. The number of placements stays fixed for each colored line.',
           'Both panels use numerical phases. The layer sizes differ. Equal sizes leave just one stationary placement.',
           'A 20 × 20 first layer is shared across all directions. The label shows the second side and the number of polar angles.']
    if polar:notes[i]='The v1 curves vary the number of polar directions. The label shows the second side and the number of azimuths.'
    c.label(32,950,notes[i],14,INK)
    c.label(32,981,'The two echo coefficients are independent physical inputs. Reference values enter only the comparisons.',14,MUTED)
    return c.finish()


def comparators(records):
    c=Canvas(1170,1015,'15 – 16     |     Shared motion or one phase profile per target',
             'Worst-target SINR in dB. The independent RIS has 100 cells. Each MIS phase profile is shared across the target directions.')
    legend(c,COMPARATORS,x=83,step=213)
    c.dot(963,110,MUTED,4,True);c.label(977,115,'Fig. 15 reading',14,MUTED)
    for j,(field,headline)in enumerate([('archive','Recovered echo and incident phase'),('single_PRI','One pulse interval, normal incidence')]):
        for i,f in enumerate((15,16)):
            rows=[r for r in records if int(r['figure'])==f]
            x=sorted({int(r['x'])for r in rows})
            pool=[float(r[field])for r in rows]
            if not j:pool+=[float(r['normal'])for r in rows]
            if not j:pool+=[float(r['readout'])for r in rows if r['readout']]
            xy=axis(c,78+i*572,195+j*395,474,230,f'Fig. {f}    {headline}',x,ticks(pool),
                    'Power (dBm)' if i==0 else 'Azimuth count')
            for m,label in enumerate(COMPARATORS):
                r=[t for t in rows if t['label']==label]
                need([int(a['x'])for a in r]==x,'RIS ordering')
                outcome(c,xy,x,[float(t[field])for t in r],COLORS[m])
                if not j and not i:
                    curve(c,xy,zip(x,[float(t['readout'])for t in r],strict=True),COLORS[m],'paper',4.)
                if not j and m>=2:
                    for t in r:
                        z=xy[0](int(t['x']))
                        c.line(z-4,xy[1](float(t['normal'])),z+4,xy[1](float(t['normal'])),COLORS[m],2)
    c.label(32,933,'Small ticks in the top row set only the incident ramp to zero. With continuous phases this reparameterization preserves the optimum.',14,INK)
    c.label(32,963,'Figure 16 uses one inferred polar angle of 50° and 30 dBm. No original numerical ordinates are available for that comparison.',14,MUTED)
    return c.finish()


def histories(first,root):
    bank=read(root.parent/'mis-sensing-fig3-20261229/averages.json')['data']
    c=Canvas(1160,995,'5 – 6     |     Achieved performance and fairness residuals',
        'The upper row averages 6,000 starts per language. The lower row follows one selected run per normalization on the recovered geometry.')
    legend(c,['Original Python','Original MATLAB','Revised single PRI','Revised archive'],x=74,step=251)
    tracks=[bank['python'],bank['matlab']]
    steps=list(range(1,31))
    xt=[1,5,10,15,20,25,30]
    xy=axis(c,81,197,456,224,'Fig. 5    Mean epigraph variable (linear SINR)',xt,[30,35,40,45,50],'Outer iteration')
    pq=axis(c,662,197,444,224,'Fig. 6    Mean maximum violation, log10',xt,[-6,-5,-4,-3,-2,-1,0],'Outer iteration')
    for j,d in enumerate(tracks):
        line(c,xy,steps,d['eta'],COLORS[j],2.4,j==0)
        line(c,pq,steps,np.log10(d['q']),COLORS[j],2.4,j==0)
    paths=[first['designs'][z]['selected_AL']for z in SCALES]
    xt=[1,5,10,15,20]
    a=lambda t:10./np.log(10.)*np.asarray([r['achieved']for r in t])
    b=lambda t:np.log10(np.maximum(1.e-12,[r['violation']for r in t]))
    xy=axis(c,81,586,456,227,'Revised minimum (dB) at the current iterate',xt,ticks(np.concatenate([a(z)for z in paths])),'Outer iteration')
    pq=axis(c,662,586,444,227,'Revised violation in log-SINR units, log10',xt,[-12,-10,-8,-6,-4,-2,0,2],'Outer iteration')
    for j,t in enumerate(paths):
        x=range(1,len(t)+1)
        outcome(c,xy,x,a(t),COLORS[j+2])
        outcome(c,pq,x,b(t),COLORS[j+2])
    c.label(32,929,'Lower panels stop before the final tangent improvement. The feasible minimum can differ from the Lagrangian epigraph variable.',14,INK)
    c.label(32,961,'Violation is evaluated before averaging. Values below 10⁻¹² use the lower plot boundary. Each vertical scale has its own units.',14,MUTED)
    return c.finish()


def make():
    data=load_table('echo-catalogue')
    v1=load_table('echo-v1')
    z={f'echo-panel-{7+i*2}':panel(data,v1,i)for i in range(4)}
    z['echo-polar-v1']=panel(data,v1,3,True)
    z['echo-compare']=comparators(load_table('echo-ris'))
    z['echo-iterations']=histories(get()[0],SENSE)
    return z


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output')
    chartfile(make(),p.parse_args().output)
