"""Plot both scattering experiments at their full 600-coordinate resolution."""
import math
from model_curves import HERE,read,pages,SCHEMES,rates

INK='#122C44'
MUTED='#476076'
BLUE='#1067A2'
TEAL='#017766'
AMBER='#AE4A1A'
GRID='#D8E3EA'


def chart(blocks,paper,mode):
    assert len(blocks)==3 and mode in SCHEMES
    first=blocks[0]
    f=first['source']-int(mode=='MRT')
    n=first['N']
    v=rates(paper,f)
    a=['<svg xmlns="http://www.w3.org/2000/svg" width="1110" height="978" viewBox="0 0 1110 978">',
       f'<title>Figure {f}, {mode} with two scattering distributions</title>',
       '<desc>Means of 100 geometries. Each accepted state uses the same 1,000 small scale inputs. Dashed lines come from v2.</desc>',
       '<rect width="1110" height="978" fill="white"/><g font-family="Segoe UI,Arial,sans-serif">']
    def label(x,y,s,size=15,color=INK,anchor='start',weight=400):
        a.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}" font-weight="{weight}">{s}</text>')
    def segment(points,color,width,dash=False):
        path=' '.join(f'{x:.2f},{y:.2f}'for x,y in points)
        extra=' stroke-dasharray="6 5"'if dash else ''
        a.append(f'<polyline points="{path}" stroke="{color}" stroke-width="{width}" fill="none" stroke-linejoin="round"{extra}/>')
    label(40,45,f'Figure {f}   /   {mode} with {n} antennas and five users',26,weight=680)
    label(40,73,'Ergodic sum rate in bit/s/Hz   ·   100 geometries per row   ·   1,000 draws per state   ·   1 W transmit power',16,MUTED)
    legend=[(43,BLUE,'Independent scattering'),(308,AMBER,'Correlated scattering'),(554,INK,'Preprint v2')]
    if mode=='MRT':legend.append((760,TEAL,'MRT power moments'))
    for x,c,title in legend:
        segment([(x,109),(x+33,109)],c,2.8,c==INK)
        label(x+42,114,title)
    allseries=[]
    for q in blocks:
        db=q['kappa_db']
        u=q['average']['python']
        group=[(u[mode+'_'+s]['mean'][1:601],c,False) for s,c in [('iid',BLUE),('corr',AMBER)]]
        group.extend((v[f'{db}dB_'+s],c,True)for s,c in [('iid',BLUE),('corr',AMBER)])
        if mode=='MRT':group.append((u['MRT_moments']['mean'][1:601],TEAL,False))
        allseries.append(group)
    lo=min(min(series)for g in allseries for series,c,d in g)
    hi=max(max(series)for g in allseries for series,c,d in g)
    step=2 if hi-lo<=10.5 else 3 if hi-lo<=16 else 4
    low=step*math.floor(lo/step);high=step*math.ceil(hi/step)
    for j,(q,g)in enumerate(zip(blocks,allseries,strict=True)):
        y=166+246*j
        label(42,y-13,f"{q['kappa_db']} dB",19,weight=650)
        X=lambda i:83+687*(i-1)/599
        Y=lambda z:y+168*(high-z)/(high-low)
        for tick in range(low,high+1,step):
            segment([(83,Y(tick)),(770,Y(tick))],GRID,1)
            label(70,Y(tick)+5,tick,14,MUTED,'end')
        for tick in [1,100,200,300,400,500,600]:
            segment([(X(tick),y),(X(tick),y+168)],GRID,.7)
            label(X(tick),y+190,tick,14,MUTED,'middle')
        for seq,c,dashed in g:
            assert len(seq)==600 and min(seq)>=low and max(seq)<=high
            segment([(X(i),Y(r))for i,r in enumerate(seq,1)],c,1.8 if dashed else 2.4,dashed)
        x=821
        t=q['average']['python'][mode+'_iid']
        label(x,y+11,'At sweep 600',16,weight=620)
        for i,(s,c,name)in enumerate(zip(g[:2],[BLUE,AMBER],['Independent','Correlated'])):
            label(x,y+42+i*27,name,15,c)
            label(1064,y+42+i*27,f'{s[0][-1]:.4f}',16,c,'end',620)
        label(x,y+103,f"{100-t['observed'][-1]} of 100 stopped earlier",14,MUTED)
        label(x,y+137,'Largest gap from v2',14,MUTED)
        maxima=[q['average']['python'][mode+'_'+s]['comparison'][1]['maximum']for s in ('iid','corr')]
        label(x,y+163,f'{max(maxima):.4f} bit/s/Hz',18,weight=600)
    label(424,889,'Completed sweeps',15,MUTED,'middle')
    segment([(37,908),(1068,908)],GRID,1)
    label(38,935,'Solid curves use the Python trajectories. The numerical pages include both languages and their per-position differences.',14)
    label(38,957,'A stopped design keeps its terminal rate. The data also compare a second convention with initialization at the first tick.',14,MUTED)
    a.append('</g></svg>\n')
    return '\n'.join(a)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('figure',type=int,choices=[14,16])
    f=p.parse_args().figure
    for mode in SCHEMES:
        expected=chart(pages(f),read(HERE/'vectors.json'),mode)
        assert expected==(HERE/f'pair{f}'/(mode.lower()+'.svg')).read_text('utf8')
    print('Checked both scattering charts.')
