"""Hemisphere SINR maps and the full discrete point-spread scan."""
import argparse
from chartformat import *
from aperture import SENSE,rays,steering,unpack,squared
from sensing import Echo,RECOVERED,DECLARED,targets,chirp,analytic_schedule,PITCH
from sense_grid import get
from contrast import Lattice,SCENE,grid


def plate(a,palette):
    h,w=a.shape
    paths=[[]for _ in palette]
    for i,v in enumerate(a[::-1]):
        idx=np.r_[0,np.flatnonzero(np.diff(v))+1,w]
        for u,z in zip(idx[:-1],idx[1:],strict=True):
            paths[v[u]].append(f'M{u} {i}h{z-u}')
    return ''.join(f'<path d="{"".join(segments)}" stroke="{col}" stroke-width="1.06" fill="none"/>'
                   for segments,col in zip(paths,palette,strict=True)if segments)


def hemisphere(vectors,model,echo):
    """Target-specific interference is held at its eight physical rivals."""
    angles=targets(model.scene)
    surface=steering([20,20],rays(*angles.T),PITCH,False)
    fields=surface@vectors
    power=echo*squared(fields)**2
    floor=1.+np.sum(power*(1.-np.eye(9)),axis=0)
    az=np.tile(np.arange(-180.,181.),91)
    pol=np.repeat(np.arange(91.),361)
    points=rays(az,pol)
    gain=np.vstack([squared(steering([20,20],batch,PITCH,False)@vectors)**2
                    for batch in np.array_split(points,32)]).T.reshape(9,91,361)
    z=echo*gain/floor[:,None,None]
    y=z[np.arange(9),angles[:,1].astype(int),180+angles[:,0].astype(int)]
    need(max(abs(y-np.diag(power)/floor))<1.e-7,'held denominator')
    return 10.*np.log10(np.maximum(z,1.e-30)),10.*np.log10(y)


def sinr(data,tag,closed=False):
    factor=DECLARED if tag=='single_PRI'else RECOVERED
    m=Echo(SCENE,factor)
    item=data['designs'][tag]
    if closed:
        p,q=m.angles(chirp(SCENE))
        ids=analytic_schedule(SCENE)
        score=item['controls']['analytic']['per_target']
    else:
        p,q=unpack(item['phi']),unpack(item['theta'])
        ids=item['solution']['schedule']
        score=item['solution']['per_target']
    arrays=m.full(p,q)[ids].T
    values,y=hemisphere(arrays,m,factor)
    need(max(abs(y-score))<1.e-7,'source score')
    return values,y


def clutter(record):
    model=Lattice()
    v=record['point'];ids=np.array(v['slots'])
    x=np.angle(np.r_[unpack(record['phi']),unpack(record['theta'])])
    z=model.view(x,ids)
    need(max(abs(np.array(z['ratio'])-v['ratio']))<1.e-7,'PSLR schedule')
    profile=model.all(x)[9:,ids].T.reshape(9,60,60)
    scales=profile/np.asarray(z['desired'])[:,None,None]
    return 10.*np.log10(np.maximum(scales,1.e-20)),10.*np.log10(z['ratio'])


def render(data,heading,subtitle,side=False):
    fields,labels=data
    h,w=fields.shape[1:]
    c=Canvas(1232,885,heading,subtitle)
    colors=[ramp(HOT,i/15)for i in range(16)]
    base=-48 if side else -35
    step=4 if side else 6
    c.label(38,114,'Relative echo (dB)' if side else 'SINR (dB)',16,bold=True)
    for j,color in enumerate(colors):
        x=248+j*42
        rectangle(c,x,99,42,16,color)
        if j%2==1:c.label(x,133,f'{base+j*step:g}',12,MUTED,'middle')
    c.label(1178,113,'Open circle = target',15,INK,'end')
    angles=targets(SCENE)
    for j,f in enumerate(fields):
        a,e=angles[j]
        x=52+(j%3)*401;y=184+(j//3)*213
        X=354;Y=137
        c.label(x,y-15,f'{int(a)}° / {int(e)}°',16,INK,bold=True)
        label=f'{labels[j]:.2f} dB'
        c.label(x+X,y-15,label,15,MUTED,'end')
        sx=X/w;sy=Y/h
        c.out.append(f'<g transform="translate({x} {y+sy/2:.3f}) scale({sx:.6f} {sy:.6f})">')
        level=np.clip(np.floor((np.round(f,7)-base)/step),0,len(colors)-1).astype(int)
        c.out.append(plate(level,colors))
        c.out.append('</g>')
        def col(a):return x+sx/2+(a if side else a+180)*(X-sx)/(90 if side else 360)
        def row(e):return y+sy/2+((70-e)/40 if side else (90-e)/90)*(Y-sy)
        for z in ([0,45,90]if side else [-180,-90,0,90,180]):
            c.label(col(z),y+Y+20,z,12,MUTED,'middle')
        for z in ([30,50,70]if side else [0,45,90]):
            c.label(x-11,row(z)+4,z,12,MUTED,'end')
        c.out.append(f'<circle cx="{col(a):.2f}" cy="{row(e):.2f}" stroke="white" stroke-width="2.1" fill="none" r="6"/>')
        if side:
            dx=[max(0,a-22.5),min(90,a+22.5)]
            dy=[max(30,e-10),min(70,e+10)]
            c.out.append(f'<rect x="{col(dx[0]):.2f}" y="{row(dy[1]):.2f}" width="{col(dx[1])-col(dx[0]):.2f}" '
                         f'height="{row(dy[0])-row(dy[1]):.2f}" stroke="white" stroke-width="1" fill="none" stroke-dasharray="4 3"/>')
    c.label(35,819,'Horizontal axis     Azimuth (°)                   Vertical axis     Polar angle (°)',15,INK,bold=True)
    c.label(35,850,'Dashed guards cover ±22.5° and ±10°. Labels show the target-to-largest-sidelobe ratio, including the eight other target directions.'
       if side else 'Each scan holds the selected position and its interference fixed. The value above each scan is evaluated at the intended target.',14,MUTED)
    return c.finish()


def make():
    row=get()[0]
    need(row['index']==0 and row['scene']==SCENE,'reference aperture')
    out={}
    for tag,title in [('single_PRI','Single pulse interval'),('archive','Recovered echo coefficient')]:
        for closed in (True,False):
            case='closed' if closed else 'optimized'
            heading='2     |     Quadratic phases and a geometric shift' if closed else '3     |     Phase optimization with a shared aperture'
            caption=f'{title}     ·     MS 1   20 × 20     /     MS 2   16 × 16     /     30 dBm     /     25 possible positions per target'
            out['echo-'+case+'-'+tag]=render(sinr(row,tag,closed),heading,caption)
    trials=[read(p)for p in sorted((HERE/'contrast').glob('path-*.json'))]
    best=max(trials,key=lambda t:t['point']['min_ratio'])
    out['echo-sidelobes']=render(clutter(best),'4     |     Suppressing off-axis echoes',
            'Best minimum target-to-sidelobe ratio on the 60 × 60 design grid.  The map uses each target’s echo as the 0 dB reference.',True)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output')
    chartfile(make(),p.parse_args().output)
