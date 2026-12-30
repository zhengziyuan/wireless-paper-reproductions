"""Error sweeps, original ordinates and pre-projection constraint diagnostics."""
import json
import math
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from charts import Chart, INK, GRAY, TEAL, ORANGE, BLUE


def marks(group):
    limits = group['reference']+[y+t*e for y,e in zip(group['mean'],group['se'],strict=True) for t in (-1,1)]
    lo,hi=min(limits),max(limits)
    s=next(step for step in (.1,.2,.25,.5,1,1.5,2,2.5,3,4,5) if (hi-lo)/step<=5)
    return [round(i*s,2) for i in range(math.floor(lo/s),math.ceil(hi/s)+1)]


def render(data):
    fig=data['figure']
    assert fig in (17,18)
    x=data['levels']
    assert x==[i/(1000 if fig==18 else 50) for i in range(51)]
    label='Antenna displacement' if fig==18 else 'User position uncertainty'
    units='wavelengths' if fig==18 else 'metres'
    c=Chart(f'Figure {fig}    /    {label}',
        f'Coordinate error bound in {units}    /    Sum rate in bit/s/Hz    /    100 geometries × 1,000 draws per point',
        1000 if fig==18 else 838)
    for a,color,tag,dash in [(42,INK,'Article',''),(239,TEAL,'Python',''),(417,ORANGE,'MATLAB','5 4')]:
        c.legend(a,106,color,tag,dash)
    c.label(1035,111,'Every tenth point shows ±1 SE across geometries for Python',14,GRAY,'end')
    for j,array in enumerate(data['arrays']):
        n=array['N']
        assert (j,n) in ((0,4),(1,6))
        for k,mode in enumerate(('MRT','ZF')):
            a=78+513*j
            b=170+252*k
            group=array['curves']['python'][mode]
            native=array['curves']['matlab'][mode]
            yt=marks({**group,'reference':group['reference']+native['mean']})
            X,Y=c.axes(a,b,426,172,x[::10],yt,f"{mode}     /     N = {n}, M = {n-1}")
            for v,mu,se in zip(x[::10],group['mean'][::10],group['se'][::10],strict=True):
                c.line([(X(v),Y(mu-se)),(X(v),Y(mu+se))],'#82BFBA',1.5)
                for y in (mu-se,mu+se):
                    c.line([(X(v)-4,Y(y)),(X(v)+4,Y(y))],'#82BFBA',1.5)
            for y,color,dash in [(group['reference'],INK,''),(group['mean'],TEAL,''),(native['mean'],ORANGE,'5 4')]:
                assert len(y)==51 and min(y)>=yt[0] and max(y)<=yt[-1]
                c.line([(X(u),Y(v))for u,v in zip(x,y)],color,3 if color==TEAL else 2,dash)
            if fig==18 and k==1:
                X,Y=c.axes(a,704,426,99,x[::10],[0,25,50,75,100],f'N = {n}   /   Arrays outside the region or spacing limit')
                for method,color in [('MRT',TEAL),('ZF',BLUE)]:
                    y=array['curves']['python'][method]['either']
                    c.line([(X(u),Y(v))for u,v in zip(x,y,strict=True)],color,2.5)
    if fig==18:
        c.legend(77,855,TEAL,'MRT after displacement')
        c.legend(366,855,BLUE,'ZF after displacement')
        c.label(1032,859,'Python counts out of 100',14,GRAY,'end')
    y=887 if fig==18 else 652
    c.line([(37,y),(1043,y)],'#D1DADE',1)
    c.label(43,y+31,'Change at the largest error relative to zero   /   Python mean ± paired standard error',17,weight=650)
    for j,array in enumerate(data['arrays']):
        parts=[]
        for mode in ('MRT','ZF'):
            r=array['curves']['python'][mode]
            parts.append(f"{mode}  {r['change_from_zero'][-1]:+.3f} ± {r['paired_se'][-1]:.3f}")
        c.label(43+j*510,y+68,f"N = {array['N']}      "+'      '.join(parts),15)
    if fig==17:
        c.label(43,y+119,'Each array is selected from estimated positions. Instantaneous beamforming uses the true channel.',15,GRAY)
        c.label(43,y+149,'Uncertainty is applied independently on each Cartesian axis with paired draws across amplitudes.',15,GRAY)
    return c.finish()


if __name__=='__main__':
    for stem in ('stress','users'):
        path=HERE/(stem+'.json')
        if path.is_file():
            if render(json.loads(path.read_bytes()))!=(HERE/(stem+'.svg')).read_text(encoding='utf8'):
                raise ValueError('graphic mismatch')
            print('Rebuilt',stem)
