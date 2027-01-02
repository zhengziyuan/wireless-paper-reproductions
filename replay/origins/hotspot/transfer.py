"""Cross the recovered Cartesian feed model with printed physical units.

One configuration per equivalent input. Additional sweep rows are
counterfactuals and stay separate from both reference populations.
"""
from math import pi
import numpy as np
from channel import config,link,need,wave,TOTAL
from instant_solver import limits,operating_point,base_power
from screen import validate


def grid():
    return [(name,i)for name,indices in (
       ('4a',range(1,7)),('4b',range(1,7)),('8a',range(9)),('8b',range(8)),
       ('9',range(1,7)),('wide',range(1,8)),('scale',range(1,7)))for i in indices]


def coords(x,y,mx,my):
    """Ordered centres of a tilted array, x rows on the tilted axis."""
    u,v=np.mgrid[:x,:y].reshape(2,-1)
    dx=(u-(x-1)/2)*mx*.01/np.sqrt(2.)
    dy=(v-(y-1)/2)*my*.01
    return np.stack((dx,dy,dx),axis=1)


def archive_axis():
    results=[]
    for i in range(1,8):
        cfg=config('9',i);g=cfg['locations']
        # 5 by 4 cells with the recorded 15 by 2i sizes at a 1 cm pitch.
        # These dimensions refer to the old 600--4200 *total* sweep.
        centers=np.array(g['pos_RIS'])+coords(5,4,15,2*i)
        err=float(np.max(abs(centers-g['pos_unit'])))
        need(err<1.e-10 and abs(cfg['gain']-5/cfg['M']*i/7)<1.e-14,'archive aperture')
        results.append(dict(index=i,layout=cfg['layout'],cells=cfg['M'],elements=600*i,
                each=30*i,center_error=err,amplitude=cfg['gain']))
    return results


def parameters(panel,index):
    need((panel,index)in grid()or(panel,index)in [('9',7),('scale',7)],'setting')
    users=index if panel in ('4a','4b')else (1 if panel=='8b'else 6)
    cells=index if panel in ('9','wide','scale')else 7
    wide=panel in ('wide','scale')
    y=config('4a'if wide else '4b',users)
    g=y['locations']
    p=y['params']
    if panel=='scale':
        # A single intervention on a recovered layout. The seventh input
        # is already available as archived-layout 4a, U=6.
        gain=.2*index/7.
        p.update(cas_PL=gain)
        y.update(source_panel=y['panel'],source_index=y['index'],observed=False,
                 panel=panel,index=index,gain=gain)
        return y
    if not wide:
        a=2*pi*np.arange(users)/users
        r=10. if users>1 else 0.
        pos=np.array(g['pos_user'])
        pos[-users:,:]=np.c_[8000.+r*np.cos(a),r*np.sin(a),np.full(users,-5.)]
        g['pos_user']=pos.tolist()
        if users>1:
            h=pos[-users:]
            d=np.linalg.norm(h[None,:,:]-h[:,None,:],axis=2)[np.triu_indices(users,1)]
            need(min(d)>=10.-1.e-10 and max(d)<=20.+1.e-10,'cluster separation')
    g['pos_unit']=(np.array(g['pos_RIS'])+coords(5,5,200,20*cells)).tolist()
    db={'4a':10.,'4b':20.,'8a':3.*index,'8b':3.*index,'9':12.,'wide':12.}[panel]
    # The effective voltage from the two ideal aperture gains is A/(lambda d).
    # Ground loss uses the stated common range, propagation phases use geometry.
    area=4000*cells*1.e-4
    wavelength=.025
    ratio=area/(wavelength*400.)
    p.update(P_T=100.,protected=10.**.3,G_R=1.e5,B_u=2.e8,lambda_c=wavelength,
             cas_PL=ratio,satellite=10.**(db/10.))
    y.update(panel=panel,index=index,beta=p['satellite'],gain=ratio,observed=False)
    return y


def describe(cfg):
    p=cfg['params']
    return dict(users=cfg['user'],cells=cfg['M'],source_layout=cfg['layout'],ratio=cfg['beta'],
        amplitude=cfg['gain'],bandwidth=p['B_u'],watts=p['P_T'],threshold=p['protected'],
        gain=p['G_R'],power_gain_per_hz=p['P_T']*p['G_R']/p['B_u'])


def generate(cfg,n):
    p=cfg['params']
    need(operating_point()==(p['P_T'],p['protected']),'operating point')
    h,g,b,t=link(cfg,0,n)
    k=16-cfg['user']
    z=base_power(h,k,True)
    ids,q=validate(h,z,k)
    need(len(ids)>1,'empty population')
    return [a[ids]for a in (h,g,b,t,z)],ids,q


def check():
    x=archive_axis()
    original=operating_point()
    output=[]
    for name,index in grid():
        cfg=parameters(name,index)
        info=describe(cfg)
        need(info['power_gain_per_hz']==.05,'power gain bandwidth identity')
        with limits(info['watts'],info['threshold']):
            _,_,admit=generate(cfg,TOTAL)
        output.append(dict(panel=name,index=index,**info,**admit))
    need(len(output)==48 and original==operating_point()==(25.,2.),'default restored')
    # Compare received direct links with matching geometry and power factors.
    peak=0.
    for i in range(1,8):
        ref=config('4a',6)
        b=parameters('wide',i)
        b['beta']=ref['beta']
        h=link(b,0,5)[0]
        old=link(ref,0,5)[0]
        peak=max(peak,float(abs(old-2*h).max()))
    for f,i,v,j in [('9',7,'8a',4),('scale',7,'4a',6)]:
        a=parameters(f,i)
        b=parameters(v,j)if f=='9'else config(v,j)
        for r,t in zip(link(a,0,4),link(b,0,4)):
            peak=max(peak,float(abs(r-t).max()))
    need(peak<1.e-10,'equivalent inputs')
    return dict(axes=x,grid=output,identity=peak)


if __name__=='__main__':
    result=check()
    for row in result['grid']:print(row['panel'],row['index'],row['admitted'])
