"""Instantaneous channels with unit noise on the recovered layouts."""
import json
import numpy as np
from pathlib import Path
from scipy.special import jv
from read_legacy import need

HERE=Path(__file__).resolve().parent
TOTAL=1000


def setup(panel,index):
    # No readouts enter the config. The ordering is that of instant-inputs.
    axes={'4a':range(1,7),'4b':range(1,7),'8a':range(9),'8b':range(8),'9':range(1,8),'7':[10,20]}
    need(panel in axes and index in axes[panel],'unknown panel setting')
    if panel=='4a':return index-1,15.,.2
    if panel=='4b':return index+5,99.,.2
    if panel=='8a':return 11,2.**index,.2
    if panel=='8b':return 12,2.**index,.2
    # Layout IDs reflect file discovery order. The first gain was stored last.
    if panel=='9':return (19,13,14,15,16,17,18)[index-1],15.,index/28.
    if panel=='7':return 11,10.**(index/10),.2
    raise ValueError('panel')


def config(panel,index):
    data=json.loads((HERE/'instant-inputs.json').read_bytes())
    layout,beta,coef=setup(panel,index)
    candidates=[t['parameters']for t in data['records']if t['layout']==layout]
    need(all(abs(p['cas_PL']-coef)<1.e-14 and p['protected']==2. and p['ground']==1.
             and p['P_T']==25. and p['K']+p['U']==16 for p in candidates),'layout parameters')
    measured=[p for p in candidates if p['satellite']==beta]
    if panel=='9':
        matches={t['layout']for t in data['records']if t['parameters']['M']==20
                 and abs(t['parameters']['cas_PL']-coef)<1.e-14}
        need(matches=={layout},'unique gain layout')
    need(measured or panel=='7'or (panel=='8b' and index in (3,5)),'profile source')
    p=(measured or candidates)[0]
    geom=data['layouts'][layout]
    return dict(layout=layout,user=int(p['U']),M=int(p['M']),params=p,locations=geom,observed=bool(measured),
                beta=beta,gain=coef,panel=panel,index=index)


def wave(inputs):
    geom=inputs['locations'];p=inputs['params']
    g=np.asarray(geom['pos_array']);r=np.asarray(geom['pos_unit'])
    d=np.asarray(geom['pos_user']);bore=np.ravel(geom['bore_sight'])
    diff=np.vstack((d,r))[:,None,:]-g[None,:,:]
    dist=np.sqrt(np.sum(diff**2,axis=2))
    u=inputs['user']
    surface=np.linalg.norm(d[-u:,None,:]-r[None,:,:],axis=2)
    wave=-2j*np.pi/p['lambda_c']
    ang=np.arccos(np.clip((diff@bore)/dist,-1.,1.))
    z=np.pi*p['D']/p['lambda_c']*np.sin(ang)
    need(z.min()>0,'finite beam angle')
    amp=jv(1,z)/2/z+36*jv(3,z)/z**3
    link=p['lambda_c']/(4*np.pi*dist)*np.sqrt(p['G_R']/(p['k_b']*p['B_u']*p['T_cs']))
    return np.exp(wave*dist),np.exp(wave*surface),amp*link


def scatter(nrow,ncol,i,j,block):
    # Positive MT19937 seeds and column-major uniforms. Independent blocks
    # retain identical physical coordinates across all settings and methods.
    gen=np.random.RandomState(3309957+100*block)
    u=gen.rand(TOTAL,ncol,nrow)[i:j]
    v=gen.rand(TOTAL,ncol,nrow)[i:j]
    return (np.sqrt(-np.log(u))*np.exp(2j*np.pi*v)).transpose(0,2,1)


def link(inputs,i,j):
    need(0<=i<j<=TOTAL,'trial range')
    h,r,gain=wave(inputs)
    u,m=inputs['user'],inputs['M']
    beta=inputs['beta']
    f=np.sqrt(beta/(1+beta))
    b=1/np.sqrt(1+beta)
    H=(f*h[:16]+b*scatter(16,16,i,j,1))*gain[:16]
    G=(f*h[16:]+b*scatter(25,16,i,j,2)[:,:m])*gain[16:]
    R=inputs['gain']*(r+scatter(6,25,i,j,3)[:,:u,:m])/np.sqrt(2.)
    theta=2*np.pi*np.random.RandomState(3309957+400).rand(TOTAL,25)[i:j,:m]
    return H,G,R,theta


def combine(H,G,R,theta):
    y=H.copy()
    y[:,-R.shape[1]:]+=(R*np.exp(1j*theta[:,None,:]))@G
    return y
