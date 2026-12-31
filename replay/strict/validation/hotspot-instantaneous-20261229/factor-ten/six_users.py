"""Six users at 10 dB. New beams for all four methods and the two AO prefixes."""
import time
import numpy as np
from aperture import (core,scene,norm,decode,c2,need,observe,terminal,
                      state_digest,check,initialize,alternate,optimize,beam,REL)
from quality import audit_python,terminal_error,close,stop


def validate(cfg):
    r,t=cfg['reported'],cfg['tuned_not_reported']
    need([r[k]for k in ('U','K','N','J','M','kappa_satellite_db','kappa_ground_db','nhu_sinr_db')]==
         [6,10,16,16,25,10,0,3],'setting')
    need(t['ao_max_iterations']==t['qt_max_iterations']==200 and t['rgd_max_iterations']==5000,'caps')
    need(t['gradient_tolerance']==1.e-6 and t['relative_tolerance']==REL and t['randomization_count']==1000,'limits')
    need(t['initial_hu_sinr']==.001 and t['monte_carlo_realizations']==1000 and t['seed']==3309957,'budget')

def compute(cfg,index,before,tail,packet):
    validate(cfg)
    f,rng=scene(cfg,before)
    d,c,n,x=(f[k]for k in ('direct','cascade','nhu','phi0'))
    target=f['nhu_target']
    need(f['power']==100. and f['noise']==1. and norm(target-10**.3)<1e-12,'power and noise')
    need(d.shape==(6,16) and n.shape==(10,16) and c.shape==(6,25,16),'channel dimensions')
    h=core.effective_rows(d,c,x)
    packet['index']=index
    for prefix,H in (('',h),('direct_',d)):
        if prefix+'initial' not in packet:
            w,cert=initialize(np.vstack((H,n)),np.r_[np.full(6,.001),target],1.,100.)
            need(min(observe(H,n,w)[2:8])>=.001-1.e-8,'HU initialization')
            packet[prefix+'initial']=c2(w)
            packet[prefix+'proof']=cert
    w=decode(packet['initial'])
    clock=time.perf_counter()
    if 'AO' not in packet:
        packet['AO']=alternate(f,rng,w,packet)
        packet['next_state']=state_digest(rng.bit_generator.state)
    need(tail==packet['next_state'],'all randomizations')
    t1=time.perf_counter()
    if 'phase' not in packet:packet['phase']=optimize(f)
    ph=packet['phase']
    t2=time.perf_counter()
    if 'TwoStage' not in packet:
        packet['TwoStage']=beam(core.effective_rows(d,c,decode(ph['phi'])),n,target,w)
    packet['TwoStage']['stops'][4:]=[ph['residual'],len(ph['halvings'])]
    t3=time.perf_counter()
    if 'NoRIS' not in packet:packet['NoRIS']=beam(d,n,target,decode(packet['direct_initial']))
    t4=time.perf_counter()
    if 'RandRIS' not in packet:packet['RandRIS']=beam(h,n,target,w)
    t5=time.perf_counter()
    packet['seconds']=[t1-clock,t3-t1,t4-t3,t5-t4,t2-t1]
    ao=packet['AO']
    blocks=[ao,packet['TwoStage'],packet['NoRIS'],packet['RandRIS']]
    for b in (20,100):blocks.append(ao if len(ao['history'])-1<=b else ao['ends'][str(b)])
    good=all(terminal(v['stops'])for v in blocks[:4])
    r=dict(index=index,status='executed',flags=[True,good,True,True,good],
           stops=[q['stops'] for q in blocks[:4]],observations=[q['observation']for q in blocks],
           checks=[q['checks']for q in blocks])
    check(r,index)
    active=[v for q in blocks[:4] for v in q['active']]
    r['cert']=[packet['proof']['absolute'],max(z[0] for z in active),max(z[0]for z in ao['phase'])]
    return r


def audit(cfg,before,tail,packet,row):
    validate(cfg)
    x=packet['NoRIS']
    direct=[x[k]for k in ('observation','checks','stops')]
    checks=audit_python(cfg,before,tail,packet,row,direct)
    f,_=scene(cfg,before)
    init=packet['direct_proof']
    w=decode(packet['direct_initial'])
    need(max(init['absolute'],init['primal'],init['equations'])<1e-8,'direct initialization')
    close(np.linalg.norm(w)**2/100.,init['power'],'direct initial power')
    h=x['history']
    close(terminal_error(f,w,None,None)[1],h[0],'direct starting rate')
    err,rate=terminal_error(f,decode(x['w']),None,x['observation'])
    close(rate,h[-1],'direct terminal rate')
    need(stop(h)==row['stops'][2] and len(h)==len(x['active'])+1,'direct termination')
    for v,y,z in zip(h[:-1],h[1:],x['active'],strict=True):
        gap,p,t,g,e,val,true,it,fail=z
        need(np.isfinite(z).all()and min(gap,p,t,g,e)>=0 and max(gap,p,t,e)<1e-8,'direct active proof')
        need(val>=v-1e-8 and true>=val-1e-8 and it>=1 and fail in (0,1,2),'direct tangent')
        close(y,true,'direct rate')
    checks['qt_calls']+=len(x['active'])
    checks['signal_error']=max(checks['signal_error'],err)
    checks['initial_gap']=max(checks['initial_gap'],init['absolute'])
    return checks

