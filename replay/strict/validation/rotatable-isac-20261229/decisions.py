"""Evaluate the original Armijo tests and distinguish final and block stops."""
import math
from decimal import Decimal as D, localcontext
import numpy as np
from fields import SCHEMES, evaluate, unpack, load, need, replay, endpoint, limits


def z(row):
    return np.array(row['re'])+1j*np.array(row['im'])


def tangent(t,v):
    return v-t*np.real(t.conj()*v)


def examine(c,d,phase):
    name=SCHEMES[0]
    w,t,r=unpack(d['state'])
    ctrl=d['control']
    need(ctrl['armijo']==1e-4 and ctrl['gradient_tolerance']==1e-6 and
         ctrl['backtrack_factor']==.5 and ctrl['maximum_backtracks']==80,'changed test')
    x=evaluate(c,name,d['state'],d['iota'])
    need(abs(x['utility']-d['utility'])<1e-7,'incumbent objective')
    if phase:
        g=z(d['g'])
        direction=z(d['direction'])
        a=1.
        need(len(d['trials'])==80 and d['phase_call']==53 and d['iteration']==371,'phase failure')
        oldg=z(d['oldg'])
        beta=np.vdot(g,g-tangent(t,oldg)).real/np.vdot(oldg,oldg).real
        need(abs(d['beta']-beta)<1e-12,'PR coefficient')
        need(np.linalg.norm(g+beta*tangent(t,z(d['oldd']))-direction)<1e-12,'PR direction')
        need(abs(np.vdot(g,direction).real-d['slope'])<1e-12 and d['slope']>0,'slope')
        projected=x['angle']
        norm=float(np.linalg.norm(projected)/np.sqrt(len(t)))
    else:
        g=np.array(d['gradient'])
        a=d['initial_alpha']
        need(len(d['trials'])==15 and d['ao']==6 and d['iteration']==659,'rotation capture')
        norm=float(np.linalg.norm(x['gr']))
        need(np.all(np.abs(r)<math.pi/2),'interior rotation')
    need(norm>ctrl['gradient_tolerance'],'already stationary')
    results=[]
    for i,h in enumerate(d['trials']):
        step=a*.5**i
        need(h['index']==i and h['alpha']==step,'backtrack')
        if phase:
            trial=t+step*direction
            trial/=np.abs(trial)
            need(np.linalg.norm(z(h['theta'])-trial)<1e-13,'retraction')
            product=step*d['slope']
        else:
            delta=np.clip(r+step*g,-math.pi/2,math.pi/2)-r
            need(np.linalg.norm(np.array(h['r'])-(r+delta))<1e-15,'projection')
            product=h['gradient_dot_delta']
            need(abs(np.dot(g,np.array(h['r'])-r)-product)<1e-26,'rotation slope')
        required=ctrl['armijo']*product
        original=(h['value']>=d['utility']+required)
        need(bool(original)==h['old_accept'],'stored decision')
        with localcontext() as ctx:
            ctx.prec=110
            x80,x100=D(h['mp80']),D(h['mp100'])
            need(abs(x80-x100)<D('1e-68'),'reference precision')
            high=(x100>=D(ctrl['armijo'])*D(float(product)))
            need(high==h['reference_accept'],'reference decision')
        results.append(dict(index=i,step=step,stored_change=h['value']-d['utility'],required=required,
                            physical_change=float(x100),old_accept=original,high_accept=high,
                            stable_change=h['stable_delta']))
    return dict(checked_norm=norm,old_accepts=sum(r['old_accept'] for r in results),
                high_accepts=sum(r['high_accept'] for r in results),rows=results)


def own(c,blocks,final):
    need(len(blocks)==36,'block count')
    inner=[]
    for i,a in enumerate(blocks):
        j=i%3
        name=SCHEMES[0]
        need(a['call']==i//3+1 and a['update']==('update_w','update_theta','update_rotation')[j],'block order')
        need(a['flags']['converged'] and not a['flags']['capped_unconverged'],'stored result')
        w,t,r=unpack(a['state'])
        if i:
            prev=blocks[i-1]
            for m,(old,new) in enumerate(zip(unpack(prev['state']),(w,t,r))):
                if m!=j:
                    need(np.array_equal(old,new),'unrelated coordinate changed')
            if j:
                need(prev['iota']==a['iota'],'changed block scale')
        x=evaluate(c,name,a['state'],a['iota'])
        power=float(np.linalg.norm(w)**2)
        need(power<=c['power']+1e-7 and max(abs(r))<=math.pi/2+1e-7 and max(abs(abs(t)-1))<1e-7,'constraint')
        if j==0:
            lam=max(0.,np.vdot(w,x['gw']).real/(2*power))
            res=np.linalg.norm(x['gw']-2*lam*w)
        elif j==1:
            res=np.linalg.norm(x['angle'])/math.sqrt(len(t))
        else:
            g=x['gr'].copy()
            g[((r>=math.pi/2)&(g>0))|((r<=-math.pi/2)&(g<0))]=0.
            res=np.linalg.norm(g)
        inner.append(dict(call=a['call'],update=a['update'],iterations=a['flags']['iterations'],
                          residual=float(res),own_utility=float(x['utility'])))
    for a,b in zip(unpack(final),unpack(blocks[-1]['state'])):
        need(np.array_equal(a,b),'final state and last returned rotation')
    return inner


def audit(data,packet):
    endpoints=replay(data)
    scenes=data['scenes']
    rcg=examine(scenes['045'],packet['phase'],True)
    pga=examine(scenes['014'],packet['rotation'],False)
    s=packet['phase']['suffix']
    need(s['executed_suffix_iterations']==len(s['rows'])==129 and
         s['initial_original_iteration']==371 and s['original_iteration_budget']==500,'suffix budget')
    for i,z0 in enumerate(s['rows'],371):
        need(z0['original_iteration']==i and z0['accepted'] and
             z0['alpha']==.5**z0['backtracks'] and z0['normalized_gradient']>1e-6,'suffix stop')
    need(not s['converged_on_original_checked_gradient'] and s['final_normalized_gradient']>1e-6,'suffix result')
    first,=[a['state'] for a in data['slots'] if a['case']=='014' and a['lane']=='python' and a['ordinal']==1]
    inner=own(scenes['014'],packet['inner'],first)
    return dict(endpoints=endpoints,rcg045=rcg,pga014=pga,blocks014=inner,
                historical_suffix_converged=False,full_paper_pass=False)
