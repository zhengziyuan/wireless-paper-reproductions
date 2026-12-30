"""Review retained trajectory gates and physical states on both streams."""
import numpy as np
from instant import need,close,terminal,check,REL,SCHEMES
from archive import state_digest
from rebuild import scene,norm,decode,c2
from check_new import terminal_error
from native_verify import inspect,ascent
from records import stop


def unpack_native(q,base):
    need(q['index']==base['index'] and base['count']==4000 and q['shared']==base['shared'],'shared Twister inputs')
    for k in ('before','after','direct','nhu','phi0','NoRIS','direct_initial','direct_initial_check'):
        q[k]=base[k]
    q['cascade']=c2(decode(base['raw'])*(q['count']/28000))
    q['elapsed']=[base['direct_time'],*q['times']]
    left,mid,right=q['local_stops']
    q['stops']=[left,mid,q['NoRIS']['stop']['converged'],right]
    return q


def audit_native(q,base,row):
    v=unpack_native(q,base)
    rec=inspect(v)
    ids=[0,1,3]
    need(row['shared']==v['shared'] and row['index']==rec['index'],'identity')
    need(row['rates']==[rec['observations'][i][1]for i in ids],'native rate')
    need(row['passes']==(v['stops'] if q['count']==4000 else q['local_stops']),'native flags')
    need(row['steps']==[rec['stops'][0][0],rec['stops'][1][5],rec['stops'][1][0],rec['stops'][3][0]],'steps')
    return rec


def verify_loops(q,rank):
    k=0
    for m in ('AO','TwoStage','RandRIS'):
        w=q[m]
        h=w['history'];x=w['active']
        need(len(h)==len(x)+1 and (m!='AO' or len(w['phase'])==len(x)),'steps')
        for j,(a,b,r) in enumerate(zip(h[:-1],h[1:],x,strict=True)):
            gap,p,t,g,e,val,true,it,fail=r
            need(np.isfinite(r).all() and min(gap,p,t,g,e)>=0 and max(gap,p,t,e)<1e-8,'active proof')
            need(val>=a-1e-8 and true>=val-1e-8 and it>=1 and fail in (0,1,2),'active controls')
            k+=1
            if m=='AO':
                dual,diag,ev,mn,root,unit,f,rounded,base,choice,out,n,alt=w['phase'][j]
                need(-1e-11<=dual<=1e-7 and ev>=-1e-11 and diag<1e-11 and mn>=-1e-12,'PSD proof')
                need(root<1e-10 and unit<1e-10 and 0<=choice<=1000 and 0<=out<=1000 and 1<=n<=26,'randomization')
                need(base<=rounded+1e-8 and rounded<=f+dual+1e-7 and rounded<=b+1e-8,'projection')
                close(base,true,'same QT tangent')
                rank.append(n)
            else:close(b,true,'true rate')
    return k


def audit_python(cfg,before,after_hash,packet,row,direct):
    i=packet['index']
    check(row,i)
    need(packet['next_state']==after_hash,'next state')
    need([row[k][2]for k in ('observations','checks','stops')]==direct,'same direct controls')
    f,_=scene(cfg,before)
    phi=decode(packet['phase']['phi'])
    initial=decode(packet['initial'])
    init=packet['proof']
    need(max(init['absolute'],init['primal'],init['equations'])<1e-8,'SOCP initialization')
    close(np.linalg.norm(initial)**2/100.,init['power'],'normalized power')
    u,error=ascent(f,packet['phase'])
    ranks=[]
    updates=verify_loops(packet,ranks)
    worst=0.
    for j in (0,1,3,4,5):
        name=SCHEMES[j]
        if j<4:
            state=packet[name]
            gate=stop(state['history'])
            x=phi if j==1 else f['phi0']
            if j==1:gate[4:]=[packet['phase']['residual'],len(packet['phase']['halvings'])]
            need(gate==row['stops'][j],'recomputed termination')
            close(terminal_error(f,initial,x,None)[1],state['history'][0],'start')
            close(state['history'][-1],row['observations'][j][1],'finish')
        else:
            ao=packet['AO'];limit=int(name[2:])
            state=ao if limit>=len(ao['history'])-1 else ao['ends'][str(limit)]
            close(ao['history'][min(limit,len(ao['history'])-1)],row['observations'][j][1],'AO endpoint')
        need(row['checks'][j]==state['checks'] and row['observations'][j]==state['observation'],'state linkage')
        x=phi if j==1 else f['phi0'] if j==3 else decode(state['phi'])
        err,_=terminal_error(f,decode(state['w']),x,row['observations'][j])
        worst=max(worst,err)
    return dict(signal_error=worst,derivative_error=error,qt_gap=row['cert'][1],sdp_gap=row['cert'][2],
                qt_calls=updates,rank_above_one=sum(v>1 for v in ranks),maximum_rank_columns=max(ranks),
                initial_gap=init['absolute'])
