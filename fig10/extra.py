"""Optional extra effort after the two-stage solve. Never select on test samples."""
import json, argparse
from pathlib import Path
from solve import (np,ROOT,channel_law,complex_state,draws,score_sample,verify_solution,need,
                   fields,TAU,P,pack)
from shared_study import Active,active_step,phase_step,translate,utility,physical
from check import check_design

def supplement(q):
    model,db,u=q['model'],q['db'],q['U']
    k=16-u
    z=channel_law(model,u,db)
    obj=q['designs']['TwoStage']
    W=complex_state(obj['W'])
    initial=complex_state(obj['phase'])
    phase,meta=phase_step(utility(z,W),initial)
    share=translate(fields(z,phase),W,k)
    tests=[('rate',phase,share)]
    for i,row in enumerate(z['direct_mean']):
        # A matched transmit direction gives a real positive direct field.
        taps=z['ground_mean'][i]*(z['matrix_mean']@row.conj())
        tests.append((f'align-{i+1}',np.exp(-1j*np.angle(taps)),np.eye(u)[i]))
    options={'proxy':obj['score']}
    picked='proxy'
    best={key:obj[key] for key in ('W','phase','sinr','score')}
    active={}
    for label,p,a in tests:
        y,log=active_step(Active(fields(z,p),k,TAU,P,q['gate']),a)
        w=y['W']
        score,r=physical(z,p,w)
        need(abs(score-y['rate'])<1.e-8 and abs(np.vdot(w,w).real-P)<1.e-7
             and min(r[:k])>=TAU-1.e-8,'admission of candidate')
        active[label]=log
        options[label]=score
        if score>best['score']+1.e-9:
            best=dict(W=pack(w),phase=pack(p),score=score,sinr=r.tolist())
            picked=label
    best['power_check']=verify_solution(z,u,'extra',best)
    w=complex_state(best['W'])
    p=complex_state(best['phase'])
    sample=draws(z,u)
    best['mc']=score_sample(sample,'extra',p,w,k,TAU)
    err=dict.fromkeys(('score','ratios','samples','mean','se','users','outage'),0.)
    audit=dict(power_error=float(abs(np.vdot(w,w).real-P)),
               protection_margin=min(best['sinr'][:k])-TAU)
    check_design(z,sample,k,'extra',best,audit,err)
    return dict(model=model,case=q['case'],U=u,db=db,selected=picked,options=options,
                phase_log=meta,active=active,design=best,errors=err)

def run(folder):
    records=[]
    for m in 'BA':
        for i in range(1,19):
            q=json.loads((folder/f'{m}{i:02}.json').read_bytes())
            need(q['model']==m and q['case']==i,'identity')
            if q['gate']['feasible']:records.append(supplement(q))
    return dict(rows=records)

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--results',default=ROOT/'results',type=Path)
    cli.add_argument('--out',type=Path,required=True)
    a=cli.parse_args()
    r=run(a.results)
    with a.out.open('x',encoding='utf8')as f:json.dump(r,f,allow_nan=False,separators=(',',':'))
