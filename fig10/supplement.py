"""Verify extra designs and produce compact tables for the fair and ring controls."""
import argparse
from solve import (np,ROOT,channel_law,complex_state,draws,TAU,P,Path,need)
from check import check_design,check_trials,covariance,admission
from report import read,write,paired,KEYS

def verify(z,samp,k,key,d):
    w=complex_state(d['W'])
    a=dict(power_error=float(abs(np.vdot(w,w).real-P)),protection_margin=min(d['sinr'][:k])-TAU)
    err=dict.fromkeys(('score','ratios','samples','mean','se','users','outage'),0.)
    check_design(z,samp,k,key,d,a,err)
    return err['samples']

def evaluate(root):
    extras=read(root/'extra.json')['rows']
    by_key={(x['model'],x['case']):x for x in extras}
    pairs=set()
    errors=[]
    for m in 'AB':
        for i in range(1,19):
            q=read(root/'results'/f'{m}{i:02}.json')
            if not q['gate']['feasible']:continue
            v=by_key[m,i]
            need(v['model']==m and v['db']==q['db'] and v['U']==q['U'],'extra case')
            d=v['design']
            u=q['U'];k=16-u
            z=channel_law(m,u,q['db'])
            need(max(v['options'].values())<=d['score']+1.e-9 and
                 v['options']['proxy']==q['designs']['TwoStage']['score'] and
                 d['score']==v['options'][v['selected']], 'selection')
            errors.append(verify(z,draws(z,u),k,'Extra',d))
            if u>1:pairs.add((m,i))
    need(len(extras)==32 and len(pairs)==27,'coverage')
    fair=[]
    for m in 'BA':
        for a in read(root/'fair'/f'{m}.json')['rows']:
            i,u,db=a['case'],a['U'],a['db']
            pairs.remove((m,i))
            k=16-u
            q=read(root/'results'/f'{m}{i:02}.json')
            need((u,db,m)==(q['U'],q['db'],a['model']),'fair case')
            z=channel_law(m,u,db)
            samp=draws(z,u)
            for key in (*KEYS,'Extra'):
                d=a['designs'][key]
                b=by_key[m,i]['design'] if key=='Extra' else q['designs'][key]
                need(d['phase']==b['phase'],'fixed phases')
                errors.append(verify(z,samp,k,key,d))
                phase=None if key=='NoRIS' else complex_state(d['phase'])
                C=covariance(z,k,phase)
                h=z['direct_mean'].copy()
                if phase is not None:h+=(z['ground_mean']*phase)@z['matrix_mean']
                H=h/np.linalg.norm(h,axis=1,keepdims=True)
                correlation=np.mean(np.abs(H@H.conj().T)[np.triu_indices(u,1)]**2)
                need(abs(correlation-d['overlap'])<1.e-10,'overlap')
                cert=d['certificate']
                p=np.asarray(cert['prices'])
                limit=np.r_[np.full(k,TAU),np.full(u,cert['upper'])]
                S=np.eye(16)+sum(c*r for c,r in zip(C,p,strict=True))
                slack=min(np.linalg.eigvalsh(S-(1+1/t)*r*c)[0] for t,r,c in zip(limit,p,C,strict=True))
                lo=min(d['sinr'][k:])
                need(min(p)>0 and sum(p)>P and slack>0 and 0<cert['upper']-lo<1.01e-6 and
                     np.ptp(d['sinr'][k:])<1.e-7,'conditional upper bound')
                fair.append(dict(model=m,case=i,U=u,satellite_dB=db,phase_source=key,
                     sum_mean=d['mc']['mean'],min_HU_mean=min(d['mc']['users'][k:]),
                     min_HU_sinr=lo,upper_HU_sinr=cert['upper'],overlap=d['overlap'],
                     dual_slack=float(slack),max_user_outage=max(d['mc']['outage'])))
    need(not pairs,'missing cases')
    ring=[]
    for q in read(root/'ring.json')['rows']:
        i=q['case'];db=q['db']
        need(i in (6,12,18) and i==6+6*(db//10) and q['geometry']=='regular_hexagon','ring')
        old=read(root/'results'/f'B{i:02}.json')
        z=channel_law('B',6,db,True)
        admission(q,covariance(z,10)[:10])
        samp=draws(z,6)
        for key in KEYS:
            d=q['designs'][key]
            stops,_=check_trials(d,key,50)
            errors.append(verify(z,samp,10,key,d))
            prior=old['designs'][key]['mc']
            gain,se=paired(d['mc']['samples'],prior['samples'])
            ring.append(dict(case=i,satellite_dB=db,scheme=key,original_layout=prior['mean'],
                   hexagon=d['mc']['mean'],difference=gain,paired_se=se,stopped=stops))
    need(len(fair)==108 and len(ring)==9 and len(errors)==149,'controls')
    return fair,ring,max(errors)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=ROOT)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    fair,ring,error=evaluate(a.input)
    a.out.mkdir(exist_ok=True,parents=True)
    write(a.out/'fair.csv',fair)
    write(a.out/'ring.csv',ring)
    print('Verified 149,000 control rates. Maximum absolute error:',error)
