"""Check sums, physical constraints, numerical gates and termination in original order."""
from pathlib import Path
from collections import Counter
import json
import math
import statistics

HERE=Path(__file__).resolve().parent
GRID=list(range(4000,28001,4000))
SCHEMES=['AO','TwoStage','NoRIS','RandRIS','AO20','AO100']
FLAGS=['physical_constraint_pass','convergence_pass','solver_primal_pass','qt_sdr_bound_pass','valid_sample']
TOL=1e-5
REL=1e-4
GRAD=1e-6
POWER=100.
TARGET=10**.3


def need(x,why):
    if not x:
        raise ValueError(why)


def read(path):
    return json.loads(path.read_text(encoding='utf8'))


def close(x,y,why):
    need(math.isfinite(x) and math.isfinite(y) and abs(x-y)<=2e-11,why)


def valid(xs):
    return all(type(x) in (float,int) and math.isfinite(x) for x in xs)


def physical(obs):
    power,rate,*sinr=obs
    need(len(sinr)==16 and valid(obs) and min(obs)>=0,'16 finite SINRs, rate and power')
    total=math.fsum(math.log1p(v)/math.log(2) for v in sinr[:6])
    close(total,rate,'sum of HU log rates')
    return power-POWER<TOL and TARGET-min(sinr[6:])<TOL


def terminal(stop):
    updates,delta,prior,dec,gradient,steps=stop
    need(valid(stop) and 1<=updates<=200 and prior>=REL and dec>=-TOL-1e-12,'relative stop prefix')
    need(updates==200 or delta<REL,'required relative stop')
    need(0<=steps<=5000 and gradient>=0,'phase bounds')
    need(steps==5000 or gradient<=GRAD,'required gradient stop')
    return delta<REL and gradient<=GRAD


def numerical(diag):
    primal,bound,warnings,count=diag
    need(valid(diag) and min(diag)>=0 and count>0 and warnings<=count,'solver record')
    return primal<=TOL,bound<=TOL


def check(entry,index):
    need(entry['index']==index,'sample index')
    bits=entry['flags']
    need(len(bits)==5 and all(type(b)is bool for b in bits),'status flags')
    if entry['status']=='failed':
        need(not any(bits) and not set(entry)&{'observations','checks','stops'},'retain failed input')
        need(entry['block'] and entry['partial']>=0,'failure location')
        return False
    need(entry['status']=='executed','status')
    obs=entry['observations']
    checks=entry['checks']
    stops=entry['stops']
    need(len(obs)==len(checks)==6 and len(stops)==4,'scheme coverage')
    feasible=[physical(row)for row in obs]
    ok=[terminal(row)for row in stops]
    decisions=[numerical(row)for row in checks]
    for j,(s,d) in enumerate(zip(stops,checks[:4],strict=True)):
        need(d[-1]==s[0]*(2 if j==0 else 1),'solver calls per step')
        if j!=1:
            need(s[4:]==[0,0],'phase records reserved for two-stage')
    original=[all(feasible[:4]),all(ok),*(all(v[l]for v in decisions[:4])for l in (0,1))]
    for j,budget in enumerate([20,100],4):
        elapsed=min(budget,stops[0][0])
        need(checks[j][-1]==2*elapsed,'AO endpoint step')
        if elapsed==stops[0][0]:
            need(obs[j]==obs[0] and checks[j]==checks[0],'actual early stop')
    valid_endpoints=all(feasible[j] and all(decisions[j])for j in (4,5))
    need(bits==original+[all(original) and valid_endpoints],'original gate decisions')
    return bits[-1]

def summary(rows,count):
    need(count in GRID and len(rows)<=1000,'batch size')
    runs=[];misses=[];failed=[]
    numerics=[0,0]
    limits=Counter()
    warnings=leaders=phase=early20=early100=0
    for i,row in enumerate(rows):
        if not check(row,i):
            misses.append(i)
        if row['status']=='failed':
            failed.append(i)
            continue
        runs.append(row)
        for method,s,d in zip(SCHEMES[:4],row['stops'],row['checks'][:4],strict=True):
            if s[1]>=REL:
                limits[method]+=1
            if s[4]>GRAD:
                limits['RGD']+=1
            warnings+=d[2]
            leaders+=d[3]
            for j in range(2):
                numerics[j]=max(numerics[j],d[j])
        phase+=row['stops'][0][0]
        early20+=int(row['stops'][0][0]<20)
        early100+=int(row['stops'][0][0]<100)
    full_ok=len(rows)==1000 and not misses
    means=None
    if full_ok:
        means=[statistics.fmean(r['observations'][j][1] for r in runs)for j in range(6)]
    return dict(element_count=count,required=1000,saved=len(rows),executed=len(runs),
                nonpasses=misses,failures=failed,limits=dict(limits),
                physical_misses=[v['index']for v in runs if not v['flags'][0]],
                solver_misses=[v['index']for v in runs if not all(v['flags'][2:4])],
                unconfirmed=len(rows)-len(runs),accepted_solver_records=leaders,optimal_inaccurate=warnings,
                maxima=numerics,AO_phase_updates=phase,AO_early20=early20,AO_early100=early100,
                full_valid=full_ok,means=means)


def read_batch(count,directory=HERE):
    expected={4000:1000,8000:279}[count]
    head=read(directory/f'results-{count}.json')
    cfg=head['model']
    setup=read(directory/'setup.json')
    need(cfg['reported']==dict(setup['reported'],subsurface_element_count=count),'configuration')
    need(cfg['controls']==setup['tuned_not_reported'],'controls')
    need(cfg['reported']['U']==6 and cfg['reported']['K']==10 and cfg['reported']['M']==25
         and cfg['reported']['kappa_satellite_db']==12 and cfg['reported']['kappa_ground_db']==0
         and cfg['reported']['nhu_sinr_db']==3 and cfg['reported']['power_w']==POWER,'aperture parameters')
    need(cfg['controls']['randomization_count']==cfg['controls']['monte_carlo_realizations']==1000,'budgets')
    rows=[]
    for j in range(0,expected,40):
        block=read(directory/f'data-{count}-{j:04d}.json')
        need(len(block)==min(40,expected-j),'page size')
        rows+=block
    observed=summary(rows,count)
    need(observed==head['summary'],'saved summary')
    return rows


if __name__=='__main__':
    for setting in (4000,8000):
        print(summary(read_batch(setting),setting))

