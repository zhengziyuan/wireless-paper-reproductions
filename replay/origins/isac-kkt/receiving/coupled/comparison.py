"""Build paired comparisons without averaging repeated chart coordinates."""
from pathlib import Path
from collections import Counter,defaultdict
import math
import argparse
import json
import numpy as np

from records import (SIZE,N,HERE,REC,INDEPENDENT,FINAL,LIMIT,population,ledger,ordinary,key,
                     csv_rows,read,CONFIG,require,unpack,METRICS,write_new)
from actual import GAIN,PROBE
from linear_check import LEVEL,RADIUS
from angle_review import table,encode


def close(x,y,eps=1.e-9):
    return abs(float(x)-float(y))<=eps


def read_parts(root,folder):
    return [r for p in sorted((root/folder).glob('*.csv')) for r in csv_rows(p)]


def num(t):
    return {k:(v if k=='reason' else float(v)) for k,v in t.items()}


def bank(root):
    states = {}
    for t in read_parts(root,'accepted'):
        ij = key(t)
        require(ij not in states,'duplicate accepted control')
        states[ij] = unpack(ij[0],json.loads(t['control']))
    return states


def read_study(root=HERE):
    records = [num(t) for t in read_parts(root,'tests')]
    history = [num(t) for t in read_parts(root,'corrections')]
    needed = population()
    require([t['index'] for t in records]==list(range(N)) and
            tuple(map(key,records))==needed,'complete test coverage')
    by_id = defaultdict(list)
    for t in history:
        i = int(t['index'])
        require(i==t['index'] and 0<=i<N and key(t)==needed[i],'correction index')
        require(t['attempt']==len(by_id[i])+1 and len(by_id[i])<2,'first or second correction')
        by_id[i].append(t)
    results = {}
    for i,t in enumerate(records):
        ij = key(t)
        stage,row = ledger()[ij]
        cfg = CONFIG[ij[0]]
        require(t['stage']==stage and cfg[3]==t['b'] and t['ris']==int(cfg[7]>=0) and
                (ordinary(row)>LIMIT)==(i<SIZE),'baseline selection')
        require(all(close(t[s],row[s],1.e-8) for s in METRICS),'archived scores')
        require(0.<=t['lo']<=t['hi'] and 0<=t['normal']<=t['admissible']<=14 and
                t['attempts']==len(by_id[i]) and bool(t['attempts'])==(t['gain']>GAIN),
                'linear and physical test coverage')
        require(close(t['trial_utility']-t['utility'],t['gain'],1.e-10) and
                close(t['trial_rate']-cfg[5]*t['trial_nmse'],t['trial_utility'],1.e-10),
                'angular probe score')
        valid = bool(t['aligned']) and t['side']<=LIMIT and max(t['micro'],t['tick'])<=PROBE
        require(int(valid)==t['before_clear'],'incoming diagnostics')
        for a in by_id[i]:
            require(a['physical'] and a['length']<=RADIUS and a['margin']>.5e-12 and
                    a['overlap']>1.e-14 and a['square']>1.e-20 and
                    max(a['power_error'],a['modulus'])<1.e-10,'eligible correction')
            require(close(a['utility']-t['utility'],a['gain'],1.e-10) and
                    close(a['rate']-cfg[5]*a['nmse'],a['utility'],1.e-10),'corrected utility')
            ok = a['side']<=LIMIT and max(a['micro'],a['tick'])<=PROBE and a['gain']>GAIN
            require(int(ok)==a['clear'] and ij not in results,'correction stopping rule')
            if ok:
                results[ij] = a
        require(t['accepted']==int(ij in results) and
                t['adopted']==int(ij in results and valid and i<SIZE),'promotion rule')
    states = bank(root)
    require(results.keys()==states.keys(),'all successful corrected states')
    return records,history,results,states


def mean_se(vals):
    return np.mean(vals),np.std(vals,ddof=1)/math.sqrt(len(vals))


def metrics(records,results):
    pop = ledger()
    changes = {key(t):results[key(t)] for t in records if t['chosen']}
    source = {key(t):t for t in records[:SIZE]}
    settings = []
    for i,cfg in enumerate(CONFIG):
        ids = [(i,j) for j in range(1,101)]
        a = [pop[k][1] for k in ids]
        b = [changes.get(k,pop[k][1]) for k in ids]
        used = [changes[k] for k in ids if k in changes]
        tested = [source[k] for k in ids if k in source]
        ordinary_before = sum(ordinary(t)<=LIMIT for t in a)
        ordinary_after = sum((changes[k]['ordinary'] if k in changes else ordinary(pop[k][1]))<=LIMIT
                             for k in ids)
        row = dict(id=i,b=cfg[3],rho=cfg[5],dbm=cfg[4],channels=100,
                   exceptions=len(tested),positive=sum(t['gain']>GAIN for t in tested),
                   adopted=len(used),ordinary_before=ordinary_before,ordinary_after=ordinary_after)
        for name in METRICS:
            left = np.array([float(t[name]) for t in a])
            right = np.array([float(t[name]) for t in b])
            delta = right-left
            row['old_'+name], row['old_'+name+'_se'] = mean_se(left)
            row[name], row[name+'_se'] = mean_se(right)
            row['delta_'+name], row['delta_'+name+'_se'] = mean_se(delta)
            row[name+'_down'] = int(np.sum(delta < -1.e-10))
            row[name+'_up'] = int(np.sum(delta > 1.e-10))
            if name=='utility':
                require(np.all(delta>=0.) and int(sum(delta>0))==len(used),'no utility decrease')
                row['peak'] = max(delta)
        require(close(row['delta_rate']-cfg[5]*row['delta_nmse'],row['delta_utility'],1.e-11),
                'paired weighted identity')
        settings.append(row)
    return settings

def coordinates(settings):
    rows = []
    for old in csv_rows(FINAL/'coordinates.csv'):
        i = int(old['id'])
        s = settings[i]
        y = old['quantity']
        pareto = old['axis']=='weights'
        require(all(close(s['old_'+v],old[v],1.e-11) for v in METRICS) and
                close(old['y'],s['old_'+y],1.e-11) and
                close(old['x'],s['old_nmse'] if pareto else old['coordinate'],1.e-11),
                'source point and axis')
        rows.append(dict(figure=int(old['figure']),axis=old['axis'],coordinate=old['coordinate'],
                         scheme=old['scheme'],id=i,rho=s['rho'],quantity=y,channels=100,
                         exceptions=s['exceptions'],adopted=s['adopted'],
                         old_x=old['x'],old_y=old['y'],
                         x=s['nmse'] if pareto else float(old['coordinate']),y=s[y],
                         x_se=s['nmse_se'] if pareto else 0.,y_se=s[y+'_se'],
                         delta_x=s['delta_nmse'] if pareto else 0.,delta_y=s['delta_'+y],
                         delta_x_se=s['delta_nmse_se'] if pareto else 0.,delta_y_se=s['delta_'+y+'_se']))
    require(len(rows)==706 and {r['figure'] for r in rows}==set(range(2,18)),'released figure mappings')
    return rows


def overlap_seven(records,results,controls):
    """Post hoc comparison, with neither bank supplying search candidates."""
    from decimal import localcontext
    from records import packet
    from direction_probe import high_precision
    from linear_check import model,heuristics,proposals,inside,exact_arrays,upper
    from residuals import again
    before = {key(t):t for t in records}
    matches = []
    for saved in csv_rows(INDEPENDENT/'seven.csv'):
        i,j = key(saved)
        t = before[i,j]
        require(t['index']<SIZE and close(t['utility'],saved['utility_before'],1.e-8),
                'same reference state for the earlier seven')
        r = results.get((i,j))
        details = dict(earlier_e2_lower=saved['e2_lower'],earlier_e2_upper=saved['e2_upper'],
                       earlier_guard_upper=saved['refined_upper'],before=saved['before_lower'],
                       current_before=t['updated_lo'],current_guard_upper=t['out_hi'])
        if r:
            p = packet(int(t['index']))
            ch,_ = again(p,controls[i,j],r)
            system = model(ch.base,2)
            baseline = heuristics(system)
            z,directions = proposals(system,baseline)
            arrays = exact_arrays(system)
            # Keep the historical E2 model distinct from its guarded version.
            gap = min(upper(arrays,u) for u in (z,baseline['prices']))
            raw,_ = inside(system,arrays,directions)
            with localcontext() as context:
                context.prec = 54
                decimal = float(high_precision(ch.p,ch.p['angles'],54)-high_precision(p,p['angles'],54))
            require(abs(decimal-r['gain'])<1.e-9 and decimal>GAIN,'independent seven-gain comparison')
            details.update(current_e2_lower=raw,current_e2_upper=gap,decimal_gain=decimal)
        matches.append(dict(id=i,seed=j,old_gain=saved['gain'],old_distance=saved['step'],
                            old_side=saved['side'],trial=t['gain'],adopted=t['chosen'],
                            gain=r['gain'] if r else 0.,distance=r['length'] if r else 0.,
                            side=r['side'] if r else t['side'],**details))
    require(len(matches)==7,'all seven independent cases')
    return matches


def combined(root=HERE,extra=None):
    """Audit both rounds. First-pass winners are immutable; add new pairs only."""
    from second_pass import wanted
    records,log,res,states = read_study(root)
    prev = {key(t) for t in records if t['adopted']}
    retry = extra if extra is not None else root/'second'
    tests = csv_rows(retry/'second.csv')
    trace = [num(v) for v in csv_rows(retry/'attempts.csv')]
    additions = bank(retry)
    require([int(t['index']) for t in tests]==wanted(records),'complete second-pass set')
    steps = defaultdict(list)
    for step in trace:
        n = int(step['index'])
        require(0<=n<SIZE and key(step)==key(records[n]) and
                int(step['attempt'])==1+len(steps[n]),'second-pass attempts')
        steps[n].append(step)
    added = {}
    rows = [dict(t,extended=0,chosen=t['adopted'],updated_lo=t['lo'],updated_hi=t['hi']) for t in records]
    for t in tests:
        n = int(t['index'])
        r = rows[n]
        before = key(r)
        require(before==key(t) and before not in prev and int(t['attempts'])==len(steps[n]),
                'no double addition')
        require(close(t['previous_low'],r['lo'],1.e-15) and
                close(t['previous_high'],r['hi'],1.e-15),'original certificate')
        r.update(extended=1,updated_lo=float(t['low']),updated_hi=float(t['high']))
        require(0<=r['updated_lo']<=r['updated_hi'] and r['updated_hi']<=r['hi']+1.e-13,
                'valid refined linear interval')
        for a in steps[n]:
            require(before not in added and a['method'] in (0,1,2),'first accepted second-pass candidate')
            require(close(a['utility']-r['utility'],a['gain'],1.e-10) and
                    close(a['rate']-CONFIG[before[0]][5]*a['nmse'],a['utility'],1.e-10),'secondary scores')
            ok = bool(a['physical']) and a['side']<=LIMIT and max(a['micro'],a['tick'])<=PROBE and a['gain']>GAIN
            require(a['clear']==int(ok),'secondary stopping rule')
            if ok:
                require(a['length']<=RADIUS and a['margin']>.5e-12 and
                        a['overlap']>1.e-14 and a['square']>1.e-20 and
                        max(a['power_error'],a['modulus'])<1.e-10,'secondary endpoint physics')
                added[before] = a
        require((before in added)==bool(int(t['accepted'])),'secondary choice')
        r.update(chosen=int(before in added))
    require(len(trace)==sum(int(t['attempts']) for t in tests) and
            added.keys()==additions.keys() and not (set(added)&set(res)),'secondary bank coverage')
    eligible = {key(t) for t in rows if t['chosen']}
    values = {k:v for k,v in {**res,**added}.items() if k in eligible}
    controls = {k:v for k,v in {**states,**additions}.items() if k in eligible}
    require(values.keys()==controls.keys()==eligible,'merged coverage')
    return rows,log,trace,values,controls
def joint_data(root=HERE,extra=None,joint=None):
    """Trial scores, selected state references and the post-update first-order check."""
    from simultaneous import challenged,TIE
    records,history,retry,values,controls = combined(root,extra)
    remain = {key(t):t for t in csv_rows(root/'remaining.csv')}
    require(remain.keys()==values.keys(),'post-correction diagnostic coverage')
    path = root/'joint' if joint is None else joint
    trials = [num({k:v for k,v in t.items() if v!=''})
              for f in sorted(path.glob('trials-*.csv')) for t in csv_rows(f)]
    changed = bank(path)
    require([t['index'] for t in trials]==challenged(records),'complete linear stratum')
    keep = set()
    for r in records:
        r.update(source=2 if r['extended'] and r['chosen'] else int(r['chosen']))
        if r['chosen']:
            ref = remain[key(r)]
            require(close(ref['gain'],values[key(r)]['gain'],1.e-10),'post-correction reference')
            r.update(out_lo=float(ref['low']),out_hi=float(ref['high']))
        else:
            r.update(out_lo=r['updated_lo'],out_hi=r['updated_hi'])
    for t in trials:
        ij = key(t)
        i = int(t['index'])
        r = records[i]
        prior = values[ij]['gain'] if ij in values else 0.
        require(ij==key(r) and close(t['previous'],prior,1.e-11) and
                close(t['utility']-r['utility'],t['gain'],1.e-10) and
                close(t['rate']-CONFIG[ij[0]][5]*t['nmse'],t['utility'],1.e-10),
                'joint trial origin and total utility')
        feasible = (t['length']<=RADIUS and t['margin']>.5e-12 and t['overlap']>1.e-14 and
                    t['square']>1.e-20 and max(t['power_error'],t['modulus'])<1.e-10)
        ok = feasible and t['side']<=LIMIT and max(t['micro'],t['tick'])<=PROBE
        chosen = ok and t['gain']>GAIN and t['gain']>prior+TIE
        require(int(feasible)==t['physical'] and int(ok and t['gain']>GAIN)==t['clear'] and
                int(chosen)==t['chosen'],'joint rule and tie policy')
        if chosen:
            keep.add(ij)
            values[ij] = t
            controls[ij] = changed[ij]
            r.update(chosen=1,source=3,out_lo=t['low'],out_hi=t['high'])
    require(keep==changed.keys(),'additional simultaneous states')
    return records,history,retry,trials,values,controls
