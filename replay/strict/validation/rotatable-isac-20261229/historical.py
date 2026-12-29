"""Review the closed subset of the earlier 26 dBm power sweep."""
from collections import Counter
import numpy as np
from fields import SCHEMES, load, need, evaluate, unpack, limits


def inspect(case):
    i=case['index']
    scene=case['scene']
    need(scene['case_metadata']['realization']==i and scene['case_metadata']['point']==26 and
         scene['case_metadata']['b']==2 and len(case['schemes'])==6,'scene')
    out=[]
    for j,name in enumerate(SCHEMES):
        a=case['schemes'][j]
        need(a['scheme']==name,'order')
        info=dict(index=i,ordinal=j+1,scheme=name,returned=a['returned'])
        if not a['returned']:
            need(len(a['failure'])>0,'missing failure')
            out.append(info)
            continue
        state=a['state']
        w,t,r=unpack(state)
        need(np.vdot(w,w).real<=scene['power']+1e-7 and
             max(abs(abs(t)-1))<=1e-7 and max(abs(r)-limits(name))<=1e-7,'constraints')
        got=evaluate(scene,name,state)
        errors={}
        for k in ('utility','rate','nmse','iota','pattern','sinr'):
            old=np.asarray(state[k])
            new=np.asarray(got[k])
            need(old.shape==new.shape,'shape')
            errors[k]=float(np.max(abs(old-new)/np.maximum(1,abs(old))))
        need(max(errors.values())<=1e-7,'independent field mismatch outside diagnostic limit')
        exp=np.array(a['reference_sinr'])
        need(exp.shape==got['sinr'].shape and
             np.all(abs(exp-got['sinr'])<=1e-7+1e-10*abs(exp)),'direct interference calculation')
        stored=np.asarray(state['sinr'])
        ok=bool(np.all(abs(exp-stored)<=1e-7+1e-10*abs(exp)))
        need(ok==a['reference_checks']['sinr'],'archived SINR flag')
        stats=a['runtime']
        caps=stats['block_caps']
        need(stats['full_stop']==(stats['ao_stop'] and not any(caps)),'stop')
        info.update(full_stop=stats['full_stop'],sinr_pass=ok,scalar_pass=all(a['reference_checks'].values()),
                    sinr_max_gap=float(max(abs(exp-stored))),direct_max_scaled=float(max(abs(exp-got['sinr'])/np.maximum(1,abs(exp)))),
                    ao=stats['outer'],caps=caps,own_final_rotation_pass=a['rotation_pass'])
        out.append(info)
    need((all(x.get('full_stop') for x in out))==case['full_stop'],'original classification')
    return out


def tally(cases,rows):
    need([c['index'] for c in cases]==list(range(60)) and len(rows)==360,'population')
    states=[r for r in rows if r['returned']]
    bad=[(r['index'],r['ordinal']) for r in states if not r['sinr_pass']]
    return dict(scenarios=len(cases),available_states=len(states),absent=len(rows)-len(states),
                outer_iterations=sum(r['ao'] for r in states),
                full_stop_cases=sum(c['full_stop'] for c in cases),
                full_stop_states=sum(r['full_stop'] for r in states),
                recorded_status=dict(Counter(c['historical_status'] for c in cases)),
                reference_misses=[list(v) for v in bad],
                failed_state_fields=sum(not r['scalar_pass'] for r in states),
                cases_with_field_misses=sorted({r['index'] for r in states if not r['scalar_pass']}),
                last_rotation_stops=sum(r['own_final_rotation_pass'] for r in states),
                cap_totals=[sum(r['caps'][k] for r in states) for k in range(3)],
                no_sweep_mean_inferred=True,completed_power_sweep=False,paper_pass=False)


def replay_history():
    records=[]
    for start in range(0,60,3):
        records.extend(load(f'earlier/prefix-{start:02d}.json'))
    rows=[r for case in records for r in inspect(case)]
    stats=tally(records,rows)
    need(stats==load('earlier/summary.json'),'historical classification')
    return stats


if __name__=='__main__':
    stats=replay_history()
    print('Earlier power sweep:',stats['scenarios'],'of 500 inputs,',stats['available_states'],'retained endpoint designs')
