"""Audit all intermediate AP price gaps, old and repaired. See README.md."""
from pathlib import Path
import argparse
import json
import math
import csv
import io

from stage_prices import FOCUS,all_cases,SEEDS,METHODS,PROFILES,TOL,AO_TOL,need
from pointing import HERE,PROP


def compact(row):
    """Archive histories for every start. Store a full beam change where triggered."""
    tag,key=row['profile'],row['key']
    trials=row['methods']['AP-AO']['control']
    entry=dict(profile=tag,key=key,winner=trials['winner'],history=row['history'],
               powers={k:v['value'] for k,v in row['methods'].items()})
    if row['events']:
        entry['record']={k:v for k,v in row.items()if k!='history'}
    return entry


def package(rows):
    entries=[compact(row) for row in rows]
    bank={}
    for i in range(0,len(entries),40):
        part=entries[i:i+40]
        bank['steps/trace-%03d.json'%i]=[{k:v for k,v in x.items()if k!='record'}for x in part]
        for x in part:
            if 'record'in x:
                bank['steps/'+x['profile']+'-'+x['key']+'.json']=x['record']
    return bank


def source():
    from mount_report import read,saved
    d={}
    for category,prefix in [('single','S'),('multi','M')]:
        for p in sorted((PROP/'sphere/states').glob(category+'-*.json')):
            for x in read(p):
                pair='sphere',prefix+format(x['id'],'03d')
                need(pair not in d,'unique nominal setting')
                d[pair]=x
    for tag in PROFILES:
        for key,x in saved(tag).items():
            d[tag,key]=x
    need(len(d)==696,'base and control data')
    return d


def dense(row,observed,cfg):
    # Recompute AP and dependent PA directly. Leave unrelated beams untouched.
    from solve_mounts import Channel,mount,fields
    from replay import decode,independent
    import numpy as np
    tag=row['profile']
    raw=(fields(cfg,'sphere')if tag=='sphere'else mount(cfg,tag))[0]
    pair=[Channel(cfg,flag,raw)for flag in (False,True)]
    need(row['settings']==cfg.fields() and row['key']==observed['key'],'settings')
    need(set(row['methods'])==set(observed['powers']),'beam scope')
    errors=[]
    for method,rec in row['methods'].items():
        state,t,rho,p=decode(row,pair,method)
        vector,ub,watts,gt,_=independent(state,t,rho,p,method)
        err=max(np.max(abs(vector-rec['sinr'])),abs(vector.min()-observed['powers'][method]),
                abs(vector.min()-rec['value']),abs(ub-rec['upper']),
                max(abs(watts-rec['power'])),abs(gt-rec['gt']))
        gap=(ub-vector.min())/max(1.,ub)
        need(err<1.e-6 and rec['certified'] and -1.e-8<=gap<TOL+1.e-8,'new physical beam')
        need(max(watts)<=cfg.power+1.e-7 and gt<=cfg.limit+1.e-8,'stream limits')
        errors.append(float(err))
    return errors


def table(data):
    out=io.StringIO()
    w=csv.DictWriter(out,fieldnames=list(data[0]),lineterminator='\n')
    w.writeheader();w.writerows(data)
    return out.getvalue()


def audit(files,deep=True):
    data=source()
    trace=[r for k in sorted(files)if k.startswith('steps/trace-')for r in files[k]]
    changed={(x['profile'],x['key']):x for k,x in files.items()if not k.startswith('steps/trace-')}
    plan=all_cases()
    need(len(trace)==len(plan) and len(files)==(len(trace)+39)//40+len(changed),'trace count')
    outcomes=[];rescues=[];edits=[];violations=set();errors=[]
    for row,(tag,key,index,cfg) in zip(trace,plan):
        identity=tag,key
        base=data[identity]
        old=base['methods']['AP-AO']['control']
        need((row['profile'],row['key'])==identity and base['settings']==cfg.fields()
             and base['id']==index and base['profile']==tag,'order and settings')
        history=row['history']
        need(len(history)==SEEDS and len(old['trials'])==SEEDS,'paired starts')
        methods=['AP-AO']+([]if cfg.single else list(METHODS[4:6]))
        need(set(row['powers'])==set(methods),'AP and dependent PA')
        ends=[h['values'][-1]for h in history]
        winner=max(range(SEEDS),key=ends.__getitem__)
        need(winner==row['winner'] and abs(ends[winner]-row['powers']['AP-AO'])<1.e-9,'chosen history')
        repairs={}
        if identity in changed:
            r=changed[identity]
            need(r['id']==index and r['settings']==cfg.fields(),'identity')
            if deep:errors.extend(dense(r,row,cfg))
            for e in r['events']:
                s,j=e['seed'],e['step']
                first=e['records']['initial'];best=e['records'][e['chosen']]
                need(not first['closed'] and best['closed'] and best['gap']<=TOL,'price retry')
                need(max(z['feasible']for z in e['records'].values())<=
                     min(z['upper']for z in e['records'].values())+1.e-8,'consistent intervals')
                if s>=0:
                    need(1<=j<=len(history[s]['values'])and
                         abs(history[s]['values'][j-1]-best['feasible'])<1.e-9 and
                         abs(history[s]['gaps'][j-1]-best['gap'])<1.e-12,'applied repair')
                repairs.setdefault(s,[]).append(j)
                rescues.append(dict(profile=tag,key=key,seed=s,iteration=j,choice=e['chosen'],
                    original_value=first['feasible'],original_upper=first['upper'],original_gap=first['gap'],
                    value=best['feasible'],upper=best['upper'],gap=best['gap']))
            for method in methods:
                oldval=base['methods'][method]['value']
                newval=row['powers'][method]
                edits.append(dict(profile=tag,key=key,method=method,before=oldval,after=newval,
                                  change=newval-oldval,winner_before=old['winner'],winner_after=winner))
        else:
            for method in methods:
                need(abs(base['methods'][method]['value']-row['powers'][method])<1.e-8,'unaffected endpoint')
        for s,(h,original)in enumerate(zip(history,old['trials'])):
            v=h['values'];g=h['gaps']
            need(s==original['seed'] and len(g)==len(v)>=2 and
                 all(math.isfinite(x) and x>0 for x in v)
                 and all(-1.e-9<=x<=TOL for x in g),'bracket at each step')
            rel=abs(v[-1]-v[-2])/max(1.e-8,v[-2])
            need(rel<AO_TOL,'outer stop')
            if not original['ok']:
                need(original['max_power_gap']>TOL,'old stop category')
                violations.add((tag,key,s))
            if s not in repairs and -1 not in repairs:
                need(abs(v[-1]-original['value'])<1.e-8 and
                     abs(max(max(g),0.)-original['max_power_gap'])<=1.e-8,'unaffected trajectory summary')
            outcomes.append(dict(profile=tag,key=key,seed=s,old_stop=int(original['ok']),
                old_gap=original['max_power_gap'],new_gap=max(g),steps=len(v),relative=rel,
                retries=len(repairs.get(s,[])),old_value=original['value'],new_value=v[-1]))
    called={(x['profile'],x['key'],x['seed'])for x in rescues}
    need(set(changed)==set(FOCUS) and called==violations and len(violations)==8,'identified starts')
    need(len(outcomes)==2088 and len(edits)==8,'grid audit')
    return {'stage-audit.csv':table(outcomes),'stage-repairs.csv':table(rescues),
            'stage-changes.csv':table(edits)},errors


def load_bank(directory=HERE):
    return {'steps/'+p.name:json.loads(p.read_bytes()) for p in (directory/'steps').glob('*.json')}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--from-runs',type=Path,help='directory of 696 newly computed records')
    args=parser.parse_args()
    if args.from_runs:
        names=[tag+'-'+key+'.json'for tag,key,_,_ in all_cases()]
        bank=package(json.loads((args.from_runs/name).read_bytes())for name in names)
    else:
        bank=load_bank()
    tables,differences=audit(bank)
    if not args.from_runs:
        for name,text in tables.items():
            need((HERE/name).read_text(encoding='utf8')==text,'stale '+name)
    print('696 settings, 2088 starts, largest endpoint discrepancy',max(differences))
    print(tables['stage-changes.csv'].strip())
