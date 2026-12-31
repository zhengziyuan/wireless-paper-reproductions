"""Generate the extra budget and parameter controls for a fresh primary study.

First use rebuild.py all STUDY --mat. Then supply STUDY and a fresh output
directory to this module. Use --check on the two trees to verify their
relationship without reoptimizing. A fresh run keeps its own stop counts.
"""
from pathlib import Path
import argparse
import json
import csv
import numpy as np

from channels import need
import adjustments
import attribution
import restart
import budget
from experiments import read_packet
from rebuild import write
from records import tables,validate
from comparison import paired

HERE=Path(__file__).resolve().parent


def dec(file):
    return json.loads(file.read_bytes())


def check(primary,folder):
    scores=tables(primary/'scores')
    validate(scores)
    profile=dec(folder/'parameters.json')
    need([v['id']for v in profile]==list(range(390)),'parameter controls')
    text,results=adjustments.review(profile,primary,folder)
    rows=csv.reader((folder/'interventions.csv').read_text('utf8').splitlines())
    for a,b in zip(csv.reader(text.splitlines()),rows,strict=True):
        for x,y in zip(a,b,strict=True):
            if x!=y:
                need(abs(float(x)-float(y))<1.e-8*max(1.,abs(float(y))),'comparison grid')
    expected=dec(folder/'effects.json')
    for tag in ('all','earlier_stalls','earlier_caps'):
        for key in ('n','stops','caps','stalls'):
            need(results['extension'][tag][key]==expected['extension'][tag][key],'added stops')
    for tag,ids in budget.CASES.items():
        for i in ids:
            base=folder/'budgets'/f'{tag}-{i:03d}'
            old=dec(base.with_suffix('.json'))
            row=budget.load_table(base.with_suffix('.csv').read_text('utf8'))
            new=budget.summarize(tag,i,scores[i],row)
            need(abs(new['probe']-old['summary']['probe'])<1.e-8,'budget mean')
    return results['extension']


def rebuild(primary,folder,save):
    scores=tables(primary/'scores')
    validate(scores)
    sources=sorted(primary.glob('states-*.mat'))
    need(sources,'use rebuild.py all with --mat')
    folder.mkdir(parents=True,exist_ok=False)
    if save:
        (folder/'exchange').mkdir()
    seen=set()
    profile=[None]*390
    continuation=[]
    packets=[]
    def export_set(name,states):
        if save and states:
            budget.export(folder/'exchange'/(name+'.mat'),states)
    for source in sources:
        group=read_packet(source)
        for row in group:
            i=int(row['id'])
            need(i not in seen and 0<=i<450,'unique state')
            seen.add(i)
            if i>=390:
                continue
            profile[i]=adjustments.from_packet(row)
            if i in budget.CASES['longer']:
                run_budget('longer',i,folder,scores,export_set,row)
            values,packet,notes=restart.trial(i,row)
            if values:
                continuation.append(values)
                packets.append(packet)
                if notes:
                    write(folder/'restart'/f'guard-{i:03d}.json',notes)
            if (i+1)%30==0:
                if packets:
                    write(folder/'restart'/f'retry-{i-29:03d}.csv',restart.as_text(continuation))
                    export_set(f'restarted-{i-29:03d}',packets)
                continuation=[]
                packets=[]
                print('Finished extra checks through setting',i,flush=True)
    need(seen==set(range(450)) and not packets,'complete ascending primary states')
    for n in budget.CASES['frozen']:
        run_budget('frozen',n,folder,scores,export_set,None)
    for name,ids in attribution.SETS.items():
        for index,n in enumerate(ids):
            text,info,payload=attribution.assess(name,index)
            v=budget.load_table(text)
            a=scores[n]
            raw=a['rate']-10*a['nmse']
            info.update(mean=float(v['utility'].mean()),improvement=paired(raw-v['utility']))
            stem=f"{name}-{info['id']:03d}"
            write(folder/'checks'/(stem+'.csv'),text)
            write(folder/'checks'/(stem+'.json'),info)
            export_set(stem,[payload])
            print('Finished',name,n,flush=True)
    write(folder/'parameters.json',profile)
    text,results=adjustments.review(profile,primary,folder)
    write(folder/'effects.json',results)
    write(folder/'interventions.csv',text)


def run_budget(tag,n,folder,scores,export_set,source):
    t,h,z=budget.assess(tag,budget.CASES[tag].index(n),start=source)
    h.update(summary=budget.summarize(tag,n,scores[n],budget.load_table(t)))
    stem=f'{tag}-{n:03d}'
    write(folder/'budgets'/(stem+'.csv'),t)
    write(folder/'budgets'/(stem+'.json'),h)
    export_set(stem,[z])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('study',type=Path,nargs='?',default=HERE)
    p.add_argument('output',type=Path,nargs='?',default=HERE)
    p.add_argument('--mat',action='store_true')
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    if not args.check:
        need(args.output.resolve()!=HERE,'supply a new supplementary output path')
        rebuild(args.study,args.output,args.mat)
    q=check(args.study,args.output)
    print('Original stops',q['initial_stops'],'after extra passes',q['after_stops'])


if __name__=='__main__':
    main()
