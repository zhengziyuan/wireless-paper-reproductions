"""Map each hotspot figure setting to its physical and stochastic inputs.

Standard library only. Read configuration, score table and preserved trial
metadata. Do not call a solver, import historical scripts or read SVGs.
"""
from pathlib import Path
from functools import lru_cache
from collections import defaultdict,Counter
import math
import csv
import io
import json
import argparse

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]/'replay'
PAPER='hotspot-satcom'
H='origins/hotspot/'
MODES=('Direct','Random','AO20','Trust','Alternating','Joint')
CAP=dict(Direct='600',Random='600',AO20='20 of 100',Trust='240 phase + 600 active',
         Alternating='100',Joint='600',NoRIS='active only',TwoStage='phase then active',AO='200 cycles')


def need(ok,*why):
    if not ok:
        raise ValueError(why)


def read(p):
    return json.loads(p.read_bytes())


def near(a,b):
    return math.isclose(float(a),float(b),rel_tol=2e-12,abs_tol=1e-13)


def settings(replay):
    root=Path(replay)/H
    layout=read(root/'instant-inputs.json')
    for u in range(1,7):
        base=layout['layouts'][5+u]
        need(len(base['pos_array'])==16 and len(base['pos_user'])==16 and
             base['pos_RIS']==[[8400.,0.,0.]],'geometry',u)
        originals=[v['parameters']for v in layout['records']if v['layout']==5+u]
        need(originals and all(x['U']==u and x['K']==16-u and x['M']==25 and
             x['D']==.5 and x['ground']==1 and x['T_cs']==235.3 and x['k_b']==1.380649e-23 and
             x['P_T']==25 and x['B_u']==5e8 and x['G_R']==1e6 for x in originals),'layout bank',u)
    intervals={d:read(root/f'common-limit-{d}.json')for d in (0,10,20)}
    common=read(root/'common-guard.json')['common']
    half=[a['bounds'][0]for rays in intervals.values()for a in rays]
    need(len(half)==18 and all(r['watts']==50 for r in half) and
         common==min(.5,min(v['lower']for v in half)),'common target')
    clocks=read(root/'duration.json')['trials']
    need([v['users'] for v in clocks]==list(range(1,7)),'timer levels')
    for v in clocks:
        need(v['n']==1000 and sorted((a['method'],a['repeat'])for a in v['records'])==
             [(k,r)for k in ('Alternating','Trust')for r in range(3)],'timer repetitions')
    need(len(clocks[-1]['trace'])==121,'extended trace')
    @lru_cache(None)
    def case(i):
        return read(root/f'transferred/case-{i:02}.json')
    @lru_cache(None)
    def stat(j):
        return read(root/f'common-fields/field-{j:02}.json')
    rows=[]
    for f in range(2,11):
        folder='precision' if f==10 else 'figures'
        table=f'{folder}/fig{f:02}.csv'
        with (root/table).open(encoding='utf8',newline='') as fp:
            source=list(csv.DictReader(fp))
        group=defaultdict(list)
        for r in source:
            mode=r['method']
            prof=r.get('profile',r.get('panel',str(f)))
            item=r.get('component','')
            axis=r.get('x',r.get('user',r.get('users','')))
            group[prof,r.get('rician_db',''),mode,axis,item].append(r)
        for (prof,db,mode,x,component),seq in group.items():
            p=seq[0]
            expected={2:121,5:101,7:101}.get(f,1)
            need(len(seq)==expected,f,prof,mode,x,'count')
            u,d,m,i=6,20,28000,11
            axis,units='users','users'
            if f==2:
                axis,units,x='step','iteration','0..120'
                need([int(t['step'])for t in seq]==list(range(121)),'step labels')
            if f==3:
                u=int(x)
                i=5+u
                need(p['runs']=='3' and p['unit']=='ms/channel' and
                     component in ('total','phase','elapsed'),'timing')
            if f==4:
                u=int(x)
                d=10 if prof=='4a'else 20
                i=(u-1) if d==10 else 5+u
            if f in (5,7):
                axis,units,x='percentile','%','0..100'
                sz=1000 if f==5 else 6000
                need([(int(t['percent']),int(t['rank']))for t in seq]==
                     [(j,max(1,(sz*j+99)//100))for j in range(101)],'order statistics')
                if prof=='10 dB':
                    d=10
                    i=5
            if f==6:
                axis,units='user index','one-based'
                need(1<=int(x)<=u and float(p['cutoff'])==1e-7,'user cutoff')
            if f==8:
                d=int(x)
                u=6 if prof=='8a'else 1
                axis,units='satellite K','dB'
                i=(12 if u==6 else 21)+d//3
            if f==9:
                m=int(x)
                d=12
                axis,units='elements per cell','elements'
                i=28+m//4000 if m<28000 else 16
            if f==10:
                d,u=int(db),int(x)
                entry=intervals[d][u-1]
                bound=entry['bounds'][1]
                goal=common if prof=='common' else 10**.3
                adm=entry['profiles'][prof]
                feasible=adm['feasible']
                need(entry['U']==u and entry['db']==d and bound['watts']==100 and
                     goal==adm['target']==float(p['target']),'gate')
                need(all(bound[k]==float(p[k])for k in ('lower','upper')) and
                     (goal<=bound['lower'] if feasible else goal>bound['upper']),'bound')
                need(p['feasible']==str(feasible),'flag')
                path=f'common-limit-{d}.json'
                n=starts=0
                stops=''
                if feasible:
                    i=int(p['record'])
                    path=f'common-fields/field-{i:02}.json'
                    state=stat(i)
                    design=state['designs'][mode]
                    trials=design['trials']
                    n=int(p['n'])
                    starts=int(p['starts'])
                    stops=sum(t['stopped']for t in trials)
                    need((state['U'],state['db'],state['target'])==(u,d,goal),'design binding',i)
                    need(n==len(design['mc']['samples'])==1000 and len(trials)==starts==50 and
                         [t['seed'] for t in trials]==list(range(50)),'trial budgets')
                    need(design['score']==max(t['score']for t in trials)==trials[design['index']]['score'] and
                         int(p['stops'])==stops and p['chosen_stopped']==str(trials[design['index']]['stopped']),
                         'winner and stops')
                else:
                    need(all(not p[k]for k in ('n','starts','stops','record','moment','mc')),'missing design')
            else:
                z=case(i)
                v=z['description']
                goal=10**.3
                n=1000
                starts=1
                feasible=True
                need(z['n']==z['admission']['admitted']==n and not z['admission']['excluded'],'instant gate',i)
                need((v['users'],v['source_layout'],v['cells'],v['watts'],v['gain'],v['bandwidth'])==
                     (u,5+u,25,100.,1e5,2e8) and near(10**(d/10),v['ratio']) and
                     near(v['threshold'],goal) and near(m/100000,v['amplitude']),'physical setting',f,i)
                need(mode in z['raw'] and len(z['raw'][mode])==1000,'samples',i)
                if f!=3:
                    need(all(int(t['n'])==(6000 if f==7 else n)for t in seq),'population')
                if f in (4,6,8,9):
                    need(int(p['record'])==i,'data index',i)
                path=f'transferred/case-{i:02}.json'
                if f in (6,7):
                    path=f'transferred/users-{i:02}.json'
                if f==3 or f==2 and mode=='Alternating':
                    path='duration.json'
                stops=''
                if f in (4,8,9) and mode!='AO20':
                    stops=z['methods'][mode]['stops']
                    need(stops==int(p['stopped']),'stop count',i)
            need((root/path).is_file(),'record',path)
            cap=CAP[mode] if feasible else ''
            if f==2 and mode=='Alternating':
                cap='120'
            rows.append(dict(paper=PAPER,figure=f,panel=prof,method=mode,
                             reflected=feasible and mode not in ('NoRIS','Direct'),component=component,
                             table_axis=axis,x=x,x_unit=units,users=u,protected=16-u,satellite_K_dB=d,
                             ground_K_dB=0,power_W=100,bandwidth_MHz=200,feeds=16,cells=25,
                             elements_per_cell=m,amplitude=f'{m/100000:.2f}',threshold_linear=repr(goal),
                             admitted=str(feasible),draws=n,start_recipes=starts,cap=cap,
                             timer_repeats=3 if f==3 else '',stops=stops,layout_index=5+u,
                             source=H+path,table=H+table,table_rows=len(seq)))
    need(Counter(a['figure'] for a in rows)=={2:4,3:36,4:72,5:6,6:36,7:12,8:102,9:42,10:108},'panels')
    # Distinct sweeps in Figures 4, 8 and 9, with one reused channel setting.
    for part,axis in [('4a',range(1,7)),('4b',range(1,7)),('8a',range(0,25,3)),
                      ('8b',range(0,22,3)),('9',range(4000,28001,4000))]:
        observed=Counter((int(r['x']),r['method'])for r in rows if r['panel']==part)
        need(observed==Counter((x,k)for x in axis for k in MODES),'sweep coverage',part)
    need(Counter((r['panel'],r['satellite_K_dB'],r['users'],r['method'])for r in rows
                 if r['figure']==10)==Counter((profile,d,u,k)for profile in ('common','requested')
                 for d in (0,10,20)for u in range(1,7)for k in ('NoRIS','AO','TwoStage')),'statistical sweep')
    need(case.cache_info().currsize==35 and stat.cache_info().currsize==19,'distinct designs')
    return rows


def render(rows):
    b=io.StringIO()
    w=csv.DictWriter(b,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return b.getvalue()


def check(replay=ROOT):
    rows=settings(replay)
    need((HERE/'settings.csv').read_text(encoding='utf8')==render(rows),'settings.csv')
    return len(rows)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path,help='write a separate parameter table for this version')
    path=cli.parse_args().output
    if path:
        with path.open('x',encoding='utf8',newline='') as fp:
            fp.write(render(settings(ROOT)))
    else:
        print(check(),'parameter rows checked across hotspot Figures 2 to 10.')
