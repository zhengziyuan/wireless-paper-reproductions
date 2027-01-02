"""Verify all included states and reproduce the paired ISAC sensitivity tables."""
import argparse
from collections import Counter
import csv
import io
import math
from scatter import draw
from pathlib import Path

import numpy as np
from gather import (HERE,PARENT,GRAZING,FLOOR,TOL,need,prep,states,physical,
                    verify_initial,read,write,MEASURES,mask)
from direction import derivatives,worst,TIE,POLISH_CAP
from second_order import encode,retract,N
from precision import utility as accurate
from overlap import RADIUS,ACTIVE
from extend import N_TURNS,TRIAL_CAP,BUDGET_CAP,brief

GROUPS = ('ordinary','near','floor')
MATERIAL = 1.e-7
ERROR_LIMITS = dict(power_error=1.e-9,box=1.e-9,modulus=1.e-9,
                    gradient_error=1.e-7,residual_error=1.e-7,
                    utility_H_error=3.e-4,overlap_H_error=3.e-4)


def first(x,state):
    """Independent reverse-mode gradients via the physical channel operator."""
    w,t,r = [a[None] for a in state]
    cache = x.channels(r)
    f = x.field(cache,t)
    u = x.evaluate(w,t,r)
    signals = f[:,:,x.k:]
    p = np.linalg.norm(signals.conj().swapaxes(1,2)@w,axis=2)**2
    amplitude = float(p[0]@x.desired)
    gF = np.zeros_like(f)
    gF[:,:,x.k:] = 2.*w@(w.conj().swapaxes(1,2)@signals)*x.desired
    targets = signals*x.desired
    gw = 2.*targets@(signals.conj().swapaxes(1,2)@w)
    gt,gr = x.derivative(cache,t,gF)
    def bundle(a,b,c):
        return np.r_[math.sqrt(x.watts)*encode(a[0]),
                     b[0] if x.enabled else [], c[0,x.limits>0.]]
    du = bundle(u['gw'],u['angle'],u['rotation'])
    da = bundle(gw,np.imag(t.conj()*gt),gr)
    return np.array([float(u['utility'][0]),amplitude]),np.stack([du,da]),mask(cache)[0]


def interior_test(x,state,z,h,H):
    """Check both analytic gradients and both tangent Hessian products.

    A symmetric differential on a box face tests the analytic branch on
    its smooth extension; it does not propose an infeasible command.
    """
    values,g,cosines = first(x,state)
    expected = np.stack((z['g'],h))
    raw = float(max(np.linalg.norm(g-expected,axis=1)/np.maximum(1.,np.linalg.norm(g,axis=1))))
    need(raw<1.e-7 and max(abs(values-[z['value'],z['overlap']]))<1.e-7,'first-order adjoints')
    n = z['dimension']
    v = encode(state[0])/np.linalg.norm(state[0])
    u = np.sin((np.arange(len(h))+1)*.71341)
    u[:n] -= v*(u[:n]@v)
    u /= np.linalg.norm(u)
    turn = np.linalg.norm(u[n+N*int(x.enabled):])
    step = min(3.e-6,.20*min(abs(cosines))/max(1.e-6,turn))
    probe = [first(x,retract(x,*state,sign*step*u,z['free'],box=False)) for sign in (1.,-1.)]
    need(all(np.array_equal(p[2]>0.,cosines>0.) for p in probe),'fixed visibility central check')
    observed = (probe[0][1]-probe[1][1])/(2.*step)
    observed[:,:n] -= np.outer(observed[:,:n]@v,v)
    observed[:,:n] -= np.outer(g[:,:n]@v,u[:n])
    true = np.stack([z['H']@u,H@u])
    errors = np.linalg.norm(observed-true,axis=1)/np.maximum(1.,np.linalg.norm(true,axis=1))
    need(max(errors)<3.e-4,('Hessian product check',errors))
    return dict(gradient_error=raw,utility_H_error=float(errors[0]),overlap_H_error=float(errors[1]))


def target_powers(x,state):
    """Both desired directions, with ideal modulus and power at 34 digits."""
    from decimal import Decimal,localcontext
    from precision import pair,rays,prod,add,power,scale,dot,number
    w,t,r=state
    with localcontext() as ctx:
        ctx.prec=34
        fields,bridge=rays(x.bs,r[:3])
        if x.enabled:
            passive=[scale(z,1/power(z).sqrt()) for z in map(pair,t)]
            reflected,legs=rays(x.ris,r[3:])
        beams=[list(map(pair,col)) for col in w.T]
        ratio=number(x.watts)/sum(power(a) for col in beams for a in col)
        target=[]
        for j in x.k+np.flatnonzero(x.desired):
            field=fields[j]
            if x.enabled:
                source=[prod(q,p) for q,p in zip(reflected[j],passive,strict=True)]
                for k,leg in enumerate(legs):
                    u=prod(pair(x.cross[0,0,k]),dot(leg,source))
                    field=[add(a,prod(u,b)) for a,b in zip(field,bridge[k],strict=True)]
            target.append(ratio*sum(power(dot(field,col)) for col in beams))
        need(len(target)==2 and min(target)>=0,'two target powers')
        return dict(target_1=float(target[0]),target_2=float(target[1]),
                    target_min=float(min(target)),decimal_overlap=float(sum(target)),
                    decimal_clearance=float(sum(target)-Decimal(str(FLOOR))))


def evaluate(item,second=True):
    x,state = prep(item)
    d = physical(x,state)
    d.update(target_powers(x,state))
    need(abs(d['decimal_overlap']-d['overlap'])<=2.e-6*d['overlap'],'recomputed target power')
    z,h,H,fit,error = derivatives(x,state)
    need(d['minimum_cosine']>GRAZING and d['overlap']>FLOOR and
         fit['slack']>=0. and fit['multiplier']>=0.,'physical smooth endpoint')
    if second:
        d.update(interior_test(x,state,z,h,H))
    # A dot product returns NumPy scalars. Store native floats so boolean
    # counts of near-zero bounds remain portable integers in the JSON.
    d.update({k:float(value) for k,value in fit.items()},residual=worst(d),residual_error=error)
    return x,state,d


def check_brief(a,b):
    need(a.keys()==b.keys(),'physical endpoint keys')
    for k,v in b.items():
        if k=='overlap':
            need(v>FLOOR and abs(v-a[k])<=2.e-6*v,'endpoint overlap')
        elif k=='minimum_cosine':
            need(abs(v-a[k])<=1.e-12,'endpoint cosine')
        else:
            need(abs(v-a[k])<=1.e-8*max(1.,abs(v)),('recorded physical endpoint',k))


def paired(a,b,second=True):
    need(all(a[k]==b[k] for k in ('id','seed','config','group')),'unchanged parameters')
    x,s,d = evaluate(a,second)
    y,t,e = evaluate(b,second)
    check_brief(brief(d),b['before'])
    check_brief(brief(e),b['after'])
    chosen = b['chosen']
    turns = b['turns']
    need(len(turns)<=N_TURNS+1 and len(b['correction']['path'])<=POLISH_CAP,'additional budget')
    root = b['correction']
    saved = b['before']
    scores = {'original':saved['utility'],
              'correction':root['path'][-1][1] if root['path'] else saved['utility']}
    labels=set(scores)
    more=0
    for index,row in enumerate(turns,1):
        label=row['label']
        need(label in ('redirect'+str(index),'continue'+str(index)),'unique launch labels')
        if label.startswith('continue'):
            more+=1
            need(a['reason']=='budget' and saved['overlap']>=ACTIVE and index==len(turns),
                 'ordinary continuation only for exhausted budgets')
        else:
            need((saved['overlap']<ACTIVE or x.b==0) and index<=N_TURNS,
                 'reorientation screen')
        need(row['end']['utility']>=row['start']-1.e-9,'trust endpoint')
        if 'clear' in row:
            need(0.<row['clearance_move']<=.001 and 1.e-14<row['end']['minimum_cosine']<=GRAZING
                 and row['clear']['minimum_cosine']>GRAZING,'same-side interior trial')
        trial=row.get('clear',row['end'])
        if trial['minimum_cosine']>GRAZING and trial['utility']>=saved['utility']-TIE:
            labels.add(label)
            scores[label]=trial['utility']
        if 'correction' in row:
            need(label in labels and trial['residual']>TOL,'eligible end correction')
            labels.add(label+'_correction')
            scores[label+'_correction']=row['final']['utility']
            need(len(row['correction']['path'])<=POLISH_CAP,'final correction budget')
        need(row['steps']<=row['cap']==(TRIAL_CAP if row['label'].startswith('redirect') else BUDGET_CAP),
             'trust-step budget')
    need(chosen in labels and more<=1,'selected supplementary state')
    need(scores[chosen]==b['after']['utility'] and
         max(scores.values())-scores[chosen]<=TIE+1.e-13,'within numerical selection tolerance')
    need(sum(r['steps'] for r in turns)==b['work']['trust_steps'] and
         sum(r['trials'] for r in turns)==b['work']['trust_trials'],'trust proposals')
    gain = e['utility']-d['utility']
    need(gain>=-1.e-9,'monotone endpoints')
    small = [v for key,v in b['precision'] if key==chosen]
    if chosen=='original':
        need(a['state']==b['state'],'exact incumbent retention')
    elif small:
        change = float(accurate(y,t)-accurate(x,s))
        need(len(small)==1 and change>0. and abs(change-small[0])<1.e-19 and
             abs(gain-change)<1.e-8,'near-tie higher-precision decision')
    else:
        need(gain>0.,'native utility improvement')
    old = a['reason']
    stop = old
    if chosen=='correction':
        stop = b['correction']['reason']
    elif chosen!='original':
        row, = [f for f in turns if chosen.split('_')[0]==f['label']]
        stop = row['correction' if chosen.endswith('_correction') else 'reason']
        if isinstance(stop,dict):
            stop=stop['reason']
        elif 'clear' in row:
            need(0.<row['clearance_move']<=.001 and row['end']['minimum_cosine']>1.e-14 and
                 row['end']['minimum_cosine']<=GRAZING and row['clear']['minimum_cosine']>GRAZING,
                 'moved into an unambiguous region')
            check_brief(brief(e),row['clear'])
            stop='residual' if e['residual']<=TOL else 'interior'
    need((stop=='residual')==(e['residual']<=TOL),'unmodified strict stopping test')
    out = dict(id=a['id'],seed=a['seed'],exponent=x.b,rho=x.rho,group=a['group'],
               previous_stop=old,previous_steps=a['steps'],chosen=chosen,stop=stop,
               passed=int(e['residual']<=TOL),kept=int(chosen=='original'),
               decimal_checked=int(bool(small)),decimal_gain=small[0] if small else '',
               restarts=len(turns),interior_moves=sum('clear' in row for row in turns),**b['work'])
    for k in ('utility','rate','nmse'):
        out[k+'_change'] = e[k]-d[k]
    for name,values in (('before',d),('after',e)):
        out.update({name+'_'+k:v for k,v in values.items()})
    return {k:(v.item() if isinstance(v,np.generic) else v) for k,v in out.items()}


def summarize(rows):
    need(rows,'nonempty group')
    def distribution(key):
        data = [r[key] for r in rows]
        return dict(minimum=min(data),median=float(np.median(data)),maximum=max(data),
                    mean=float(np.mean(data)))
    return dict(n=len(rows),passed=sum(r['passed'] for r in rows),
         retained=sum(r['kept'] for r in rows),different_indices=len({(r['id'],r['seed']) for r in rows}),
         initial_stops=dict(Counter(r['previous_stop'] for r in rows)),
         final_stops=dict(Counter(r['stop'] for r in rows)),selected=dict(Counter(r['chosen'] for r in rows)),
         tiny_checked=sum(r['decimal_checked'] for r in rows),
         gain_above_threshold=sum(r['utility_change']>MATERIAL for r in rows),
         gain_and_pass=sum(r['utility_change']>MATERIAL and r['passed'] for r in rows),
         rate_gain=sum(r['rate_change']>MATERIAL for r in rows),
         rate_cost=sum(r['rate_change']< -MATERIAL for r in rows),
         nmse_reduced=sum(r['nmse_change']< -MATERIAL for r in rows),
         nmse_increased=sum(r['nmse_change']>MATERIAL for r in rows),
         residual_smaller=sum(r['after_residual']<r['before_residual'] for r in rows),
         before_weak=sum(r['before_overlap']<ACTIVE for r in rows),
         before_decimal_below_guard=sum(r['before_decimal_clearance']<=0. for r in rows),
         after_decimal_below_guard=sum(r['after_decimal_clearance']<=0. for r in rows),
         before_one_target_dark=sum(r['before_target_min']==0. for r in rows),
         after_one_target_dark=sum(r['after_target_min']==0. for r in rows),
         after_weak=sum(r['after_overlap']<ACTIVE for r in rows),
         remaining_weak=sum(r['after_overlap']<ACTIVE and not r['passed'] for r in rows),
         remaining_linear_at_most_1e_minus_8=sum(r['after_linear_bound']<=1.e-8 and
                                                not r['passed'] for r in rows),
         negative_float_tails=sum(r['utility_change']<0. for r in rows),
         lost_beyond_roundoff=sum(r['utility_change']< -TIE for r in rows),
         before_linear_at_most_1e_minus_8=sum(r['before_linear_bound']<=1.e-8 for r in rows),
         after_linear_at_most_1e_minus_8=sum(r['after_linear_bound']<=1.e-8 for r in rows),
         work={k:sum(r[k] for r in rows) for k in ('models','trials','level_checks','screened',
                                                  'trust_steps','trust_trials','restarts','interior_moves')},
         measurements={k:distribution(k) for k in ('utility_change','rate_change','nmse_change',
             'before_residual','after_residual','before_linear_bound','after_linear_bound',
             'before_overlap','after_overlap','before_decimal_clearance','after_decimal_clearance',
              'before_target_min','after_target_min','after_minimum_cosine')})


def table(rows):
    fp=io.StringIO()
    wr=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
    wr.writeheader()
    wr.writerows(rows)
    return fp.getvalue()


def recorded_errors(rows):
    return {k:max(row[p+'_'+k] for p in ('before','after') for row in rows)
            for k in ERROR_LIMITS}


def match(r,d):
    """Check saved metrics against recomputation, preserving signed float tails."""
    need(d.keys()==r.keys(),'paired columns')
    archived={}
    for k,v in d.items():
        if isinstance(v,str):
            need(v==r[k],('pair label',k))
            archived[k]=v
            continue
        old=float(r[k])
        need(math.isfinite(old),('finite diagnostic',k))
        name=k.split('_',1)[-1]
        if isinstance(v,int):
            need(old==v,('integer column',k))
            old=int(old)
        elif name in ERROR_LIMITS:
            limit=ERROR_LIMITS[name]
            need(0.<=old<limit and 0.<=v<limit,('diagnostic threshold',k))
        elif name in ('target_1','target_2','target_min','decimal_overlap'):
            need(old>=0. and abs(v-old)<=2.e-6*old,('ideal target',k))
        elif name=='decimal_clearance':
            need(abs(v-old)<=2.e-6*(old+FLOOR),'ideal target clearance')
        elif name in ('inv','overlap'):
            need(old>0. and abs(old-v)<=2.e-6*old,('small field',k))
        elif name=='minimum_cosine':
            need(old>GRAZING and abs(old-v)<1.e-12,'minimum cosine')
        elif k=='decimal_gain':
            need(old==v and v>0.,'normalized near-tie score')
        else:
            need(abs(old-v)<1.e-8*max(1.,abs(v)),('result column',k))
        archived[k]=old
    for m in ('utility','rate','nmse'):
        need(archived[m+'_change']==archived['after_'+m]-archived['before_'+m],
             ('signed difference',m))
    for p in ('before_','after_'):
        need(archived[p+'residual']==max(archived[p+k] for k in MEASURES[-3:]),
             'three-block residual')
        need(archived[p+'overlap']>FLOOR,'positive target profile')
        u,v=archived[p+'target_1'],archived[p+'target_2']
        total=archived[p+'decimal_overlap']
        need(min(u,v)==archived[p+'target_min'] and abs(u+v-total)<1.e-14*total and
             abs(total-FLOOR-archived[p+'decimal_clearance'])<1.e-14*total,
             'normalized target consistency')
    need(archived['before_residual']>TOL and
         (archived['after_residual']<=TOL)==bool(archived['passed']),'recorded stop')
    return archived


def portable(value):
    """Return plain JSON types, including counters that sum NumPy booleans."""
    if isinstance(value,np.generic):
        return value.item()
    if isinstance(value,dict):
        return {k:portable(v) for k,v in value.items()}
    if isinstance(value,list):
        return [portable(v) for v in value]
    return value


def selected_folder(source,selection):
    if selection is None and source==PARENT:
        return PARENT
    return selection


def build(folder=HERE,source=PARENT,selection=None):
    a,b = states(folder),states(folder,'after')
    scope = verify_initial(a,source)
    need(scope==read(folder/'scope.json'),'saved scope')
    rows = [paired(i,j) for i,j in zip(a,b,strict=True)]
    errors = recorded_errors(rows)
    summary = dict(limit=TOL,threshold=MATERIAL,radius=RADIUS,scope=scope,
                   all=summarize(rows), groups={},errors=errors)
    for group in GROUPS:
        sub = [r for r in rows if r['group']==group]
        if sub:
            summary['groups'][group]=summarize(sub)
    result=dict(summary=summary,csv=table(rows),plot=draw(rows))
    selection=selected_folder(source,selection)
    if selection is not None:
        from challenge import calculate
        result['contrast']=calculate(b,rows,source,selection)
    return portable(result)


def native_summary(folder,rows,alternatives):
    """Check the archived native receipt. MATLAB is a separate physical run."""
    report=read(folder/'native.json')
    need(report['release']=='2022b' and tuple(report['keys'])==MEASURES[1:],
         'native variables')
    n=len(rows)
    need(report['states']==2*n and report['pairs']==n and
         sum(r['passed'] for r in rows)==report['passed']==n-report['remaining'],
         'independent stopping check')
    need(report['minimum_native_gain']>=-1.e-8 and report['min_target_clearance']>0. and
         report['before_not_above']==report['after_not_above']==0,'independent target guard')
    for prefix in ('before','after'):
        need(report[prefix+'_one_dark']==sum(r[prefix+'_target_min']==0. for r in rows),
             'independent individual target powers')
    note=read(folder/'challenge.json')
    extra=report['alternatives']
    need(extra['states']==alternatives and extra['passed']==note['new_passed'] and
         extra['minimum_gain']>note['threshold'] and extra['target_not_above']==0,
         'native alternative states')
    for record in (report,extra):
        err=record['max_errors']
        need(record['minimum_cosine']>GRAZING and record['max_target_error']<2.e-6 and
             len(err)==11 and min(err)>=0. and max(err[:8])<1.e-8 and max(err[8:])<1.e-6,
             'independent score and residual errors')
    return report['states']+extra['states']


def verify(folder=HERE,source=PARENT,selection=None):
    a,b = states(folder),states(folder,'after')
    scope = verify_initial(a,source)
    summary = read(folder/'summary.json')
    need(scope==summary['scope']==read(folder/'scope.json'),'saved scope')
    with (folder/'pairs.csv').open(encoding='utf8') as f:
        table_rows=list(csv.DictReader(f))
    need((folder/'progress.svg').read_bytes()==draw(table_rows).encode(),'plot from paired physical values')
    rows=[]
    for i,j,r in zip(a,b,table_rows,strict=True):
        rows.append(match(r,paired(i,j)))
    need(set(summary['groups'])==set(row['group'] for row in rows),'all original groups')
    need(recorded_errors(rows)==summary['errors'],'recorded derivative and feasibility checks')
    need(summary['limit']==TOL and summary['threshold']==MATERIAL and summary['radius']==RADIUS,
         'tolerance policy')
    for group,saved in [('',summary['all']),*summary['groups'].items()]:
        actual=summarize([row for row in rows if not group or row['group']==group])
        for k,v in actual.items():
            if k!='measurements':
                need(v==saved[k],('summary',k))
            else:
                for key,series in v.items():
                    for label,n in series.items():
                        need(math.isclose(n,saved[k][key][label],rel_tol=1.e-12,abs_tol=1.e-25),
                             ('statistic',key,label))
    out=dict(records=len(rows),physical=2*len(rows),passed=summary['all']['passed'],
             retained=summary['all']['retained'])
    selection=selected_folder(source,selection)
    if selection is not None:
        from challenge import validate_dir
        out['alternatives']=validate_dir(folder,b,rows,source,selection)
        if folder.resolve()==HERE:
            out['native_records']=native_summary(folder,rows,out['alternatives'])
    else:
        need(not (folder/'challenge.json').exists(),'provide matching --selection folder')
    return out


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--folder',type=Path,default=HERE)
    cli.add_argument('--source',type=Path,default=PARENT)
    cli.add_argument('--selection',type=Path,help='fresh joint chart and assignment directory')
    cli.add_argument('--write',action='store_true',help='write a new report in the fresh continuation')
    args=cli.parse_args()
    if args.write:
        q=build(args.folder,args.source,args.selection)
        write(args.folder/'summary.json',q['summary'])
        with (args.folder/'pairs.csv').open('xb') as f:
            f.write(q['csv'].encode())
        with (args.folder/'progress.svg').open('xb') as f:
            f.write(q['plot'].encode())
        if 'contrast' in q:
            from challenge import FILES
            write(args.folder/'challenge.json',q['contrast']['summary'])
            for name in FILES:
                with (args.folder/name).open('xb') as f:
                    f.write(q['contrast'][name[:-4]].encode())
    print(verify(args.folder,args.source,args.selection))
