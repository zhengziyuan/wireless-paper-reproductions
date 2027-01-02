"""Post-transfer comparisons and matched performance and residual tables.

Use the power decomposition to replay the complete candidate choice.
The more expensive transfer.py path also evaluates the complex fields.
"""
from collections import Counter,defaultdict
import csv
import math
import statistics as st

from transfer import (ROOT,HERE,TOL,DIST,FLOOR,TINY,CHANGE,TIE,MATERIAL,KEYS,read,source,
                      layout,need,near,csv_text,NOISE,decide,pool)
from revised import axes,plot,METRICS

MODEL=ROOT.parent/'isac/run.json'


def tab(p):
    with p.open('r',encoding='utf8',newline='')as f:
        return list(csv.DictReader(f))


def blocks(folder,key,isjson=False):
    suffix='json'if isjson else 'csv'
    parts=sorted(folder.glob(key+'-*.'+suffix))
    need(parts and parts==[folder/f'{key}-{j:02d}.{suffix}'for j in range(len(parts))],'files '+key)
    load=read if isjson else tab
    return [r for f in parts for r in load(f)]


def scores(r):
    return [float(r[k])for k in KEYS]


def residue(r):
    w=float(r['w_residual'])
    p=float(r['phase_residual'])
    return [max(w,p,float(r['rotation_residual'])),
            max(w,p,float(r['branch']),float(r['slack'])),
            max(float(r[k]) if k in r else float(r[k+'_best']) for k,_ in DIST)]


def passes(r):
    m,b,a=residue(r)
    return dict(ordinary=int(m<=TOL),branch=int(b<=TOL),probe=int(a>CHANGE),
                clear=int(b<=TOL and a<=CHANGE))


def mean_se(v):
    return st.mean(v),st.stdev(v)/math.sqrt(len(v))


def check_profiles(folder):
    """Match each source to its independently reviewed terminal metrics."""
    z=blocks(folder/'exchange','signals',True)
    bank=pool(folder)
    extension=tab(ROOT/'extension/pairs.csv')
    local=[r for path in sorted((folder/'checks').glob('pairs-*.csv'))for r in tab(path)]
    need(len(extension)==245 and len(local)==1831,'pair counts')
    for j,((kind,item),q,a)in enumerate(zip(bank,z,extension+local,strict=True)):
        need(q['label']==j and q['kind']==kind and (q['id'],q['seed'])==(item['id'],item['seed'])==
             (int(a['id']),int(a['seed'])),'offer identity')
        need(len(q['signal'])==len(q['interference'])==layout()[0][q['id']].k,'user count')
        need(min(q['signal']+q['interference'])>=0. and q['square']>TINY and q['overlap']>FLOOR,
             'physical decomposition')
        rate=math.fsum(math.log1p(s/(t+NOISE)) for s,t in zip(q['signal'],q['interference'],strict=True))
        near(rate/math.log(2.),float(a['after_rate']),1.e-8)
        near(q['nmse'],float(a['after_nmse']),1.e-8)
        need(abs(q['overlap']-float(a['after_overlap']))<=2.e-6*q['overlap']and
             abs(q['guard']-q['overlap'])<=2.e-6*q['overlap'],'profile consistency')
    return z,local


def screen_report(rows):
    def part(data):
        info=dict(cases=len(data),transferred=sum(r['id']!=r['source']for r in data),
                  starts=sum(int(r['starts'])for r in data),trials=sum(int(r['trials'])for r in data),
                  steps=sum(int(r['steps'])for r in data),extra=sum(int(r['extra'])for r in data),
                  budget=sum(int(r['cap'])for r in data),methods=dict(Counter(r['chosen']for r in data)))
        for side in ('before','after'):
            v=[]
            for r in data:
                a={k.removeprefix(side+'_'):u for k,u in r.items() if k.startswith(side+'_')}
                f=passes(a)
                need(f['clear']==int(a['clear']),'surviving probe or residual')
                v.append(Counter(f))
            info[side]=dict(sum(v,Counter()))
            for tag in ('ordinary','branch','probe','clear'):info[side].setdefault(tag,0)
        diffs=[float(a['change_utility'])for a in data]
        info.update(material=sum(v>MATERIAL for v in diffs),largest=max(diffs),
                    mean=st.mean(diffs),minimum=min(diffs))
        return info
    return {'all':part(rows),**{k:part([z for z in rows if z['why']==k])for k in sorted({v['why']for v in rows})}}


def evaluate(i,p,ps,old,bank,updates,counts):
    options=defaultdict(list)
    eligible=admitted=material=0
    for q in bank:
        start=ps[q['id']]
        if not p.contains(start):continue
        eligible+=1
        scale=p.power/start.power
        if min(q['guard'],q['overlap'])*scale<=FLOOR or q['square']*scale**2<=TINY:continue
        admitted+=1
        seed=q['seed']
        rate=math.fsum(math.log2(1.+s/(v+NOISE/scale)) for s,v in
                       zip(q['signal'],q['interference'],strict=True))
        value=rate-p.rho*q['nmse']
        material+=int(value>float(old[seed-1]['utility'])+MATERIAL)
        options[seed].append((value,q,scale))
    need(all(int(counts[k])==v for k,v in [('id',i),('eligible',eligible),
             ('admitted',admitted),('material',material)]),'screening totals')
    chosen=[]
    origins=[]
    for seed,r in enumerate(old,1):
        value=decide(i,seed,r,options[seed])
        if value is None:
            need(seed not in updates,'surplus winner')
            q=r;origin=int(q['source'])
        else:
            score,z,scale=value
            q=updates[seed]
            origin=z['id']
            need((int(q['old_source']),int(q['label']),q['kind'],int(q['origin']))==
                 (int(r['source']),z['label'],z['kind'],origin),'winning transfer')
            near(float(q['scale']),scale,1.e-12)
            near(score,float(q['utility']),1.e-8)
            near(z['nmse'],float(q['nmse']),1.e-8)
            need(abs(z['overlap']*scale-float(q['overlap']))<=3.e-6*float(q['overlap']),'guard')
            for k in KEYS:
                near(float(q[k])-float(r[k]),float(q['change_'+k]),1.e-9)
            for k,v in zip(('ordinary','side'),residue(q)[:2],strict=True):
                near(v,float(q[k]),1.e-10)
        u,t,e=scores(q)
        need(u>=float(r['utility'])-1.e-8 and float(q['overlap'])>FLOOR and
             float(q['inv'])>0. and max(float(q[k])for k in ('power_error','modulus','box'))<1.e-9,
             'final physical conditions')
        near(t-p.rho*e,u,1.e-9)
        need(p.contains(ps[origin]),'admissible transfer')
        chosen.append(q)
        origins.append(origin)
    return chosen,origins


def aggregate(i,p,ps,old,chosen,origins,counts):
    row=dict(id=i,dbm=p.dbm,rho=p.rho,exponent=p.b,
             rescaled=sum(ps[j].dbm!=p.dbm for j in origins),
             reselected=sum(j!=i for j in origins),
             used=int(counts['used']),material=int(counts['improved']))
    row['same_receiver']=row['used']-int(counts['moved'])
    for tag,v in [('previous',old),('final',chosen)]:
        tests=[passes(a)for a in v]
        for key in tests[0]:row[tag+'_'+key]=sum(r[key]for r in tests)
        for k in KEYS:
            row[tag+'_'+k],row[tag+'_'+k+'_se']=mean_se([float(d[k])for d in v])
    for k in KEYS:
        diffs=[float(r[k])-float(v[k])for r,v in zip(chosen,old,strict=True)]
        row['delta_'+k],row['delta_'+k+'_se']=mean_se(diffs)
        row[k+'_up']=sum(a>MATERIAL for a in diffs)
        row[k+'_down']=sum(a< -MATERIAL for a in diffs)
        row[k+'_peak']=max(diffs,key=abs)
    need(row['material']==row['utility_up']and not row['utility_down'],'positive effects')
    return row


def support(rows):
    """Finite-draw inequalities for nested ranges, powers and penalties."""
    maxima=Counter();counts=Counter()
    ps=layout()[0][:390]
    for i,p in enumerate(ps):
        for j,q in enumerate(ps):
            if i==j or not p.contains(q):continue
            if p.rho==q.rho and p.power>=q.power:
                key='angular' if p.power==q.power else 'power'
            elif p.power==q.power and p.rho>q.rho and q.contains(p):
                key='weight'
            else:continue
            for x,y in zip(rows[i],rows[j],strict=True):
                u,r,e=scores(x)
                v,t,f=scores(y)
                if key=='weight':
                    # Each winner must be undominated at its own penalty.
                    err=max(t-p.rho*f-u,r-q.rho*e-v,0.)
                else:err=max(0.,v-u)
                maxima[key]=max(maxima[key],err)
                counts[key]+=1
    need(set(counts)=={'angular','power','weight'},'all comparison families')
    return dict(comparisons=dict(counts),worst_utility_violation=dict(maxima))


def audit(folder=HERE):
    signals,local=check_profiles(folder)
    ps=layout()[0][:390]
    updates=defaultdict(dict)
    rows=blocks(folder/'exchange','changed')
    for z in rows:
        i,j=int(z['id']),int(z['seed'])
        need(0<=i<390 and 1<=j<=100 and j not in updates[i],'valid assignment')
        updates[i][j]=z
    logs=tab(folder/'exchange/counts.csv')
    need(len(logs)==390,'count records')
    stats=[]
    final=[]
    prior=[]
    for i,p in enumerate(ps):
        initial=source(i)
        chosen,origins=evaluate(i,p,ps,initial,signals,updates[i],logs[i])
        need(len(updates[i])==int(logs[i]['used']),'changes')
        stats.append(aggregate(i,p,ps,initial,chosen,origins,logs[i]))
        final.append(chosen)
        prior.append(initial)
    keys=['eligible','admitted','material','used','improved','moved']
    total={k:sum(int(r[k])for r in logs)for k in keys}
    o=dict(selected=screen_report(local),exchange=total,
           main_checks=support(prior),updated_checks=support(final))
    for j in ('previous','final'):
        o[j]={k:sum(q[j+'_'+k]for q in stats)for k in passes(final[0][0])}
    o['peak_setting']=max(stats,key=lambda q:q['delta_utility'])
    o['minimum_change']=min(float(v['change_utility'])for v in rows)
    o['best_change']=max(float(v['change_utility'])for v in rows)
    o['affected_settings']=sum(a['material']>0 for a in stats)
    return o,stats


def plots(data,model=MODEL):
    require=need
    require(len(data)==390 and all(int(r['id'])==i for i,r in enumerate(data)),'all designs')
    def values(prefix):
        return [[float(z[prefix+k])for k in METRICS]for z in data]
    errors=[[float(z['final_'+k+'_se'])for k in METRICS]for z in data]
    metrics=dict(means={'joint':values('previous_'),'reuse':values('final_')},
        keys=list(METRICS),stops={'main':{'n':39000}},se={'reuse':errors},
        replacements=[int(q['reselected'])for q in data],rescaled=[int(q['rescaled'])for q in data])
    panels=axes(read(model),metrics)
    rows=[]
    out={}
    for number,curves in sorted(panels.items()):
        for line in curves:
            for v in line:
                a=data[v['id']]
                suffix={k:a[k]for k in a if k.startswith(('previous_','delta_')) or
                        k in ('used','material','final_ordinary','final_branch','final_clear')}
                rows.append({**v,**suffix})
        source=plot(number,curves)
        for old,new in [
                ('Additional search budget','Final-setting optimization'),
                ('Same-channel feasible designs','Local restarts and reuse'),
                ('Each mean uses 100 channels. At each channel, select the feasible design with highest rate − ρ × NMSE after power and weight adjustments.',
                 '100 aligned draws per setting. Apply the receiving power and weight before comparing feasible designs. Separate search budgets.')]:
            need(source.count(old)==1,'graphic description')
            source=source.replace(old,new)
        out[f'received-{number:02d}.svg']=source
    need(len(rows)==706,'chart coverage')
    out['coordinates.csv']=csv_text(rows)
    return out


def validate(folder=HERE):
    result,stats=audit(folder)
    need(result==read(folder/'assessment.json'),'transfer report')
    need(csv_text(stats)==(folder/'summary.csv').read_text('utf8'),'per-setting comparisons')
    for name,data in plots(stats).items():
        loc=folder/'charts' if name.endswith('.svg')else folder
        need((loc/name).read_text('utf8')==data,name)
    return result


if __name__=='__main__':
    result=validate()
    for k in ('previous','final','exchange','updated_checks'):
        print(k,result[k])
