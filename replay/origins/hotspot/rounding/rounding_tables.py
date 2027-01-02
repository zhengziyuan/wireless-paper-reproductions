"""Export the paired 4b selector experiment to compact reproducible tables."""
import argparse
import csv
import io
import json
from pathlib import Path
import numpy as np
from scipy.stats import t
from paired_qt import (NAMES,POINTS,SHOW,DRAWS,STEPS,POWER,THRESHOLD,NOISE,TOTAL,
                       TREND,HERE,U,need,record)

EPS=1.e-7
REFERENCE=HERE.parent/'transferred'/'case-11.json'
REFS=('AO20','Alternating','Joint')
COUNT=('rejected','empty','valid','outside','different','stayed','dropped',
       'fallback','retry','rank_above_one')
BOUNDS=('max_rank','worst_drop','largest_loss','min_margin','power_error',
        'active_gap','passive_gap','root_error')
COLS=('active','rate','alternative','chosen','valid','outside')
NUMBERS=('different','rejected','stayed','dropped')
KEYS=('legacy20','domain20','legacy100','domain100',*REFS)
COMPARISONS=(('domain20','legacy20'),('domain100','legacy100'),
             ('legacy100','legacy20'),('domain100','domain20'),
             ('AO20','legacy20'),('AO20','domain20'),
             ('Alternating','legacy100'),('Alternating','domain100'),
             ('Joint','legacy100'),('Joint','domain100'),('Joint','Alternating'))


def read(p):
    return json.loads(p.read_bytes())


def dump(value):
    return json.dumps(value,allow_nan=False,separators=(',',':'))+'\n'


def csv_text(rows):
    stream=io.StringIO()
    writer=csv.DictWriter(stream,tuple(rows[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def tabulate(row,branch):
    info=row[branch]
    out={k:row[k]for k in ('draw','minimum','initial','split')}
    need(set(info)==set(record())==set(COUNT+BOUNDS+('points',)),'diagnostic fields')
    out.update({k:info[k]for k in COUNT+BOUNDS})
    for step,s in zip(POINTS,info['points'],strict=True):
        out.update({f'{k}{step}':s[k]for k in COLS})
        out.update({f'u{j}_{step}':v for j,v in enumerate(s['users'],1)})
    return out


def trajectory(values):
    need(values.shape==(2,STEPS,len(TREND)) and np.isfinite(values).all(),'step table')
    out=[]
    for index,method in enumerate(NAMES):
        for i,step in enumerate(values[index],1):
            out.append(dict(method=method,step=i,
                **{k:(int(x) if k in NUMBERS else float(x)/TOTAL)
                   for k,x in zip(TREND,step,strict=True)}))
    return out


def aligned(reference):
    q=read(reference)
    desc=q['description']
    need((q['panel'],q['index'],q['n'])==('4b',U,TOTAL) and q['admission']['admitted']==TOTAL
         and not q['admission']['excluded'] and desc['watts']==POWER
         and desc['threshold']==THRESHOLD and desc['ratio']==100. and desc['cells']==25
         and desc['source_layout']==11 and abs(desc['amplitude']-.28)<1.e-14
         and desc['gain']==1.e5 and desc['bandwidth']==2.e8,'physical pairing')
    for k in REFS:
        v=np.array(q['raw'][k])
        m=q['methods']['Alternating'if k=='AO20'else k]
        need(v.shape==(TOTAL,) and np.isfinite(v).all()
             and abs(v.mean()-m['mean_path'][20 if k=='AO20'else -1])<1.e-8,
             'reference checkpoint')
    return q


def interval(a):
    # Descriptive pointwise intervals for the mean over the same channel IDs.
    center=float(np.mean(a))
    se=float(np.std(a,ddof=1)/np.sqrt(TOTAL))
    radius=float(se*t.ppf(.975,TOTAL-1))
    return dict(mean=center,se=se,low=center-radius,high=center+radius,
                minimum=float(np.min(a)),q10=float(np.quantile(a,.1)),
                median=float(np.median(a)),q90=float(np.quantile(a,.9)),maximum=float(np.max(a)))


def arrays(tables,ref):
    a={name+str(i):np.array([r['rate'+str(i)]for r in tables[name]])
       for name in NAMES for i in POINTS}
    a.update({k:np.array(ref['raw'][k])for k in REFS})
    need(set(a)==set(KEYS) and all(v.shape==(TOTAL,) and np.isfinite(v).all()
         for v in a.values()),'complete pairs')
    return a


def paired_rows(tables,ref):
    a=arrays(tables,ref)
    return [dict(draw=i,**{k:float(a[k][i])for k in KEYS},
          delta20=float(a['domain20'][i]-a['legacy20'][i]),
          delta100=float(a['domain100'][i]-a['legacy100'][i]))for i in range(TOTAL)]


def example_ids(tables,ref):
    a=arrays(tables,ref)
    diff=a['domain100']-a['legacy100']
    contrasts={'domain_gain':diff,'legacy_gain':-diff,
        'legacy_drop':np.array([r['worst_drop']for r in tables['legacy']]),
        'selector_loss':np.array([r['largest_loss']for r in tables['legacy']])}
    return {k:int(np.argmax(v))for k,v in contrasts.items()if np.max(v)>EPS}


def summarize(tables,ref):
    a=arrays(tables,ref)
    means={k:interval(a[k])for k in KEYS}
    comparisons={}
    for high,low in COMPARISONS:
        d=a[high]-a[low]
        comparisons[high+'-'+low]=dict(**interval(d),wins=int(np.sum(d>EPS)),
                    ties=int(np.sum(abs(d)<=EPS)),losses=int(np.sum(d< -EPS)))
    results={}
    for name,rows in tables.items():
        counts={k:sum(int(r[k])for r in rows)for k in COUNT}
        bounds={k:(min if k=='min_margin' else max)(r[k]for r in rows)for k in BOUNDS}
        means_user={};silent={}
        for step in POINTS:
            u=np.array([[row[f'u{j}_{step}']for j in range(1,U+1)]for row in rows])
            means_user[str(step)]=u.mean(axis=0).tolist()
            silent[str(step)]=(u<1.e-7).mean(axis=0).tolist()
        results[name]=dict(counts=counts,bounds=bounds,mean_user=means_user,
            silent_share=silent,draws_with_rejection=sum(int(r['rejected']>0)for r in rows),
            draws_with_drop=sum(int(r['dropped']>0)for r in rows))
    first=np.array([row['split']for row in tables['legacy']],int)
    starts=np.array([row['initial']for row in tables['legacy']])
    sums={k:ref['methods'][k]for k in ('Alternating','Joint')}
    starts_error=max(abs(float(starts.mean())-q['mean_path'][0])for q in sums.values())
    need(starts_error<1.e-7,'initial mean at common phases and equal shares')
    work=int(STEPS*TOTAL+np.maximum(STEPS-first,0)[first>0].sum())
    choices=example_ids(tables,ref)
    return dict(n=TOTAL,draws_per_step=DRAWS,steps=STEPS,noise=NOISE,epsilon=EPS,
         description=ref['description'],admission=ref['admission'],initial=interval(starts),
         initial_mean_error=starts_error,methods=means,contrasts=comparisons,
         split=int(np.sum(first>0)),split_by20=int(np.sum((first>0)&(first<=20))),
         split_histogram=np.bincount(first,minlength=STEPS+1).tolist(),
         solved_cycles=work,rounded_vectors=DRAWS*work,
         diagnostics=results,reference_stops={k:q['stops']for k,q in sums.items()},
         examples=choices,witness_ids=sorted(set(SHOW)|set(choices.values())))

def export(files,reference=REFERENCE):
    q=aligned(reference)
    history=np.zeros((2,STEPS,len(TREND)))
    rows={}
    candidates={}
    for path in files:
        z=read(path)
        need(z['meta']==q['description'] and z['admission']['admitted']==TOTAL and
             not z['admission']['excluded'],'batch metadata')
        need([r['draw']for r in z['entries']]==list(range(z['first'],z['stop'])),
             'batch continuity')
        for row in z['entries']:
            j=row['draw']
            need(j not in rows,'overlapping draws')
            rows[j]=row
        for witness in z['witnesses']:
            j=witness['draw']
            need(z['first']<=j<z['stop'] and j not in candidates,'batch witness')
            candidates[j]=witness
        history+=np.asarray(z['history'])
    need(set(rows)==set(range(TOTAL)),'all 1000 draws')
    tables={k:[tabulate(rows[j],k)for j in range(TOTAL)]for k in NAMES}
    stats=summarize(tables,q)
    result={k+'.csv':csv_text(tables[k])for k in NAMES}
    result.update({'paired.csv':csv_text(paired_rows(tables,q)),
                   'trajectory.csv':csv_text(trajectory(history)),
                   'statistics.json':dump(stats)})
    for j in stats['witness_ids']:
        result[f'witness-{j:04d}.json']=dump(candidates[j])
    need(all(len(text.encode())<890000 for text in result.values()),'portable file sizes')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs',nargs='+',type=Path)
    parser.add_argument('--folder',required=True,type=Path)
    opt=parser.parse_args()
    result=export(opt.inputs)
    opt.folder.mkdir(parents=True,exist_ok=False)
    for name,text in result.items():
        (opt.folder/name).write_bytes(text.encode('utf8'))
    print(opt.folder,len(result),'files')
