"""Recover six endpoints per aperture, preserving unsuccessful stopping tests."""
import json
import math
from pathlib import Path
import statistics
import sys

HERE=Path(__file__).resolve().parent
H9=HERE.parent
CHAPTER=H9.parent/'hotspot-instantaneous-20261229'
if __name__=='__main__':
    sys.path[:0]=[str(H9),str(CHAPTER)]
from instant import read,need,close,check,terminal,SCHEMES,GRID,REL,GRAD,read_batch
from records import stop

TARGETS=('NoRIS','RandRIS','AO20','TwoStage','AO100')
KEYS=('signal_error','derivative_error','qt_gap','sdp_gap','maximum_rank_columns',
      'rank_above_one','qt_calls','initial_gap')


def compress(row):
    i=row['index']
    check(row,i)
    v=row['verified']
    fields=[v[k]for k in KEYS]
    obs=row['observations'].copy()
    rec=row['checks'].copy()
    for j,budget in ((4,20),(5,100)):
        if row['stops'][0][0]<=budget:
            need(obs[j]==obs[0] and rec[j]==rec[0],'early stop')
            obs[j]=rec[j]=None
    return [i,row['flags'],obs,rec,row['stops'],fields,row['sha256']]


def expand(r,l,*,reused_direct=None):
    need(l in ('py','mt'),'language')
    if reused_direct is None:reused_direct=(l=='py')
    i,bits,obs,checks,stops,meta,tag=r
    need(len(tag)==64 and set(tag)<=set('0123456789abcdef'),'trajectory digest')
    need(len(obs)==len(checks)==6 and len(stops)==4,'dimensions')
    y=obs.copy();z=checks.copy()
    for j,budget in ((4,20),(5,100)):
        if stops[0][0]<=budget:
            need(y[j] is None and z[j] is None,'early stop marker')
            y[j]=y[0];z[j]=z[0]
    row=dict(index=i,status='executed',flags=bits,observations=y,checks=z,stops=stops,
             verified=dict(zip(KEYS,meta,strict=True)),sha256=tag)
    check(row,i)
    need(bits[0] and all(bits[2:4]),'physics and numerical gates')
    a,b,c,d,k,above,calls,e=meta
    need(0<=a<1e-8 and 0<=b<1e-10 and 0<=c<=1e-7 and -1e-11<=d<=1e-7,'terminal errors and gaps')
    need(1<=k<=26 and 0<=above<=stops[0][0] and -1e-8<=e<1e-7,'rank and starting point')
    need(calls==sum(stops[j][0]for j in ([0,1,3]if reused_direct else range(4))),'beam update count')
    return row


def first_setting(legacy,verified,directory=H9):
    # Keep the four original failures visible. Two step-20 states survive
    # only as sums, residuals and solver records. Their SINRs stay absent.
    need(verified['earlier_valid']==996 and verified['completed']==1000,'history')
    ids=verified['earlier_failures']
    need(ids==[356,398,403,824],'repairs')
    replacements=dict(zip(ids,verified['replacements'],strict=True))
    for i,q in enumerate(legacy):
        check(q,i)
        if i not in replacements:
            need(q['flags'][-1],'old success')
            continue
        need(q['status']=='failed','old negative')
        tail=read(directory/f'tail-{i}.json')
        other=read(directory/f'baselines-{i}.json')
        ends=replacements[i]
        checks=[tail['checks']]+[other[k]['checks']for k in SCHEMES[1:4]]
        stops=[stop(tail['history'])]+[other[k]['stops']for k in SCHEMES[1:4]]
        need(tail['converged'] and all(map(terminal,stops)),'restored stopping decisions')
        for j,b in [(0,200),(4,20),(5,100)]:
            close(ends[j],tail['history'][min(b,stops[0][0])],'restored AO step')
        for j in (1,2,3):close(ends[j],other[SCHEMES[j]]['observation'][1],'restored comparator')
        yield i,dict(index=i,status='verified continuation',rates=ends,checks=checks,stops=stops,
                     direct=other['NoRIS']['observation'],original_failed=True)


def values(row):
    if row['status']=='verified continuation':
        return row['rates']
    return [v[1]for v in row['observations']]


def direct(row):
    return row['direct'] if row['status']=='verified continuation' else row['observations'][2]


def mean_se(xs):
    return [statistics.fmean(xs),statistics.stdev(xs)/math.sqrt(len(xs))]



def report(l,n,rows,base,bounds):
    need(len(rows)==len(base)==1000 and l in ('py','mt'),'bank')
    j=GRID.index(n)
    fixed,variable=bounds['tables']['12']
    marks=bounds['report']['figures']['12'][j]
    need(variable['sizes'][j]==marks['elements']==fixed['sizes'][j+1]==n,'aperture index')
    missing=[];caps={};slack=[];allrates=[];steps=[]
    calls=warnings=0
    certs=[]
    for i,row in enumerate(rows):
        need(row['index']==i and direct(row)==direct(base[i]),'direct invariant')
        if row['status']=='verified continuation':
            need(l=='py' and n==4000 and i in (356,398,403,824),'separate recovery')
        else:
            ok=check(row,i)
            need(row['status']=='executed' and row['flags'][0] and all(row['flags'][2:4]),'sample gates')
            if not ok:missing.append(i)
        for key,s,d in zip(SCHEMES[:4],row['stops'],row['checks'][:4],strict=True):
            if s[1]>=REL:caps.setdefault(key,[]).append(i)
            if s[4]>GRAD:caps.setdefault('RGD',[]).append(i)
            if key!='NoRIS' or n==4000:
                calls+=d[3];warnings+=d[2]
        if 'verified'in row:certs.append(row['verified'])
        steps.append(row['stops'][0][0])
        rates=values(row)
        allrates.append(rates)
        if l=='py':
            z=fixed['limits'][i]
            u=variable['limits'][i][j]
            top=[u,u,sum(z[0]),sum(z[j+1]),u,u]
            slack.append([b-v for b,v in zip(top,rates,strict=True)])
    need(sorted(set(k for ids in caps.values()for k in ids))==missing,'limit classification')
    minimum=None if l=='mt'else list(map(min,zip(*slack,strict=True)))
    if minimum is not None:need(min(minimum)>=-1e-8,'bound exceeded')

    curves={}
    for k,series in zip(SCHEMES,zip(*allrates,strict=True),strict=True):
        mu,se=mean_se(series)
        ref=[values(r)[SCHEMES.index(k)]for r in base]
        change,paired=mean_se([s-r for s,r in zip(series,ref,strict=True)])
        stat=dict(mean=mu,se=se,change=change,paired_se=paired)
        if k in TARGETS:
            t=marks['methods'][k]
            residual=mu-t['reading']
            stat.update(reading=t['reading'],allowance=t['allowance'],residual=residual,
                        overlap=abs(residual)<=t['allowance'])
        curves[k]=stat
    stats={}
    if certs:
        for k in KEYS:
            vals=[a[k]for a in certs]
            stats[k]=sum(vals) if k in ('qt_calls','rank_above_one') else max(vals)
    return dict(elements=n,completed=len(rows),new_rows=len(certs),passed=1000-len(missing),
                nonpasses=missing,caps=caps,distinct_subproblems=calls,reported_warnings=warnings,
                ao_steps=sum(steps),ao_early_20=sum(i<20 for i in steps),ao_early_100=sum(i<100 for i in steps),
                certificates=stats,minimum_slack=minimum,curves=curves,
                matches=sum(curves[k]['overlap']for k in TARGETS))


def compare(py,mt):
    # MATLAB and Python use different random streams. Compare the
    # between-stream difference with its unpaired sampling standard error.
    pairs=[]
    for p,m in zip(py,mt,strict=True):
        need(p['elements']==m['elements'],'panel order')
        diff={}
        for k in SCHEMES:
            x=p['curves'][k];y=m['curves'][k]
            se=math.hypot(x['se'],y['se'])
            need(se>0.,'nondegenerate sample variance')
            val=x['mean']-y['mean']
            diff[k]=dict(difference=val,independent_se=se,standardized=val/se)
        pairs.append(dict(elements=p['elements'],curves=diff))
    return pairs



def assemble(groups,bounds,archive4,archive8,repairs,directory=H9,export=None):
    first=archive4.copy()
    for i,q in first_setting(first,repairs,directory):first[i]=q
    need(len(archive8)==279,'active prefix')
    summary={}
    for lane in ('py','mt'):
        table=[]
        for n in GRID:
            rows=first.copy() if lane=='py' and n==4000 else archive8.copy() if lane=='py' and n==8000 else []
            rows.extend(expand(v,lane)for v in groups[lane,n])
            if n==4000:base=rows
            t=report(lane,n,rows,base,bounds)
            if lane=='py' and n==4000:
                for j,k in enumerate(SCHEMES):
                    close(t['curves'][k]['mean'],repairs['means'][j],'earlier 4000')
            if export is not None:export(lane,n,rows)
            table.append(t)
        summary[lane]=dict(series=table,completed=sum(t['completed'] for t in table),
                    new_rows=sum(t['new_rows']for t in table),passed=sum(t['passed']for t in table),
                    matches=sum(t['matches']for t in table),ao_steps=sum(t['ao_steps']for t in table))
    summary['differences']=compare(summary['py']['series'],summary['mt']['series'])
    summary['targets']=list(TARGETS)
    summary['full_paper_pass']=False
    return summary


def start(l,n):
    return (1000 if n==4000 else 279 if n==8000 else 0)if l=='py' else 0


def load_bank(l,n):
    data=[]
    for j in range(start(l,n),1000,50):
        v=read(HERE/f'{l}-{n}-{j:04d}.json')
        need([z[0]for z in v]==list(range(j,min(j+50,1000))),'published page')
        data.extend(v)
    return data



def match(x,y):
    if isinstance(x,dict):
        need(isinstance(y,dict) and x.keys()==y.keys(),'summary mapping')
        for k in x:match(x[k],y[k])
    elif isinstance(x,list):
        need(isinstance(y,list) and len(x)==len(y),'summary length')
        for a,b in zip(x,y,strict=True):match(a,b)
    elif type(x) is float:
        need(type(y)in (float,int) and math.isclose(x,y,abs_tol=2e-11,rel_tol=1e-11),'summary precision')
    else:
        need(type(x)==type(y) and x==y,'summary field')


def recompute():
    from completed import verify
    def check_csv(l,n,rows):
        need((HERE/f'{l}-{n}.csv').read_text(encoding='ascii')==rates_csv(rows),'published rate table')
    summary=assemble({(l,n):load_bank(l,n)for l in ('py','mt')for n in GRID},
                     read(CHAPTER/'bounds.json'),read_batch(4000,H9),read_batch(8000,H9),verify(),export=check_csv)
    match(summary,read(HERE/'summary.json'))
    return summary


def rates_csv(rows):
    import io,csv
    out=io.StringIO()
    writer=csv.writer(out,lineterminator='\n')
    writer.writerow(['index',*SCHEMES,'AO_steps','TwoStage_steps','NoRIS_steps','RandRIS_steps',
                     'RGD_steps','RGD_residual','all_stopped','continuation'])
    for i,r in enumerate(rows):
        need(r['index']==i,'index')
        s=r['stops']
        writer.writerow([i,*values(r),*[p[0]for p in s],s[1][5],s[1][4],
                        int(all(map(terminal,s))),int('original_failed'in r)])
    return out.getvalue()



if __name__=='__main__':
    result=recompute()
    for lane in ('py','mt'):
        print(lane,'verified stops',result[lane]['passed'],'of',result[lane]['completed'])
        print('elements',*SCHEMES)
        for r in result[lane]['series']:
            print(r['elements'],*[round(r['curves'][k]['mean'],5) for k in SCHEMES])
