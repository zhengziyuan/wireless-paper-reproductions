"""Summarize a phase-only ablation with common channel and beam updates."""
import csv
import io
from two_stage_history import (STORAGE,ROOT,LENGTH,CASES,GAIN,LATER,tags,validate,
                               need,np,json)
from phase_polynomial import pairs,form,physical,Polynomial
from plots import Canvas,axis,curve,INK,MUTED,GREY,GREEN,BLUE,GOLD,PURPLE,ORANGE

TAGS=('indexed','complete','conditional','alternative')


def read(f):return json.loads(f.read_bytes())


def packed(rows):
    s=io.StringIO()
    z=csv.DictWriter(s,fieldnames=list(rows[0]),lineterminator='\n')
    z.writeheader()
    z.writerows(rows)
    return s.getvalue()


def checkpoints(scenes,data):
    rows=[]
    for q in data['snapshots']:
        u=q['U'];db=q['db']
        x=physical(scenes[u-1],db,reflected=.04)
        F=form(x,u)
        y=np.array(q['angles'])
        a=q['signal']
        terms=sum(q['pair'])
        value,grad=Polynomial(F,GAIN[u-1]).objective(y)
        err=max(abs(value-q['loss']),abs(value-q['delta']-(terms-a*GAIN[u-1])))
        need(err<1.e-6,'compact phase formula')
        lag=value-q['reported']
        other=Polynomial(F,LATER[u-1]).objective(y)[0]-q['reported']
        rows.append(dict(id=q['id'],U=u,db=db,iterations=q['step'],logged=q['reported'],
             cost=value,loss_gap=lag,other_gap=other,angular_norm=np.linalg.norm(grad),
             desired=GAIN[u-1],alternative=LATER[u-1],coefficient_gap=q['delta'],
             probe_gap=max(q['probes']),slope_error=q['derivative']))
    return rows


def report():
    records=read(ROOT/'statistical.json')['comparisons']
    scenes=read(ROOT/'scenes.json')
    evidence=read(ROOT/'phase-history.json')
    checks=checkpoints(scenes,evidence)
    rows=[];comparisons=[]
    for i,(u,db)in enumerate(CASES):
        t=read(STORAGE/f'case-{i:02d}.json')
        need((u,db)==(t['U'],t['db']),'slots')
        validate(scenes[u-1],t)
        [score]=[r for r in records if(r['scheme'],r['U'],r['db'])==('TwoStage',u,db)]
        for k,z in t['designs'].items():
            tr=z['trials'];r=tr[z['winner']['seed']]
            delta=r['terminal']-score['reference']
            rows.append(dict(U=u,db=db,source=score['id'],variant=k,starts=len(tr),selected=r['seed'],
                 at=t['keep'],saved=score['returned'],reading=score['reference'],allowance=score['allowance'],
                 score=r['terminal'],difference=delta,within=abs(delta)<=score['allowance'],
                 mean=float(np.mean([s['terminal']for s in tr])),unit=r['unit'],protected=r['protected'],
                 passes=sum(y['phase_pass']for y in tr),growth=sum(y['unit']-y['noise'][0]>1.e-7 for y in tr),
                 moving=sum(abs(y['noise'][t['keep']-1]-y['noise'][t['keep']-2])>1.e-5 for y in tr),
                 bound=max(y['max_gap']for y in tr),primal=max(y['max_primal']for y in tr),
                 phase_worst=max(y['residual']for y in tr),iteration_peak=max(y['iterations']for y in tr),
                 avg_phase_calls=float(np.mean([y['phase_calls']for y in tr])),
                 avg_active_calls=float(np.mean([y['active_calls']for y in tr])),full=max(y['record'][-1]for y in tr)))
            if k=='indexed':continue
            for metric in ('terminal','unit','protected'):
                diff=np.array([s[metric]-a[metric]for s,a in zip(tr,t['designs']['indexed']['trials'],strict=True)])
                mu=float(diff.mean());se=float(diff.std(ddof=1)/np.sqrt(len(diff)))
                comparisons.append(dict(U=u,db=db,variant=k,metric=metric,mean=mu,SE=se,lo=mu-1.96*se,
                      hi=mu+1.96*se,improved=int(sum(diff>1.e-7)),reduced=int(sum(diff< -1.e-7))))
    summary={}
    for k in TAGS:
        z=[r for r in rows if r['variant']==k]
        move=[r for r in comparisons if r['variant']==k and r['metric']=='unit']
        summary[k]=dict(cases=len(z),within=sum(r['within']for r in z),
               starts=sum(r['starts']for r in z),phase_pass=sum(r['passes']for r in z),
               moving=sum(r['moving']for r in z),max_gap=max(r['bound']for r in z),
               max_violation=max(r['primal']for r in z),iterations=max(r['iteration_peak']for r in z),
               mean_abs=float(np.mean([abs(r['difference'])for r in z])),
               positive=sum(r['lo']>0 for r in move),negative=sum(r['hi']<0 for r in move))
    return dict(summary=summary,rates=packed(rows),pairs=packed(comparisons),snapshots=packed(checks),
              svg=illustrate(rows))


def illustrate(records):
    c=Canvas(1152,645,'Figure 10    |    The two-stage phase objective',
        'Historical diagonal constraints    /    Best terminal SIR scores in bit/s/Hz    /    50 matched starts per method')
    names=['Indexed terms','All pairs','Conditional moments','Saved record']
    cols=[PURPLE,ORANGE,GREEN,INK]
    for j,(s,col)in enumerate(zip(names,cols)):
        x=[35,267,451,788][j]
        if j!=3:c.line(x,110,x+32,110,col,2.6)
        c.dot(x+16,110,col,5.5 if j==3 else 3.8,j==3)
        c.label(x+40,115,s,14,col,bold=True)
    low=min(min(r['score'],r['saved'])for r in records)
    high=max(max(r['score'],r['saved'])for r in records)
    y=range(2*int(low//2),2*int(np.ceil(high/2))+1,2)
    for i,b in enumerate([0,10,20]):
        xy=axis(c,77+368*i,201,297,280,f'Satellite factor {b} dB',range(1,7),y,'Hotspot users',(.75,6.25))
        for j,k in enumerate(['indexed','complete','conditional','indexed']):
            z=[r for r in records if r['variant']==k and r['db']==b]
            curve(c,xy,[(r['U'],r['saved'if j==3 else 'score'])for r in z],cols[j],
                  'paper'if j==3 else 'points',5.6 if j==3 else 3.2)
    c.label(34,594,'All pairs changes the list of user pairs. With one or two users the list is already complete.',15)
    c.label(34,619,'Conditional moments also change the projection and pair formula. The CSV includes an alternative weight for five users.',14,MUTED)
    return c.finish()


if __name__=='__main__':
    r=report()
    need(r['summary']==read(ROOT/'staged-summary.json'),'report')
    for tag in ('rates','pairs'):
        need(r[tag]==(ROOT/f'staged-{tag}.csv').read_text('utf8'),tag)
    need(r['svg']==(ROOT/'staged.svg').read_text('utf8'),'phase figure')
    print(r['summary'])
