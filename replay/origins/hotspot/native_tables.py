"""Paired comparison of independently optimized downlinks in two languages."""
import json
import numpy as np
from pathlib import Path
from check_bank import rows,settings,read,need,HERE,FOLDER
from channel_tables import export,series
from instant_study import stats

NATIVE=('Direct','Random','Trust','Alternating','Joint','Polished')
STORE=HERE/'native'


def vector(x,dtype=float):
    return np.asarray(x,dtype=dtype).reshape(-1)


def compare(q,x,records):
    py=series(q,x)
    panel=q['panel'];index=q['index']
    lost=q['admission']['excluded']
    valid=sorted(set(range(1000))-set(lost))
    ids=[];excluded=[]
    raw={k:[]for k in (*NATIVE,'AO20')}
    count={k:dict(stopped=0,seconds=0.,minimum=1.,power=0.,max_score_error=0.,blocked=0,
                  gap=0.,phase=0.,path=[],profile=[])for k in NATIVE}
    audit=0.
    for z in records:
        need(panel==z['panel']and index==z['index'],'case')
        cfg=z['profile'];screen=z['screen']
        need(cfg['U']==q['users']and cfg['M']==q['M']and cfg['layout']==q['layout'],'layout')
        need(abs(cfg['amplitude']-q['gain'])<1.e-10 and abs(cfg['ratio']-q['beta'])<1.e-9,'fading')
        subset=list(map(int,vector(z['admitted'],int)))
        denied=list(map(int,vector(z['excluded'],int)))
        need(set(subset)<=set(valid)and set(denied)<=set(lost),'MATLAB admissions')
        n=len(subset);ids+=subset;excluded+=denied
        need(screen['count']==n and screen['slack']>0. and screen['protected_error']<1.e-8,'admission checks')
        audit=max(audit,screen['protected_error'])
        for m in NATIVE:
            result=z[m];item=count[m]
            missed=set(vector(result['failed'],int))
            blocked=set(vector(result['blocked'],int))
            need(result['pass']==n-len(missed)and blocked<=missed<=set(subset),'native exits')
            if m=='Trust':
                stage=result['phase']
                need(set(vector(stage['pending'],int))<=missed and
                     stage['passed']>=result['pass'] and result['active_pass']>=result['pass'],'trust exits')
            t=vector(result['rates']);h=vector(result['mean_path']);b=vector(result['mean_user'])
            need(len(t)==n and min(t)>=0. and len(b)==q['users'] and
                 abs(sum(b)-t.mean())<1.e-7 and abs(t.mean()-h[-1])<1.e-8 and np.min(np.diff(h))>=-1.e-8,'mean path')
            need(result['max_power']<1.e-7 and result['min_margin']>-1.e-8 and
                 result['max_return_error']<1.e-7,'independent downlink')
            if not missed:need(max(result['gap'],result['angle'])<=1.001e-5,'native stationarity')
            item['minimum']=min(item['minimum'],result['min_margin'])
            item['power']=max(item['power'],result['max_power'])
            item['max_score_error']=max(item['max_score_error'],result['max_return_error'])
            item['blocked']+=len(blocked);item['stopped']+=result['pass'];item['seconds']+=result['seconds']
            item['gap']=max(result['gap'],item['gap']);item['phase']=max(result['angle'],item['phase'])
            item['path'].append(n*h);item['profile'].append(n*b)
            raw[m].extend(t)
        raw['AO20'].extend(vector(z['Alternating']['AO20']))
    need(ids==valid and excluded==lost,'one record per input')
    need(min(np.array(raw['Polished'])-raw['Alternating'])>-1.e-7,'warm improvement')
    need(min(np.array(raw['Alternating'])-raw['AO20'])>-1.e-7,'AO path')
    out=[]
    for k,y in raw.items():
        t=np.array(y);p=py[k]
        need(p.shape==t.shape,'aligned trials')
        d=t-p;r=stats(d)
        a=count.get(k)
        if a is not None:
            met=(x if k in x['methods']else q)['methods'][k]
            path=sum(a.pop('path'))/len(t)
            py_path=np.array(met['means'])
            dev=float(np.max(abs(path-py_path)))
            prof=float(np.max(abs(sum(a.pop('profile'))/len(t)-met['per_user'])))
            exits=a['stopped'];ok=met['stopped']
        else:
            dev=prof=exits=ok=None
            a={key:None for key in ['blocked','seconds','minimum','power','max_score_error','gap','phase']}
        out.append(dict(panel=panel,index=index,method=k,trials=len(t),python=float(p.mean()),
              matlab=float(t.mean()),python_stops=ok,matlab_stops=exits,difference=r['mean'],paired_SE=r['se'],
              absolute_mean=float(abs(d).mean()),maximum=float(max(abs(d))),within_1e5=int(sum(abs(d)<=1.e-5)),
              outside_01=int(sum(abs(d)>.1)),mean_trajectory_gap=dev,user_mean_gap=prof,
              line_exits=a['blocked'],seconds=a['seconds'],protected=a['minimum'],power=a['power'],
              downlink=a['max_score_error'],share=a['gap'],phase=a['phase'],screen=audit))
    return out


def summarize(folder=STORE,inputs=FOLDER):
    results=[]
    for p,i in settings():
        q,x,_=rows(p,i,inputs)
        results.extend(compare(q,x,read(folder/f'{p}-{i}.json')))
    counts={}
    for name in NATIVE:
        v=[a for a in results if a['method']==name]
        counts[name]=dict(cases=len(v),trials=sum(a['trials']for a in v),
           python=sum(a['python_stops']for a in v),matlab=sum(a['matlab_stops']for a in v),
           max_mean=max(abs(a['difference'])for a in v),max_trial=max(a['maximum']for a in v),
           mean_path=max(a['mean_trajectory_gap']for a in v),max_power=max(a['power']for a in v),
           min_margin=min(a['protected']for a in v),score_gap=max(a['downlink']for a in v),
           agree=sum(a['within_1e5']for a in v),separated=sum(a['outside_01']for a in v))
    return dict(summary=counts,table=export(results))


if __name__=='__main__':
    z=summarize()
    need(z['summary']==read(HERE/'native-summary.json'),'solver summaries')
    need(z['table']==(HERE/'native-comparison.csv').read_text('utf8'),'paired differences')
    print(z['summary'])
