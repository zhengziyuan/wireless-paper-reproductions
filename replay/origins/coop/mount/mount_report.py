"""Join the controls only after solving them. Keep every draw and compare like cases."""
import csv
import io
import json
import math
from pathlib import Path

from pointing import HERE,PROP,PROFILES,mount,need
from solve_mounts import cases,Channel,check
from propagate import channels
from site_check import verify
from clean_model import ARCH,METHODS
from clean_table import quantities

ALL=('sphere',*PROFILES)
LEVELS=(0,20)


def read(file):
    return json.loads(file.read_bytes())


def table(rows):
    output=io.StringIO()
    writer=csv.DictWriter(output,fieldnames=list(rows[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def saved(tag,folder=HERE):
    grid=cases()
    if tag=='sphere':
        ids={s for s,i,cfg in grid}
        data={}
        for label,lead in [('multi','M'),('single','S')]:
            for path in sorted((PROP/'sphere/states').glob(label+'-*.json')):
                for row in read(path):
                    key=lead+format(row['id'],'03d')
                    if key not in ids:
                        continue
                    need(key not in data,'one nominal result')
                    data[key]=row
        need(set(data)==ids,'same support')
        return data
    data={}
    for path in sorted((folder/'states'/tag).glob('cases-*.json')):
        j,k=map(int,path.stem.split('-')[1:])
        part=read(path)
        need([t['key'] for t in part]==[s for s,i,cfg in grid[j:k]],'register')
        for t in part:
            need(t['profile']==tag and t['key'] not in data,'unique mounting record')
            data[t['key']]=t
    need(len(data)==120,'full profile')
    native=read(folder/'native'/(tag+'.json'))
    need((native['cases'],native['profile'],native['endpoints'])==(120,tag,384)
         and max(native['maxima'])<5.e-4 and native['certificate_error']<1.e-8,
         'independent post-check')
    return data


def evaluate(tag,data,deep=True):
    rows=[]
    summary=dict(profile=tag,cases=len(data),certified=0,phase_runs=0,
                 winning_stop_misses=0,all_stop_misses=0,price_steps=0,zero_value=0)
    for key,idx,cfg in cases():
        row=data[key]
        need(row['id']==idx and row['profile']==tag and row['settings']==cfg.fields(),
             'configuration join')
        if tag!='sphere':
            price=row['pricing']
            need(price['positive']+price['zero']==price['iterations'],'price partition')
            summary['price_steps']+=price['iterations']
            summary['zero_value']+=price['zero']
        if deep:
            if tag=='sphere':
                pair=channels(cfg,'sphere')[0]
            else:
                link,_=mount(cfg,tag)
                pair=[Channel(cfg,flag,link) for flag in (False,True)]
            check(row,cfg,tag,pair)
        for name in (ARCH if cfg.single else METHODS):
            r=row['methods'][name]
            metrics=quantities(cfg,row,11 if cfg.single else (4 if cfg.leo_db==20 else 5),cfg.limit,name)
            for k in ('figure','x','value'):
                metrics.pop(k)
            trial=r.get('control',{})
            if trial:
                winner=trial['winner']
                success=trial['trials'][winner]['ok']
                summary['phase_runs']+=1
                summary['winning_stop_misses']+=int(not success)
                summary['all_stop_misses']+=sum(1 for z in trial['trials']if not z['ok'])
            else:
                winner=success=''
            summary['certified']+=int(r['certified'])
            rows.append(dict(profile=tag,**metrics,certified=int(r['certified']),
                             start=winner,phase_stop=int(success)if trial else ''))
    need(len(rows)==384 and summary['phase_runs']==264,'endpoints')
    summary['endpoints']=len(rows)
    summary['worst_gap']=max(r['relative_gap']for r in rows)
    if tag=='sphere':
        summary['price_steps']=summary['zero_value']=''
    return rows,summary


def paired(rows):
    # Both single-spacecraft apertures are optimized separately.
    index={(z['profile'],z['case'],z['scheme']):z for z in rows}
    need(len(index)==len(rows)==1920,'distinct configurations')
    singles=sorted({v['case']for v in rows if v['layout']=='SST'})
    for z in rows:
        if z['scheme'].endswith('NoRIS'):
            other=index['sphere',z['case'],z['scheme']]
            need(abs(z['minimum']-other['minimum'])<1.e-8,'direct design unchanged')
    pair=[]
    for z in rows:
        if z['layout']!='MSC' or z['scheme']not in ARCH:
            continue
        controls=[index[z['profile'],code,z['scheme']]for code in singles]
        for v in controls:
            if (z['leo_db'],z['limit'])!=(v['leo_db'],v['limit']):
                continue
            need(v['watts']==3*z['watts'] and v['rows']*v['columns']==3*z['rows']*z['columns']
                 and v['cells']==z['cells'] and v['ground_db']==z['ground_db'],'matched resources')
            item=dict(profile=z['profile'],scheme=z['scheme'],leo_db=z['leo_db'],limit=z['limit'],
                      multi=z['case'],single=v['case'],latitude=v['latitude'],rows=v['rows'])
            for metric in ('minimum','sum_rate'):
                item['multi_'+metric]=z[metric]
                item['single_'+metric]=v[metric]
                item[metric+'_ratio']=z[metric]/v[metric]
            pair.append(item)
    need(len(pair)==960,'all layouts')
    score=[];strongest=[]
    for p in ALL:
        for lat in (1.25,2.5):
            pop=[z for z in pair if z['profile']==p and z['latitude']==lat]
            need(len(pop)==96,'two x two x two x twelve')
            out=dict(profile=p,latitude=lat,pairs=len(pop))
            for metric in ('minimum','sum_rate'):
                nums=[z[metric+'_ratio']for z in pop]
                out[metric+'_wins']=sum(v>1.+1.e-7 for v in nums)
                out[metric+'_losses']=sum(v<1.-1.e-7 for v in nums)
                out[metric+'_lowest']=min(nums)
                out[metric+'_highest']=max(nums)
            score.append(out)
            for z in pop:
                if z['rows']!=6:continue
                options=[v for v in pop if v['multi']==z['multi']and v['scheme']==z['scheme']]
                need(sorted(a['rows']for a in options)==[4,6],'same two alternatives')
                best=max(options,key=lambda x:x['single_minimum'])
                strongest.append(best)
    need(len(strongest)==480,'one alternative selected by minimum SINR')
    return pair,score,strongest


def analyze(banks,deep=True):
    rows=[];summaries=[]
    result={}
    for tag in ALL:
        part,meta=evaluate(tag,banks[tag],deep)
        result['rates-'+tag+'.csv']=table(part)
        rows.extend(part);summaries.append(meta)
    pairs,scores,selected=paired(rows)
    result.update({'comparisons.csv':table(pairs),'cooperation.csv':table(scores),
                   'stronger-single.csv':table(selected),'stops.csv':table(summaries)})
    from mount_figures import make
    result.update(make(rows,selected))
    return result


def generate(folder=HERE,deep=True):
    verify(folder/'geometry.json')
    return analyze({k:saved(k,folder)for k in ALL},deep)


if __name__=='__main__':
    for name,body in generate().items():
        need((HERE/name).read_text(encoding='utf8')==body,name)
    print('Verified 480 updated cases, 1,536 updated designs and 960 paired comparisons including reference.')
