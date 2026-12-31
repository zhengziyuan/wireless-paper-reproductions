"""Parameter and algorithm controls using matched designs and channel inputs.

Only the fixed-design evaluations change channel normalization. A comparison
of optimized designs is explicitly separate. None of these operations use
published ordinates to select a numerical parameter or terminal state.
"""
from pathlib import Path
import argparse
import json
import csv
import io
import math
from dataclasses import replace
import numpy as np
from channels import need,inputs
from experiments import read_packet,fields
from model import Scene
from records import tables
from plan import layout
from comparison import average,paired,scores,rows_csv,METRICS
import restart
from attribution import SETS,OFFSET
from budget import load_table

HOME=Path(__file__).resolve().parent


def read(name):
    return json.loads((HOME/name).read_bytes())


def evaluate(i,ids,w,p,r):
    """Rescore at fixed beams, phases and poses. Use the same underlying normals."""
    point=layout()[0][i]
    x=point.active(ids)
    def calc(scene):
        f=scene.field(scene.channels(r),p)
        y=scene.metrics(w,f)
        need(np.min(y['overlap'])>0. and np.min(y['inv'])>0.,'defined score')
        return y
    base=calc(x)
    v=inputs(point.m,point.k,ids)
    # Each archived BS tap has power .005, each reflected user tap .00005.
    # Reproduce the earlier assumed unit power PER PATH on the same samples.
    for key in ('bu_gain','br_gain','ru_gain'):
        v[key]*=math.sqrt(20000. if key=='ru_gain'else 200.)
    var=Scene(v,point.shape,point.b,point.power,point.rho,(point.bs,point.ris),point.rear)
    norm=calc(var)
    if point.b:
        rear=normalized=base
    else:
        # Compare angular redistribution at equal mean gain, then the
        # earlier two-sided law whose mean gain is twice as large.
        both=replace(point,rear=True).active(ids)
        rear=calc(both)
        both.bs.peak=both.ris.peak=1.
        normalized=calc(both)
    q=dict(id=i,n=len(ids))
    for label,info in [('base',base),('unit',norm),('normalized',normalized),('two_sided',rear)]:
        for metric in METRICS:
            q[label+'_'+metric]=average(info[metric])
            q['first_'+label+'_'+metric]=float(info[metric][0])
    # If the archived denominator guard fires, its previous beta is a
    # trajectory quantity and cannot be inferred from this endpoint.
    a=base['overlap']
    b=np.sum(base['pattern']**2,axis=1)
    natural=b/a
    history=(a<1.e-12)|(b<1.e-12)
    clipped=~history&((natural<1.e-8)|(natural>1.e8))
    q.update(old_needs_history=int(history.sum()),old_clips=int(clipped.sum()),
             score_identity=float(np.max(abs(base['utility']-base['rate']+point.rho*base['nmse']))))
    return q


def from_packet(z):
    i=int(z['id'])
    row=fields(z['records'])
    ids=row['seed'].astype(int)
    point=layout()[0][i]
    need(np.array_equal(point.vector(),np.ravel(z['config'])),'matching configuration')
    q=evaluate(i,ids,z['w'],z['phase'],z['angle'])
    for metric in METRICS:
        need(abs(average(row[metric])-q['base_'+metric])<1.e-8,'anchor')
    return q


def at_one_seed():
    for file in sorted((HOME/'samples').glob('cases-*.json')):
        for v in json.loads(file.read_bytes()):
            i=v['id']
            if i>=390:
                continue
            z=layout()[0][i]
            def unpack(name):
                a=np.array(v[name])
                return a[0]+1j*a[1]
            w=unpack('beam').reshape(1,z.m,z.m+z.k)
            p=unpack('phase').reshape(1,36)
            r=np.asarray(v['angle']).reshape(1,6)
            yield evaluate(i,[1],w,p,r)


def compact_stage(delta):
    # Initial scores and alternating-stage metrics use eight significant
    # digits in the primary CSV. The looser tie band is restricted to
    # these stage comparisons. The final scores are round-trip numbers.
    result=paired(delta)
    result[2]=int((delta>2.e-6).sum())
    result[3]=int((delta< -2.e-6).sum())
    return result


def attribution(grid,controls=HOME):
    rows=[]
    archive=read('historical.json')['array']['groups'][0]['means']
    for name,entries in SETS.items():
        for j,i in enumerate(entries):
            code=OFFSET[name]+j
            d=json.loads((controls/f'checks/{name}-{code:03d}.json').read_bytes())
            v=load_table((controls/f'checks/{name}-{code:03d}.csv').read_text('utf8'))
            y=grid[i]
            need(d['number']==i and d['id']==code and len(v['utility'])==100
                 and np.array_equal(v['seed'],np.arange(1,101)),'control setup')
            need(np.max(abs(v['initial']-y['initial']))<1.e-5,'common unoptimized start')
            need(np.max(abs(v['utility']-v['rate']+10*v['nmse']))<1.e-8 and
                 v['overlap'].min()>1.e-14 and v['inv'].min()>0.,'physical comparison')
            for key in ('power_error','modulus','box'):
                need(v[key].max()<1.e-9,'physical checks')
            z=dict(number=i,id=code,n=100,stops=int(v['stop'].sum()),
                   utility=average(v['utility']),rate=average(v['rate']),nmse=average(v['nmse']))
            if name=='cold':
                first=compact_stage(y['seeded']-y['initial'])
                need(first[3]==0,'screen retains the initial candidate')
                z.update(method='ordinary',
                    screened_initial=first,
                    screened_block=compact_stage(scores(y,10.,'block')[0]-v['block_utility']),
                    screened_joint=paired(scores(y,10.,'joint')[0]-v['utility']))
            else:
                z.update(method=d['coefficients'],rejected=int(v['rejected'].sum()),
                    safeguards=int(v['clipped'].sum()),cycles=average(v['outer']),
                    utility_unscaled=average(v['before_rescaling']),power=average(v['raw_power']),
                    archived_utility=archive[0][j%5])
                if j>=5:
                    src=load_table((controls/f'checks/legacy-{code-5:03d}.csv').read_text('utf8'))
                    z.update(fixed_budget_change=paired(v['before_rescaling']-src['before_rescaling']))
            rows.append(z)
    return rows


def map_panels(profile,extended,primary=HOME):
    """Plot-by-plot score differences under clearly identified interventions."""
    points,ids=layout()
    def current_file(file):
        return json.loads((primary/file).read_bytes())
    scoreset=current_file('statistics.json')['means']
    gates={(a['axis'],a['x'],a['baseline']):a for a in current_file('gates.json')}
    equal={a['degrees']:a['records'][1]['means']for a in current_file('equal.json')}
    extra={a['id']:a for a in extended['updated']}
    outputs=[]
    labels=['figure','x','scheme','id','reference','joint','alternate_units_fixed',
            'normalized_two_sided_fixed','two_sided_fixed','two_sided_reoptimized','user_off_reoptimized',
            'two_sided_and_user_off','after_extension']
    for record in csv.DictReader((primary/'panels.csv').read_text('utf8').splitlines()):
        i=int(record['id'])
        metric=record['quantity']
        j=METRICS.index(metric)
        p=points[i]
        key=record['axis']
        x=int(record['x'])
        scheme=record['scheme']
        u=scoreset['joint'][i][j]
        current=profile[i]
        need(abs(current['base_'+metric]-u)<1.e-7,'nominal evaluation')
        need(abs(float(record['joint'])-u)<1.e-7,'plotted grid')
        rear={'array':'rear-array','power0':'rear-power'}.get(key,key)
        def mixed(axis):
            if p.ris is not None:
                return scoreset['joint'][ids[axis,x,scheme]][j]
            if axis=='range':
                return equal[x][j]
            return gates[axis,x,scheme]['mixed_'+metric]
        values=[int(record['figure']),x,scheme,i,float(record['paper']),u,
            current['unit_'+metric],current['normalized_'+metric],current['two_sided_'+metric],
            scoreset['joint'][ids[rear,x,scheme]][j],mixed(key),mixed(rear),
            extra[i][metric] if i in extra else u]
        outputs.append(values)
    need(len(outputs)==558,'all scalar panel coordinates')
    summary=[]
    for j in range(2,17):
        subset=np.array([row[4:]for row in outputs if row[0]==j])
        errors=np.abs(subset[:,1:]-subset[:,:1])
        means=errors.mean(0)
        summary.append(dict(figure=j,n=len(subset),mae=dict(zip(labels[5:],means.tolist()))))
    return rows_csv(labels,outputs),summary


def review(profile,primary=HOME,controls=HOME):
    main=tables(primary/'scores')
    extended=restart.summary(main,restart.load(controls/'restart'))
    text,grid=map_panels(profile,extended,primary)
    return text,dict(controls=attribution(main,controls),errors=grid,extension=extended,
       legacy_floor=sum(x['old_needs_history']for x in profile),
       legacy_clips=sum(x['old_clips']for x in profile),
       largest_identity_error=max(x['score_identity']for x in profile))


def replay_extensions():
    native=read('matlab-extension.json')
    need(native['count']==4849 and max(native['peak'][:8])<1.e-8 and
         max(native['peak'][8:])<1.e-6,'native extension checks')
    cases={row['id']:row for row in native['cases']}
    expected={1000+i:z for i,z in restart.load().items()}
    for family,points in SETS.items():
        for j in range(len(points)):
            idx=OFFSET[family]+j
            expected[idx]=load_table((HOME/f'checks/{family}-{idx:03d}.csv').read_text('utf8'))
    need(sorted(cases)==sorted(expected) and len(cases)==native['checked'],'native extension IDs')
    for idx,row in expected.items():
        target=cases[idx]
        need(len(row['seed'])==target['n'],'native extension sample count')
        empirical=np.array([average(row[k])for k in ('rate','nmse','utility')])
        expected_means=np.asarray(target['means'])
        need(np.max(abs(empirical-expected_means)/np.maximum(1.,abs(expected_means)))<1.e-8,
             'native extension means')
    return native['count']


def verify():
    replay_extensions()
    current=read('parameters.json')
    need(len(current)==390 and [j['id'] for j in current]==list(range(390)),'all settings')
    for s in at_one_seed():
        other=current[s['id']]
        for key,v in s.items():
            if key.startswith('first_'):
                need(abs(v-other[key])<=1.e-8*max(1.,abs(v)),'fixed-state calculation')
    text,d=review(current)
    a=csv.reader(text.splitlines())
    b=csv.reader((HOME/'interventions.csv').read_text('utf8').splitlines())
    for row,ref in zip(a,b,strict=True):
        for x,y in zip(row,ref,strict=True):
            if x!=y:
                need(abs(float(x)-float(y))<1.e-8*max(1.,abs(float(x))),'matched panel')
    return d


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--states',nargs='+',type=Path,help='evaluate full 100-channel MAT exchange files')
    args=p.parse_args()
    if args.states:
        for file in args.states:
            for row in read_packet(file):
                print(json.dumps(from_packet(row),allow_nan=False))
    else:
        z=verify()
        print('Angle and coefficient control settings',len(z['controls']))
        print('Numerical guards needing previous scale',z['legacy_floor'])
        print(json.dumps(z['errors'],indent=2))
