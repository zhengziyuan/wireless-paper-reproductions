"""Offline checks of geometry, controls, sample states and all plotted settings."""
from pathlib import Path
import sys
import json
import csv
import argparse
import hashlib
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from channels import need, decode, aim, DIMS
from model import Scene
from audit import fixed, differential
from records import KEYS,tables,validate,load_table,reuse,assert_nested
from comparison import summary,panels,REFERENCE
from plan import layout
from rebuild import metadata
from archive import compare
from matched import means as paired_means
from link_control import compare as link_means
from equal_bounds import compare as equal_means
import budget


def read(name):
    return json.loads((HERE/name).read_bytes())


def close(a,b,rel=1.e-9):
    a,b = np.asarray(a),np.asarray(b)
    need(a.shape==b.shape and np.isfinite(a).all()and np.isfinite(b).all() and
         np.max(abs(a-b)/np.maximum(1.,abs(b)))<=rel,'numerical check')


def independent_samples():
    points,_ = layout()
    inputs = {}
    for m,k in DIMS:
        row = np.loadtxt(HERE/'draws'/f'm{m}k{k}.csv',delimiter=',',max_rows=1)
        inputs[m,k] = decode(m,k,row)
    done = set()
    worst = 0.
    for path in sorted((HERE/'samples').glob('cases-*.json')):
        for entry in json.loads(path.read_bytes()):
            idx = entry['id']
            z = points[idx]
            need(idx not in done and entry['config']==z.vector(),'sample association')
            done.add(idx)
            row = dict(zip(KEYS,entry['record'],strict=True))
            need(row['seed']==1,'sample seed')
            w = np.array(entry['beam'])
            w = (w[0]+1j*w[1]).reshape(z.m,z.m+z.k)
            t = np.array(entry['phase'])
            t = t[0]+1j*t[1]
            r = np.array(entry['angle'])
            limits = np.repeat([z.bs,z.ris or 0],3)*np.pi/180
            need(np.max(abs(r)-limits)<=1.e-10 and np.max(abs(abs(t)-1.))<=1.e-10 and
                 abs(np.sum(abs(w)**2)-z.power)<1.e-9,'domain')
            v = inputs[z.m,z.k]
            score = fixed(v,0,z.shape,z.b,w,t,r,z.rho,z.ris is not None,z.rear)
            for name in ('rate','nmse','utility','inv'):
                worst = max(worst,abs(score[name]-row[name])/max(1.,abs(row[name])))
    need(worst<1.e-8 and done==set(range(450)),'independent physical recalc')
    return worst


def evidence():
    need(json.loads(json.dumps(metadata()))==read('run.json'),'experiment plan')
    points,names = layout()
    need(len(points)==450 and len(names)==468,'unique settings')
    angles,mask = aim()
    need(mask.sum()==2 and angles.shape==(66,3),'sensing support')
    h = read('historical.json')
    z = compare(h['array'],json.loads(REFERENCE.read_bytes()))
    need([u['inside']for u in z]==[5,5,5,0,0,0,0,0,0],'historical association')
    need(len(h['difference'])==len(z) and h['array']['complete']==[200]*5,'historical coverage')
    for a,b in zip(z,h['difference']):
        close(a['difference'],b['difference'])
    for item in read('draws/summary.json')['streams']:
        file = HERE/'draws'/f"m{item['m']}k{item['k']}.csv"
        need(hashlib.sha256(file.read_bytes()).hexdigest()==item['sha256'],'input fingerprint')
    a = read('audit.json')
    need(a['count']==30 and a['field']<1.e-10 and a['fd']<2.e-6,'field and gradients')
    numbers = read('changes.json')['rows']
    need(sum(u['schemes'][0]['all_falls'] for u in numbers)==1011 and
         sum(u['schemes'][3]['all_falls'] for u in numbers)==0,'common-input ablation')
    need(max(u['schemes'][3]['max_gradient_gap']for u in numbers)<1.e-9,'MM touching condition')
    native = read('matlab.json')
    for tag,size in [('main',45000),('matched',4800),('gates',6000),('equal',1700),('frozen',1700),('longer',1800)]:
        result = native[tag]
        need(result['count']==size and result['checked']==size//100 and
             max(result['peak'][:8])<1.e-8 and max(result['peak'][8:])<1.e-6,'MATLAB evidence')
    timing=read('timing.json')
    need(timing['samples']==500 and timing['order']==['bisection','Newton'],'matched benchmark')
    close(np.median(np.asarray(timing['milliseconds']),axis=0),timing['median'])
    close(timing['median'][0]/timing['median'][1],timing['factor'])
    need(len(timing['checks'])==5 and max(z['error']for z in timing['checks'])<1.e-8,
         'power solver agreement')
    ablation=read('beam-matlab.json')
    need(ablation['draws']==500 and ablation['iterations']==50 and
         ablation['max_absolute_error']<1.e-6,'MATLAB ablation')
    for j,row in enumerate(numbers):
        for k,r in enumerate(row['schemes']):
            ref=[r[name]for name in ablation['columns'][:-1]]+[100]
            close(ablation['per_size'][j][k],ref,1.e-6)
    return points


def walk(left,right):
    if isinstance(left,dict):
        need(set(left)==set(right),'summary keys')
        for s in left:
            walk(left[s],right[s])
    elif isinstance(left,list):
        for x,y in zip(left,right,strict=True):
            walk(x,y)
    elif left is None or isinstance(left,str):
        need(left==right,'summary labels')
    else:
        close(left,right)


def compare_native_fields(item,scores,rho):
    r=scores['rate']
    s=scores['nmse']
    need(item['n']==len(r)==100,'native count')
    close([r.mean(),s.mean(),np.mean(r-rho*s)],item['means'],1.e-8)
    for key in ('box','power_error','modulus'):
        need(0.<=scores[key].min()<=scores[key].max()<1.e-9,'native domain')
    need(r.min()>=0 and 0.<=s.min()<=s.max()<=1. and scores['overlap'].min()>0.,'control metrics')


def check_native(data,paired,sensitivity,extra):
    from matched import ORIGINALS
    all_rows = read('matlab.json')
    for tag,source,ids,offset in [
        ('main',data,list(range(450)),0),('matched',paired,ORIGINALS,450),
        ('gates',sensitivity,list(range(60)),500),('equal',extra,list(range(17)),600)]:
        for j,i in enumerate(ids):
            v=source[i]
            native=all_rows[tag]['rows'][j]
            need(native['id']==offset+j,'MATLAB control ID')
            rho=layout()[0][i].rho if tag=='main'else 10
            compare_native_fields(native,v,rho)
            if tag=='main':
                continue
            need(all(np.isfinite(t).all() and t.shape==(100,)for t in v.values()),'finite controls')
            need(np.all(v['initial']<=v['seeded']+1.e-5)and
                 np.all(v['block_rate']-rho*v['block_nmse']<=v['rate']-rho*v['nmse']+1.e-5),
                 'control ascent')
            need(np.isin(v['joint_stop'],[0.,1.]).all()and np.max(v['iterations'])<=360,
                 'control status')


def budget_audit(data):
    native=read('matlab.json')
    for tag,ids in budget.CASES.items():
        for n in ids:
            stem=f'budgets/{tag}-{n:03d}'
            z=read(stem+'.json')
            v=budget.load_table((HERE/(stem+'.csv')).read_text('utf8'))
            row=native[tag]['rows'][ids.index(n)]
            need(row['id']==z['id'],'control association')
            compare_native_fields(row,v,layout()[0][n].rho)
            walk(budget.summarize(tag,n,data[n],v),z['summary'])
            need(z['n']==100 and z['largest_loss']<1.e-8,'ordered steps')


def coordinate_regression(data):
    q=read('coordinate-check.json')
    need(q['setting']==264 and len(q['rows'])==1,'angle regression')
    row=q['rows'][0]
    need(row['id']==36 and row['original_steps']==3 and row['candidate']<0,'no accepted update')
    a,b=row['ao'],row['packed']
    need(a['overlap']>1.e-14>=b['overlap']and b['inv']>0.,'near guard values')
    u=a['angles'][0]
    need(u!=b['angles'][0] and u/.18*.18==b['angles'][0],'one-step representation change')
    for t in row['trials']:
        need(t['candidate']<0 and t['misses']==3,'stricter trial threshold cannot change input')
    saved=data[q['setting']]
    i=row['id']-1
    need(saved['joint_stop'][i]==0 and saved['misses'][i]==3,'retain original stop category')
    close(saved['rate'][i],a['rate'])
    close(saved['nmse'][i],a['nmse'])
    need(saved['overlap'][i]>1.e-14,'retain feasible input')
    notes={}
    for f in (HERE/'controls').glob('control-*.json'):
        for item in json.loads(f.read_bytes())['visibility']:
            for z in item.get('scale_checks',[]):
                key=item['id'],z['seed']
                need(key not in notes and z['accepted']==0 and z['retained_overlap']>1.e-14,
                     'incumbent retained at boundary')
                need(data[key[0]]['overlap'][key[1]-1]==z['retained_overlap'],'lossless overlap')
                notes[key]=z
    need((264,36)in notes,'guard occurrence')
    from restart import load
    entries=load()
    repeated=set()
    for path in (HERE/'restart').glob('guard-*.json'):
        for row in json.loads(path.read_bytes()):
            i=row['id']
            rec=entries[i]
            need(len(rec['seed'])==row['n'] and int(rec['stop'].sum())==row['stop'],
                 'additional stop counts')
            for z in row['safeguards']:
                k=i,z['seed']
                need(k in notes and k not in repeated and z['accepted']==0,'guarded start')
                j,=np.flatnonzero(rec['seed']==k[1])
                need(rec['stop'][j]==0 and rec['misses'][j]==3 and
                     rec['overlap'][j]==z['retained_overlap'] and
                     z['rounded_overlap']<=1.e-14<z['retained_overlap'],'unchanged guard')
                repeated.add(k)
    need(repeated==set(notes),'all guard occurrences retained')


def revised_curves():
    from revised import verify
    need(verify()==16,'revised plot count')
    by_id=layout()[0]
    record=read('statistics.json')
    lines=list(csv.DictReader((HERE/'revised.csv').read_text('utf8').splitlines()))
    need(len(lines)==706 and
         not {'reference','paper','old'}.intersection(lines[0]),'separate revised values')
    for r in lines:
        i=int(r['id'])
        x=by_id[i]
        y=record['means']['reuse'][i]
        q=record['se']['reuse'][i]
        need(x.rho==float(r['rho']) and not x.rear and int(r['channels'])==100,'new setting')
        close([float(r[k]) for k in ('utility','rate','nmse')],y)
        close([float(r[k]) for k in ('utility_se','rate_se','nmse_se')],q)
        close(float(r['x']),y[2] if int(r['figure'])==17 else float(r['coordinate']))
        close(float(r['y']),float(r[r['quantity']]))


def check_axes(data):
    stats=read('statistics.json')
    for i,p in enumerate(layout()[0]):
        t = data[i]
        mean = [np.mean(t['rate']-p.rho*t['nmse']),np.mean(t['rate']),np.mean(t['nmse'])]
        close(mean,stats['means']['joint'][i])
    raw,agreement = panels(stats,json.loads(REFERENCE.read_bytes()))
    rows = list(csv.reader((HERE/'panels.csv').read_text('utf8').splitlines()))
    calc = list(csv.reader(raw.splitlines()))
    need(len(rows)==559 and rows[0]==calc[0] and sum(z['n'] for z in agreement)==558,'panel detail')
    for a,b in zip(rows[1:],calc[1:],strict=True):
        need(a[:6]==b[:6],'association')
        close(np.array(a[6:],float),np.array(b[6:],float))
    paired = tables(HERE/'matched')
    sensitivity = tables(HERE/'gates')
    extra = tables(HERE/'equal')
    need(len(paired)==48 and len(sensitivity)==60 and len(extra)==17,'controls')
    check_native(data,paired,sensitivity,extra)
    for a,b in zip(equal_means(data,sensitivity,extra),read('equal.json'),strict=True):
        need(a['degrees']==b['degrees'],'equal ranges')
        for k in a.keys()-{'degrees','records'}:
            close(a[k],b[k])
        for c,d in zip(a['records'],b['records'],strict=True):
            need(c['variant']==d['variant'] and c['source']==d['source'],'angle variant')
            for key in ('id','stops','means','se'):
                close(c[key],d[key])
    for actual,stored in [(paired_means(data,paired),read('matched.json')),
                          (link_means(data,sensitivity),read('gates.json'))]:
        for a,b in zip(actual,stored,strict=True):
            need(set(a)==set(b),'control columns')
            for k in a:
                if isinstance(a[k],str):
                    need(a[k]==b[k],'control labels')
                else:
                    close(a[k],b[k])
    # Dropping a missing row or supplying a false seed is not a valid mean.
    sample = (HERE/'scores'/'batch-000.csv').read_text('utf8').strip().splitlines()
    for bad in (sample[:-1],[sample[0],sample[2],sample[1],*sample[3:]]):
        try:
            load_table('\n'.join(bad))
        except ValueError:
            pass
        else:
            raise ArithmeticError('invalid table accepted')


def transferred_samples(chosen):
    points,_=layout()
    examples={}
    for f in (HERE/'samples').glob('cases-*.json'):
        for row in json.loads(f.read_bytes()):
            examples[row['id']]=row
    inputs={}
    for m,k in DIMS:
        row=np.loadtxt(HERE/'draws'/f'm{m}k{k}.csv',delimiter=',',max_rows=1)
        inputs[m,k]=decode(m,k,row)
    for i,z in enumerate(points):
        j=int(chosen[i]['source'][0])
        if i==j:
            continue
        source=examples[j]
        need(z.contains(points[j]),'compatible transfer')
        a=np.array(source['beam'])
        w=(a[0]+1j*a[1]).reshape(z.m,z.m+z.k)
        w*=np.sqrt(z.power/points[j].power)
        t=np.array(source['phase'])
        p=t[0]+1j*t[1]
        r=np.array(source['angle'])
        v=fixed(inputs[z.m,z.k],0,z.shape,z.b,w,p,r,z.rho,z.ris is not None,z.rear)
        close(np.sum(abs(w)**2),z.power)
        for key in ('rate','nmse','utility'):
            close(v[key],chosen[i][key][0],1.e-8)


def exercise_limits():
    from design import ordinary,stable
    from channels import power
    points,_=layout()
    x=points[12].active([1,10])
    both=points[402].active([1,10])
    w,phase,r=ordinary(x)
    # The normals have the same orientation and identical offsets in the
    # two copies. Only the visibility convention differs.
    a=x.channels(r)
    b=both.channels(r)
    expected=2*np.prod(points[12].shape)
    direct=power(a[0][:,:,x.k:]).sum(1)
    rear=power(b[0][:,:,x.k:]).sum(1)
    need(np.allclose(rear,expected)and np.all((direct==0).sum(1)==33),'front hemisphere')
    changed=r.copy()
    changed[:,0]=np.pi/2
    need(not stable(x,x.channels(changed)).any(),'grazing directions')
    no=points[17].active([1,10])
    links=no.channels(r)
    close(no.field(links,phase),links[0])
    a=x.metrics(w,x.field(a,phase))
    v=2.4*w
    c=x.metrics(v,x.field(x.channels(r),phase))
    close(a['nmse'],c['nmse'])
    need((c['rate']>=a['rate']-1.e-10).all(),'nondecreasing rate under scaling')
    empty=x.metrics(np.zeros_like(w),x.field(x.channels(r),phase))
    need((empty['inv']==0).all() and (empty['overlap']==0).all(),'undefined finite scale')
    close(empty['nmse'],np.ones(2))
    need(not points[17].contains(points[16]) and not points[16].contains(points[12])
         and not points[12].contains(points[402]),'incompatible transfer')

    # The 17th trial can still have curvature far below the analytic cap.
    # A deliberately tiny prior and a large penalty exercise the final
    # explicit test without depending on any one optimizer trajectory.
    from beam import update
    from dataclasses import replace
    scene=replace(points[45],rho=100000.).active([1,10,89])
    beam,theta,r=ordinary(scene)
    f=scene.field(scene.channels(r),theta)
    attempts=[]
    new,cap,count=update(scene,f,beam,np.zeros(scene.size),fallback=attempts)
    need(bool(attempts) and count.max()==18 and
         all(t['last']<t['global_bound'] and t['excess']>0. for t in attempts),
         'explicit global majorizer trial')
    need(np.min(scene.metrics(new,f)['utility']-scene.metrics(beam,f)['utility'])>=-1.e-8,
         'majorizer fallback preserves the incumbent')
    record=read('checks/cold-809.json')['curvature_retry']
    need(any(t['seed']==89 and t['last']<t['global_bound'] and t['excess']>0.
             for t in record),'logged curvature edge case')


def deep(data):
    from inspect_results import audit
    from adjustments import verify as verify_controls
    walk(verify_controls(),read('effects.json'))
    walk(audit(),read('inspection.json'))
    exercise_limits()
    rows = differential()
    chosen = reuse(data)
    assert_nested(data,chosen)
    transferred_samples(chosen)
    stats,_ = summary(data,chosen)
    for tag in ('block','joint','reuse'):
        close(stats['means'][tag],read('statistics.json')['means'][tag])
        close(stats['se'][tag],read('statistics.json')['se'][tag])
    seen = set()
    for path in (HERE/'selection').glob('source-*.csv'):
        for row in np.loadtxt(path,skiprows=1,delimiter=',',dtype=int,ndmin=2):
            idx = row[0]
            need(idx not in seen,'unique selection')
            close(row[1:],chosen[idx]['source'],0.)
            seen.add(idx)
    need(seen==set(range(450)),'all transfer witnesses')
    from experiments import solve
    from design import Policy
    from polish import Refinement
    for idx in (0,42,59,72,114,422):
        _,r=solve(idx,[1,10],Policy(outer=2),Refinement(steps=8))
        need(r['records'].shape==(2,len(KEYS)),'live optimization')
    for idx in (12,42,47):
        f=budget.frozen.solve(idx,[1,10],budget.frozen.Budget(cycles=2))
        need(f['history'].shape==(2,5,2),'frozen order')
    print('Additional checks',len(rows),'derivative settings,',len(seen)*100,'transfer witnesses')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--deep',action='store_true')
    args=parser.parse_args()
    evidence()
    data=tables()
    validate(data)
    check_axes(data)
    revised_curves()
    from adjustments import replay_extensions
    from restart import load as extra_entries, summary as extra_summary
    additions=replay_extensions()
    walk(extra_summary(data,extra_entries()),read('effects.json')['extension'])
    coordinate_regression(data)
    budget_audit(data)
    err=independent_samples()
    if args.deep:
        deep(data)
    print('ISAC',len(data)*100,'raw states, 16000 controls and',additions,'additional returns. Independent samples',len(data),
          'max scaled error',err)


if __name__=='__main__':
    main()
