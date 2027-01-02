"""Audit fixed schedules, per-target powers and phase derivatives in Figure 4."""
import argparse
import csv
import io
import json
from pathlib import Path
import numpy as np
from peak_check import DIRECTIONS,ROOT,check,require

ORIGINS={'analytic':'../contrast/path-analytic-70-2.json',
         'sinr851':'../contrast/path-sinr-851-70-2.json',
         'exchange':'../sector.json'}
NAMES={'analytic':'Analytic start','sinr851':'SINR 851 start','exchange':'Exchange',
       'grid':'Finite grid','move':'Continuous peaks','sector':'After exchange','mesh851':'Scan-only control',
       'floor851':'Power floors','flooranalytic':'Power floors'}


def read(file):
    return json.loads(file.read_bytes())


def sources():
    records={name:read(ROOT/path)for name,path in ORIGINS.items()}
    for path in sorted(ROOT.glob('*-*.json')):
        stem,stage=path.stem.split('-')
        require(stem in NAMES and stage in ('pilot','early','capped','warm','solved','fixed','second','ridge','refined','tracked','local','advanced','final'),'trial identifier')
        records[stem+'_'+stage]=read(path)
    return records


def base(name):
    return 'analytic'if name.split('_')[0]in ('analytic','grid','move','flooranalytic')else 'sinr851'


def provenance(name,q,records):
    start=records[base(name)]
    require(q['point']['slots']==start['point']['slots'],'frozen schedule')
    if name in ORIGINS:
        if name=='exchange':
            require(q['source']==Path(ORIGINS['sinr851']).stem,'exchange source')
            require(len(q['history'])==17 and all(t['steps']==115 for t in q['history']),
                    'exchange iteration budgets')
        else:require(len(q['steps'])==28 and not q['final_stop'],'prior finite-grid budget')
        return
    kind,stage=name.split('_')
    require(q['mode']==('grid'if kind in ('grid','mesh851')else 'sector'),'domain')
    if kind.startswith('floor')or kind=='mesh851':
        power=np.array(q['test']['floor']['minimum'])
        require(np.max(abs(power-start['point']['desired']))<1.e-10,'original echo thresholds')
    else:require('floor'not in q['test'],'unrestricted target powers')
    if stage in ('early','capped'):
        require(kind=='grid'and q.get('warm')=='grid-pilot.json'and
                q['reason']=='limited_model_gain','superseded grid step')
    if stage=='warm':
        expected={'mesh851':'floor851-fixed.json','grid':'grid-pilot.json','move':'move-pilot.json','sector':'sector.json',
                  'floor851':Path(ORIGINS['sinr851']).name,
                  'flooranalytic':Path(ORIGINS['analytic']).name}
        require(q.get('warm',q.get('source'))==expected[kind],'initial phase source')
    if stage in ('second','ridge','refined','tracked','local','advanced','final'):
        parent=Path(q['warm']).stem.replace('-','_')
        require(parent in records and parent.startswith(kind+'_'),'continuation source')
        require(records[parent]['point']['slots']==q['point']['slots'],'same displacement schedule')
    if stage in ('local','advanced','final'):
        v=[step for step in q['trace']if step['iteration']==q['chosen']]
        require(len(v)==1 and abs(v[0]['db']-q['final']['hard_db'])<1.e-9,
                'chosen angular checkpoint')
        require(q['final']['hard_db']>=q['initial']-1.e-8 and
                q['chosen']<=q['iterations']<=q['cap'],'selected checkpoint and iteration budget')
        count=q['accepted']+q['resets']
        if q.get('broad_guard'):
            require(count+q['exchanges']+q['rejected']==q['iterations'] and
                    q['exchanges']==len(q['adjustments']) and
                    q['broad_searches']==1+q['accepted']+2*q['exchanges']+q['rejected'],
                    'broad search before each committed phase update')
        else:
            require(v[0]['full']and count==q['attempts']<=q['iterations'],
                    'periodic full angular checkpoint')
    if stage in ('fixed','solved'):
        require(q['reason']=='first_order' and q['test']['gradient']<1.e-8,'polish diagnostics')
    if stage=='pilot':
        require(q['source']==Path(ORIGINS['analytic']).name and max(q['derivatives'])<1.e-5 and q['completed']==len(q['temperatures']),
                'temperature sequence and derivatives')
    if stage in ('early','capped','warm','second','ridge','refined','tracked'):
        allowance=sum(z['loss_db']for z in q.get('adjustments',[]))
        require(q['final']['hard_db']>=q['initial']-1.e-8-allowance and
                np.min(np.diff([h['db']for h in q['trace']]+[q['final']['hard_db']]))>=-1.e-8-allowance,
                'accepted step history')
        require(0<=q['accepted']+q['resets']+q.get('exchanges',0)<=q['cap'] and q['calls']>=q['accepted'],
                'phase search budget')


def tolerance(name):
    if name.endswith(('_fixed','_tracked','_local','_advanced','_final'))and not name.startswith('grid_'):return 2.5e-6
    return .001


def rebuild(records,cached=None,only=None):
    data={}
    for key,q in records.items():
        if only is not None and key not in only:continue
        provenance(key,q,records)
        ref=None if cached is None else cached.get(key)
        coarse=ref.get('standard',ref)if ref is not None else None
        row=check(q,tolerance(key),control=key in ORIGINS,retained=coarse)
        if key.endswith('_fixed'):
            from tight_sector import upgrade
            row=upgrade(q,row,archived=ref)
        row.update(filename=ORIGINS.get(key,key.replace('_','-')+'.json'),source=base(key))
        if key=='exchange':
            require(row['upper_db']>=q['lower']-1.e-8 and row['lower_db']<=q['upper']+1.e-8,
                    'independent enclosure intersects previous report')
        if ref is not None:
            compare(row,ref)
            data[key]=ref
        else:data[key]=row
    return data


def chosen(data):
    """Use the best fixed-design enclosure in each scheme and schedule."""
    result=set(ORIGINS)|{'move_pilot'}
    for stem in ('grid','floor851','flooranalytic'):
        choices=[k for k in data if k.startswith(stem+'_')and not k.endswith('_pilot')]
        if not choices:continue
        field='grid_db'if stem=='grid'else 'lower_db'
        best=max(choices,key=lambda k:data[k][field])
        ties=[k for k in choices if data[k]['certificate']['log_pass']
              and data[k][field]>=data[best][field]-1.e-8]
        if ties:best=min(ties,key=lambda k:data[k]['certificate']['gradient'])
        result.add(best)
    return result


def target_table(records,data):
    selected=chosen(data)
    rows=[]
    for key,v in data.items():
        q=records[key]
        d=v['service']
        origins=data[base(key)]['service']
        floors=q.get('test',{}).get('floor')
        active=q.get('test',{}).get('active',[])
        for k,w in enumerate(v['peaks']):
            az,polar=DIRECTIONS[k]
            margin=float(np.log(d['power'][k]/origins['power'][k]))
            if floors:
                require(margin>=-1.e-8 and abs(margin-floors['log_surplus'][k])<1.e-8,
                        'physical power floor relative to schedule')
            rows.append(dict(design=key,schedule=base(key),selected=int(key in selected),target=k,azimuth=az,polar=polar,
                slot=w['slot'],grid_db=float(10.*np.log10(q['point']['ratio'][k])),
                dense_db=float(10.*np.log10(q['dense']['ratio'][k])),lower_db=w['lower_db'],
                upper_db=w['upper_db'],peak_azimuth=w['angle'][0],peak_polar=w['angle'][1],
                signal=d['power'][k],baseline_signal=origins['power'][k],
                power_change_db=10.*margin/np.log(10.),
                floor_log_slack=margin if floors else '',
                floor_active=int(abs(margin)<1.e-7)if floors else '',
                floor_multiplier=floors['multipliers'][k]if floors else '',
                log_ratio_weight=sum(r['weight']for r in active if r['target']==k)if active else '',
                interference=d['interference'][k],noise=d['noise'],sinr=d['sinr'][k],
                sinr_db=float(10.*np.log10(d['sinr'][k])),
                sinr_change_db=float(10.*np.log10(d['sinr'][k]/origins['sinr'][k])),
                archive_sinr_db=float(10.*np.log10(d['archive_sinr'][k])),boxes=w['boxes']))
    return rows


def accounting(key,q):
    """Distinguish solver iterations, phase moves and retained checkpoints."""
    if key in ORIGINS:
        block='history' if key=='exchange'else 'steps'
        item='steps' if key=='exchange'else 'iterations'
        rows=q[block]
        t=q['test']if key=='exchange'else q['selected_test']
        used=sum(r[item]for r in rows)
        require(all(r[item]==q['inner']for r in rows),'earlier inner budgets')
        return dict(cap=q['inner'],stages=len(rows),completed=used,unit='inner_iterations',
            phase_trials=sum(v['calls']for v in rows),accepted='',stop='all_inner_caps',
            earlier_gradient=t['gradient'],earlier_objective='log_ratio'if key=='exchange'else 'ratio')
    result=dict(cap=q['cap'],stages=1,phase_trials=q.get('calls',''),accepted=q.get('accepted',''),
                stop=q.get('reason',''),earlier_gradient='',earlier_objective='')
    if 'history'in q:
        rows=q['history']
        n=sum(v['accepted']for v in rows)
        result.update(stages=len(rows),completed=n,unit='smooth_phase_moves',
                      accepted=n,phase_trials=sum(v['trials']for v in rows),stop=rows[-1]['reason'])
    elif 'active_iterations'in q:
        rows=q['active_iterations']
        result.update(completed=rows[-1]['iteration'],unit='active_updates',
                      accepted=sum(t.get('action')=='newton'for t in rows))
    else:
        n=q['accepted']+q['resets']+q.get('exchanges',0)+q.get('rejected',0)
        result.update(completed=q.get('iterations',n),unit='working_set_iterations')
    require(result['completed']<=result['cap']*result['stages'] and result['stop'],
            'solver budget and endpoint')
    return result


def totals(records,data):
    selected=chosen(data)
    rows=[]
    for key,v in data.items():
        q=records[key]
        baseline=data[base(key)]
        c=v['certificate']or {}
        f=q.get('test',{}).get('floor',{})
        model=q.get('final',{}).get('hard_db')
        if 'active_iterations'in q:model=q['active_iterations'][-1]['score']
        miss=max(0.,model-v['upper_db'])if q.get('mode')=='sector'else ''
        delta=(v['upper_db']-v['lower_db'])*np.log(10.)/10. if q.get('mode')=='sector'else 0.
        raw_delta=10.**(v['lower_db']/10.)*np.expm1(delta)
        rows.append(dict(design=key,schedule=base(key),selected=int(key in selected),grid_db=v['grid_db'],dense_db=v['dense_db'],
            lower_db=v['lower_db'],upper_db=v['upper_db'],
            sector_gain_lower_db=v['lower_db']-baseline['upper_db']if key!=base(key)else 0.,
            sector_gain_upper_db=v['upper_db']-baseline['lower_db']if key!=base(key)else 0.,
            weakest_power=v['service']['minimum_power'],
            weakest_power_target=int(np.argmin(v['service']['power'])),
            weakest_sinr_target=int(np.argmin(v['service']['sinr'])),
            archive_sinr_target=int(np.argmin(v['service']['archive_sinr'])),
            least_retained_fraction=float(min(np.array(v['service']['power'])/baseline['service']['power'])),
            search_estimate_db=model if model is not None else '',miss_lower_db=miss,
            weakest_sinr_db=v['service']['minimum_sinr_db'],
            archive_min_sinr_db=v['service']['archive_minimum_sinr_db'],
            mode=q.get('mode','control'),protected=int(bool(f)),
            at_floor=sum(abs(h)<1.e-7 for h in f.get('log_surplus',[])),
            positive_power_weights=sum(b>1.e-10 for b in f.get('multipliers',[])),
            **accounting(key,q),
            traced=q.get('exchanges',''),revisions=len(q.get('adjustments',[])),
            broad_searches=q.get('broad_searches',''),rejected=q.get('rejected',''),
            checkpoint=q.get('chosen',''),
            pivots=q.get('pivots',''),
            coarse_fallbacks=q.get('edge_fallback',''),extra_starts=q.get('extra_starts',''),
            reduced_dimension=q.get('critical',{}).get('dimension',''),
            least_cost_curvature=q.get('critical',{}).get('smallest',''),
            reduced_negative=q.get('critical',{}).get('negative',''),
            angular_gradient=q.get('test',{}).get('maximum_angular_error',''),
            active=c.get('active',''),gradient=c.get('gradient',''),slack=c.get('slack',''),
            finite_error=c.get('difference',''),
            standard_linear_slack=v.get('standard',{}).get('certificate',{}).get('linear_slack',''),
            conservative_log_slack=v.get('upper_log_slack',''),
            conservative_linear_slack=v.get('upper_linear_slack',''),
            slack_lower=c['slack']-delta if c else '',
            linear_slack_lower=c['linear_slack']-raw_delta if c else '',
            log_pass=c.get('log_pass',''),linear_gradient=c.get('linear_gradient',''),
            linear_slack=c.get('linear_slack',''),linear_pass=c.get('linear_pass',''),
            boxes=v['box_budget']))
    return rows


def encode(x):
    return json.dumps(x,allow_nan=False,separators=(',',':'))+'\n'


def tabulate(rows):
    f=io.StringIO()
    writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k:format(v,'.14g')if isinstance(v,float)else v for k,v in row.items()})
    return f.getvalue()


def scan_contrast(records,data):
    """Attribute a change to retuning the finite scan at fixed power floors."""
    names=[k for k in data if k.startswith('mesh851_')]
    if not names:return []
    best=max(data[k]['grid_db']for k in names)
    close=[k for k in names if data[k]['grid_db']>=best-1.e-8]
    key=min(close,key=lambda k:data[k]['certificate']['gradient'])
    ref='floor851_fixed'
    q,z=records[key],records[ref]
    require(q['point']['slots']==z['point']['slots'] and
            q['test']['floor']['minimum']==z['test']['floor']['minimum'] and
            records['mesh851_warm']['warm']=='floor851-fixed.json' and
            abs(records['mesh851_warm']['initial']-data[ref]['grid_db'])<1.e-7,
            'same starting design, displacements and all nine constraints')
    def compare(label,k,r,s,az='',polar='',slot=''):
        return dict(reference=ref,trial=key,scope=label,target=k,azimuth=az,polar=polar,slot=slot,
            initial_grid_db=r['grid_db'],initial_dense_db=r['dense_db'],
            initial_lower_db=r['lower_db'],initial_upper_db=r['upper_db'],
            final_grid_db=s['grid_db'],final_dense_db=s['dense_db'],
            final_lower_db=s['lower_db'],final_upper_db=s['upper_db'],
            grid_change_db=s['grid_db']-r['grid_db'],dense_change_db=s['dense_db']-r['dense_db'],
            sector_change_lower_db=s['lower_db']-r['upper_db'],
            sector_change_upper_db=s['upper_db']-r['lower_db'])
    result=[compare('weakest','',data[ref],data[key])]
    for k,(a,p) in enumerate(DIRECTIONS):
        def snapshot(name):
            v=records[name]
            return dict(grid_db=float(10.*np.log10(v['point']['ratio'][k])),
                        dense_db=float(10.*np.log10(v['dense']['ratio'][k])),
                        **data[name]['peaks'][k])
        result.append(compare('target',k,snapshot(ref),snapshot(key),a,p,q['point']['slots'][k]))
    return result


def tables(records,data):
    tables={'targets.csv':tabulate(target_table(records,data)),
            'summary.csv':tabulate(totals(records,data))}
    mesh=scan_contrast(records,data)
    if mesh:tables['mesh-contrast.csv']=tabulate(mesh)
    return tables


def create(cached=None):
    records=sources()
    data=rebuild(records,cached=cached)
    controls={k:v for k,v in data.items()if k in ORIGINS}
    trials={k:v for k,v in data.items()if k not in ORIGINS}
    return {'controls.json':encode(controls),'enclosures.json':encode(trials),**tables(records,data)}


def compare(a,b):
    if isinstance(a,dict):
        require(type(a)==type(b) and set(a)==set(b),'field coverage')
        for key in a:compare(a[key],b[key])
    elif isinstance(a,list):
        require(len(a)==len(b),'list length')
        for x,y in zip(a,b,strict=True):compare(x,y)
    elif isinstance(a,float):require(abs(a-b)<2.e-7,'physical value')
    else:require(a==b,'exact metadata')


def verify(folder=ROOT,deep=False):
    records=sources()
    controls=read(folder/'controls.json')
    require(set(controls)==set(ORIGINS),'baseline set')
    data={**controls,**read(folder/'enclosures.json')}
    require(set(data)==set(records),'archive coverage')
    compare(data,rebuild(records,cached=data))
    for name,text in tables(records,data).items():
        # The last few decimals of log10 can vary across math libraries.
        f=io.StringIO((folder/name).read_text(encoding='utf8'))
        for left,right in zip(csv.DictReader(f),csv.DictReader(io.StringIO(text)),strict=True):
            require(set(left)==set(right),'CSV fields')
            for k in left:
                if left[k]!=right[k]:
                    require(np.isclose(float(left[k]),float(right[k]),rtol=1.e-11,atol=2.e-11),
                            'CSV physical value')
    if deep:
        for key,z in rebuild(records).items():
            for u,v in zip(z['peaks'],data[key]['peaks'],strict=True):
                require(u['lower_db']<=v['upper_db']+1.e-8 and v['lower_db']<=u['upper_db']+1.e-8,
                        'overlapping angular enclosures')
    return dict(designs=len(records),targets=9*len(records),deep=deep,
                log_pass=[k for k,v in data.items()if (v['certificate']or {}).get('log_pass')],
                linear_pass=[k for k,v in data.items()if (v['certificate']or {}).get('linear_pass')],
                active=sum((v['certificate']or {}).get('active',0)for v in data.values()),
                boxes=sum(v['box_budget']+v.get('standard',{}).get('box_budget',0)for v in data.values()))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--deep',action='store_true',help='repeat continuous branch and bound')
    group.add_argument('--output',type=Path,help='new directory for fresh enclosures and tables')
    a=parser.parse_args()
    if a.output:
        files=create()
        a.output.mkdir(parents=True,exist_ok=False)
        for name,body in files.items():
            (a.output/name).write_bytes(body.encode())
        from local_gain import build
        for name,body in build(a.output).items():(a.output/name).write_bytes(body.encode())
    print(verify(a.output or ROOT,a.deep))
