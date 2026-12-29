"""Pointwise, unfitted Figure 10 comparisons. No optimizer imports or reference feedback."""
import argparse
import csv
from io import StringIO
import json
import math
from pathlib import Path
from statistics import fmean,stdev

from verify_grid import HERE,LANGS,SCHEMES,read,require,check_close

SINGLE = HERE.parent/'hotspot-fig10-case13-20261229'
METRICS = ('rate','sample_mean','empirical_ratio')


def read_point(i):
    """Normalize the original one-HU evidence without counting it a second time."""
    u=(i-1)%6+1
    if i==13:
        v=read(SINGLE/'independent-check.json')
        require(v['replay_checks_pass'] and not v['paper_pass'] and v['monte_carlo_values']==6000,'case 13')
        replay={}
        for lang in LANGS:
            starts=[s for s in v['starts'] if s['language']==lang]
            replay[lang]=dict(starts=len(starts),passed=len(starts),warnings=sum(len(r['optimal_inaccurate_steps']) for r in starts),
                qt_steps=sum(r['qt_steps'] for r in starts),phase_endpoints=sum(len(r['phase']) for r in starts),
                designs={k:dict(r,rate=r['moment_rate'],count=r['draws']) for k,r in v['summary'][lang].items()})
        samples={l:read(SINGLE/l/'monte_carlo.json') for l in LANGS}
        cross=read(SINGLE/'matlab-mc-replay.json')['python_samples_max_abs']
        extra=dict(max_power=max(t['max_tx_power'] for t in v['starts']),
            min_margin=min(t['min_nhu_slack'] for t in v['starts']),
            phase_iterations=v['phase_iterations'],python_jobs=23,matlab_mc_max_abs=cross)
    else:
        p=HERE/f'case-{i:02d}'
        s=read(p/'summary.json')
        require(s['index']==i and s['mc_count']==1000 and s['ground_db']==0 and s['nhu_db']==3
                and s['reference_used'] is False and s['paper_pass'] is False,'journal settings')
        replay=s['replay']
        raw=s['raw_checks']
        samples={l:read(p/f'{l}-samples.json') for l in LANGS}
        count=sum(r['it'] for l in LANGS for z in read(p/f'{l}.json')['records'] for r in z.get('stops',[])[:-1])
        extra=dict(max_power=raw['maximum_power'],min_margin=raw['minimum_margin'],
            phase_iterations=count,python_jobs=s['worker_stages'],matlab_mc_max_abs=s['matlab_mc_max_abs'])
        for key,col in [('all_starts','starts'),('total_qt','qt_steps'),('phases','phase_endpoints'),('warnings','warnings')]:
            require(raw[key]==sum(t[col] for t in replay.values()),'raw summary count '+key)
    for l in LANGS:
        require(replay[l]['starts']==3*(u+1) and set(replay[l]['designs'])==set(SCHEMES),'complete design coverage')
        for n,t in replay[l]['designs'].items():
            d=samples[l][n]
            require(t['selected_id']==d['selected_id'] and 0<=d['selected_id']<=u
                    and t['count']==len(d['samples'])==1000,'selection or count')
            check_close([t[m] for m in (*METRICS,'se')],[d[m] for m in (*METRICS,'se')],'record',1e-9,1e-10)
            check_close([fmean(d['samples']),stdev(d['samples'])/math.sqrt(1000)],
                        [t['sample_mean'],t['se']],'draws',1e-9,1e-10)
    return replay,samples,extra


def summarize(db):
    require(db in (0,10,20),'satellite factor')
    reference=read(HERE/'ieee-fig10-readings.json')
    require(len(reference['rows'])==54 and not reference['input_to_optimization'],'unfitted grid')
    refs={(r['satellite_db'],r['U'],r['scheme']):r for r in reference['rows']}
    require(len(refs)==54,'duplicate figure reading')
    rows,stats,extra=[],[],[]
    totals=('starts','passed','warnings','qt_steps','phase_endpoints')
    for u in range(1,7):
        i=6*(db//10)+u
        values,samples,more=read_point(i)
        stats.append(values)
        extra.append(more)
        for n in SCHEMES:
            ref=refs[db,u,n]
            y=ref['reference_rate']
            e=ref['reading_allowance']
            require(2<=y<=14 and 0<e<0.2,'digitized ordinate')
            row=dict(case=i,U=u,K=16-u,satellite_db=db,scheme=n,reading=y,allowance=e,source=ref['source'])
            for l in LANGS:
                d=values[l]['designs'][n]
                row[l+'_start']=d['selected_id']
                for measure in METRICS:
                    row[l+'_'+measure]=d[measure]
                    row[l+'_'+measure+'_minus_reading']=d[measure]-y
                row[l+'_se']=d['se']
            paired=[a-b for a,b in zip(samples['matlab'][n]['samples'],samples['python'][n]['samples'],strict=True)]
            row['paired_matlab_minus_python']=fmean(paired)
            row['paired_se']=stdev(paired)/math.sqrt(len(paired))
            rows.append(row)
    out=dict(satellite_db=db,coordinates=6,comparisons=len(rows),
        draws_per_design=1000,scalar_rates=len(rows)*2*1000,
        maximum_power=max(r['max_power'] for r in extra),minimum_nhu_margin=min(r['min_margin'] for r in extra),
        max_same_design_mc_error=max(r['matlab_mc_max_abs'] for r in extra),
        phase_iterations=sum(r['phase_iterations'] for r in extra),
        bounded_python_jobs=sum(r['python_jobs'] for r in extra),
        selected_start_disagreements=sum(r['python_start']!=r['matlab_start'] for r in rows),
        max_language_gap={m:max(abs(r['python_'+m]-r['matlab_'+m]) for r in rows) for m in METRICS},
        author_geometry_verified=False,reference_equivalence_verified=False,paper_pass=False)
    for l in LANGS:
        summary={k:sum(t[l][k] for t in stats) for k in totals}
        require(summary['starts']==81,'budget')
        for m in METRICS:
            key=l+'_'+m+'_minus_reading'
            delta=[r[key] for r in rows]
            worst=max(rows,key=lambda r:abs(r[key]))
            summary[m]=dict(within=sum(abs(r[key])<=r['allowance'] for r in rows),
                mae=fmean(abs(a) for a in delta),rmse=math.sqrt(fmean(a*a for a in delta)),
                mean_signed=fmean(delta),max_abs=abs(worst[key]),worst_U=worst['U'],worst_scheme=worst['scheme'])
        out[l]=summary
    return out,rows


def csv_bytes(rows):
    stream=StringIO()
    w=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue().encode('ascii')


def match(value,ref):
    if type(ref)==dict:
        require(type(value)==dict and set(value)==set(ref),'fields')
        for k in ref:
            match(value[k],ref[k])
    elif type(ref)==float:
        require(math.isclose(value,ref,rel_tol=1e-10,abs_tol=1e-12),'statistic')
    else:
        require(value==ref,'identity or count')


def verify(db):
    summary,rows=summarize(db)
    match(summary,read(HERE/f'report-{db:02d}dB.json'))
    with (HERE/f'curves-{db:02d}dB.csv').open(encoding='ascii',newline='') as f:
        for obs,expected in zip(csv.DictReader(f),rows,strict=True):
            match({k:type(expected[k])(v) for k,v in obs.items()},expected)
    print(db,'dB,',summary['comparisons'],'designs,',summary['scalar_rates'],'rates,',
          summary['python']['sample_mean']['within'],'Python and',
          summary['matlab']['sample_mean']['within'],'MATLAB means within reading allowance')
    return summary,rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--db',type=int,choices=[0,10,20],nargs='+',default=[20,10,0])
    for factor in parser.parse_args().db:
        verify(factor)
