"""Reconcile all coordinates, sums and printed positions for the scattering comparison."""
from pathlib import Path
import sys
import json
import math
from collections import Counter
import numpy as np
from alignment import COLUMNS, LANES, SCHEMES, errors, check_motion
from extract_reference import rates

HERE=Path(__file__).resolve().parent


def read(file):
    return json.loads(file.read_text(encoding='utf8'))


def close(actual,expected,tol=1e-10):
    if isinstance(expected,dict):
        assert isinstance(actual,dict) and set(actual)==set(expected)
        for k,v in expected.items():
            close(actual[k],v,tol)
    elif isinstance(expected,(list,tuple)):
        assert len(actual)==len(expected)
        for x,y in zip(actual,expected,strict=True):close(x,y,tol)
    elif isinstance(expected,float):
        assert math.isfinite(actual) and abs(actual-expected)<=tol
    else:
        assert actual==expected


def valid_key(key):
    return len(key)==64 and all(v in '0123456789abcdef'for v in key)


def curves(page,charts):
    f=page['source']
    d=page['kappa_db']
    n=page['N']
    first=page['begin']
    assert f in (14,16) and n==(6 if f==16 else 8)
    assert d in (5,10,15) and first==100*(d//5-1) and page['end']==first+100
    rows=page['rows']
    assert [z['index'] for z in rows]==list(range(first,first+100))
    assert len({z['pair_sha256']for z in rows})==len({z['job_sha256']for z in rows})==100
    assert set(page['average'])==set(LANES) and set(page['gaps'])==set(COLUMNS)
    for r in rows:
        assert all(valid_key(z)for z in [r['pair_sha256'],r['job_sha256'],*r['designs_sha256']])
        assert len(r['designs_sha256'])==len(r['motion'])==2
        assert 0<=r['native_covariance_error']<1e-11 and r['lambda_min']>0 and 0<=r['saved']<1e-8
        assert set(r['equivalence'])==set(COLUMNS)
        assert all(0<=v<1e-8 for v in r['equivalence'].values())
        s=np.array(r['sample_max']);m=np.array(r['mean_max'])
        assert s.shape==m.shape==(2,2)and np.all(m>=0)and np.all(m<=s+1.e-10)
    stats={}
    for lane,lang in enumerate(LANES):
        mean=page['average'][lang]
        assert set(mean)==set(COLUMNS)
        stats[lang]={}
        for mode in SCHEMES:
            moves=[r['motion'][lane][mode]for r in rows]
            for v in moves:check_motion(v,n)
            meta=np.array([v['sweeps']for v in moves])
            assert meta.min()>=1 and meta.max()<=10000
            count=(np.arange(601)<meta[:,None]+1).sum(axis=0)
            info=dict(sweeps=int(meta.sum()),longest=int(max(meta)),shortest=int(min(meta)),
                      coordinate_changes=int(meta.sum())*n,states=int(meta.sum())+100,
                      at_step_600=int(count[-1]),traces={})
            for key in COLUMNS:
                if not key.startswith(mode):continue
                t=mean[key]
                y,se=np.asarray(t['mean']),np.asarray(t['se'])
                assert y.shape==se.shape==(601,) and np.isfinite(y).all() and np.isfinite(se).all()
                assert y.min()>0 and se.min()>=0 and np.array_equal(count,t['observed'])
                a,b=map(np.asarray,(t['initial_by_geometry'],t['final_by_geometry']))
                assert a.shape==b.shape==(100,)and min(a)>0 and min(b)>0
                assert abs(a.mean()-y[0])<1.e-10 and abs(a.std(ddof=1)/10-se[0])<1.e-10
                if max(meta)<=600:
                    assert abs(b.mean()-y[-1])<1.e-10 and abs(b.std(ddof=1)/10-se[-1])<1.e-10
                report=dict(initial=float(y[0]),at_600=float(y[-1]),terminal=float(b.mean()))
                trace=key.split('_',1)[1]
                if trace=='moments':
                    assert 'comparison'not in t
                else:
                    ends=np.array([v['terminal'][int(trace=='corr')]for v in moves])
                    assert np.max(abs(b-ends))<1e-8
                    ref=rates(charts,f-int(mode=='MRT'))[str(d)+'dB_'+trace]
                    comp=errors(y,ref,count)
                    close(comp,t['comparison'])
                    report['alignment']=comp
                info['traces'][trace]=report
            stats[lang][mode]=info
    for key,g in page['gaps'].items():
        u,v=[np.asarray(page['average'][l][key]['mean'])for l in LANES]
        assert 0<=g['index']<100 and 0<=g['state']<=10000
        close(abs(g['signed_at_peak']),g['maximum'])
        assert 0<=g['cross_mean']<=g['maximum']+1e-10
        assert abs(u-v).max()<=g['cross_mean']+1e-10
    return dict(base=f,kappa_db=d,lanes=stats,
                max_root=max(r['native_covariance_error']for r in rows),
                min_eig=min(r['lambda_min']for r in rows),
                max_same_state=max(max(r['equivalence'].values())for r in rows),
                max_recorded=max(r['saved']for r in rows),
                terminal_by_draw=float(np.max([r['sample_max']for r in rows])),
                terminal_by_mean=float(np.max([r['mean_max']for r in rows])),
                max_design_gap=max(g['maximum']for g in page['gaps'].values()),
                max_design_mean_gap=max(g['cross_mean'] for g in page['gaps'].values()))


def pages(f,folder=None):
    if folder is None:folder=HERE/f'pair{f}'
    result=[]
    for d in (5,10,15):
        q=read(folder/f'curves-{d}.json')
        q['rows']=read(folder/f'checks-{d}.json')
        assert q['kappa_db']==d and q['source']==f
        result.append(q)
    return result



def contrasts(blocks,charts):
    """Correlated minus independent, always on the same accepted geometry."""
    f=blocks[0]['source']
    rows=[]
    for mode in SCHEMES:
        n=f-int(mode=='MRT')
        lines=rates(charts,n)
        for page in blocks:
            db=page['kappa_db']
            pair=[np.asarray(lines[f'{db}dB_'+key]) for key in ('iid','corr')]
            ref=pair[1]-pair[0]
            assert ref.shape==(600,) and np.isfinite(ref).all()
            item=dict(figure=n,db=db,source_largest=float(abs(ref).max()),
                      source_final=float(ref[-1]),lanes={})
            for lane in LANES:
                t=page['average'][lane]
                u,v=[t[mode+'_'+x] for x in ('iid','corr')]
                mean=np.subtract(v['mean'],u['mean'])
                a=np.subtract(v['final_by_geometry'],u['final_by_geometry'])
                b=np.subtract(v['initial_by_geometry'],u['initial_by_geometry'])
                assert a.shape==b.shape==(100,) and abs(mean[0]-b.mean())<1.e-10
                assert np.array_equal(u['observed'],v['observed'])
                assert abs(a.mean()-(np.mean(v['final_by_geometry'])-np.mean(u['final_by_geometry'])))<1.e-10
                item['lanes'][lane]=dict(initial=float(b.mean()),sweep_600=float(mean[-1]),
                    largest_sweep_1_600=float(abs(mean[1:]).max()),terminal=float(a.mean()),
                    paired_se=float(a.std(ddof=1)/10),positive=int((a>0).sum()),
                    negative=int((a<0).sum()),extremes=[float(a.min()),float(a.max())])
            rows.append(item)
    return rows


def summarize(blocks,charts):
    f=blocks[0]['source']
    assert [q['source']for q in blocks]==[f]*3
    assert [q['kappa_db']for q in blocks]==[5,10,15]
    observations=[curves(q,charts)for q in blocks]
    results={}
    for l in LANES:
        results[l]={}
        for mode in SCHEMES:
            s=[v['lanes'][l][mode]for v in observations]
            means=[t['traces']for t in s]
            conv=sum(t['states']for t in s)
            delta=[[]for _ in range(2)]
            for k,q in zip((5,10,15),means,strict=True):
                for label in ('iid','corr'):
                    for j,r in enumerate(q[label]['alignment']):
                        delta[j].append(dict(kappa_db=k,curve=label,**r))
            summary=dict(geometries=300,states=conv,coordinate_checks=sum(x['coordinate_changes']for x in s),
                    evaluations=conv*2000,maximum_sweeps=max(t['longest']for t in s),
                    observed_at_600=sum(t['at_step_600']for t in s),
                    worst=[max(v,key=lambda z:z['maximum'])for v in delta],
                    all_observed=[sum(z['all_observed']for z in v)for v in delta])
            if mode=='MRT':
                summary['terminal_moment_minus_mc']=[v['moments']['terminal']-v['corr']['terminal']for v in means]
            results[l][mode]=summary
    return dict(base=f,decisions=results,results=observations,contrasts=contrasts(blocks,charts),
                max_equivalence=max(t['max_same_state']for t in observations),
                max_cross_mean=max(t['max_design_mean_gap']for t in observations),
                max_per_channel=max(t['terminal_by_draw']for t in observations))


def compare(f):
    root=HERE/f'pair{f}'
    data=pages(f,root)
    q=summarize(data,read(HERE/'vectors.json'))
    close(q,read(root/'summary.json'))
    print(f'Figures {f-1} and {f}, same-state maximum',q['max_equivalence'])
    for l,v in q['decisions'].items():
        for mode,result in v.items():
            print(l,mode,result['states'],'positions, maximum errors for the two display conventions',
                  [r['maximum']for r in result['worst']])
    return q


if __name__=='__main__':
    if not __debug__:raise RuntimeError('run with assertions')
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('figure',type=int,choices=[14,16])
    compare(p.parse_args().figure)

