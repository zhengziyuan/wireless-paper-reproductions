"""Check the cold-start experiment for sensing Figures 2, 3, 5 and 6.

Without an argument, verify the public comparison records and recompute their
reference checks. With a run directory, audit its own outputs first, then
compare to the published experiment. Never feed saved solutions into a solve.
"""
import argparse
import csv
import io
import json
from pathlib import Path
import platform
import re

import numpy as np
import scipy

import curvature_delta

from batch_inputs import require
from inspect_run import CHARTS,DB,LAWS,PARTS,ROOT,SETTINGS,inputs,read,read_one
from inspect_tables import inspect_tables,hash_text

HERE = Path(__file__).resolve().parent
AUX = ('distribution.csv','distribution.svg')
KEYS = ('scope','summary','curvature')


def table(rows):
    s = io.StringIO()
    w = csv.DictWriter(s,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return s.getvalue()


def records(text):
    return list(csv.DictReader(io.StringIO(text)))


def extra(root,state):
    state['summary']['tables'],state['charts'] = inspect_tables(root,state)
    state['hashes'].update({name:hash_text(root/'allstarts'/name) for name in AUX})


def deltas(u,v,k):
    z,w = u['table'][k],v['table'][k]
    require(np.array_equal(z[:,0],w[:,0]),'trial IDs')
    def peak(a,b,scale=1.):
        return float(np.max(abs(a-b))*scale)
    def changed(a,b):
        return int(np.count_nonzero(a!=b))
    return dict(short_max_abs_db=peak(z[:,1],w[:,1],DB),
                uniform_max_abs_db=peak(z[:,2],w[:,2],DB),
                final_max_abs_db=peak(u['final'][k],v['final'][k],DB),
                uniform_gradient_max_abs=peak(z[:,10],w[:,10]),
                uniform_slack_max_abs=peak(z[:,11],w[:,11]),
                uniform_weight_max_abs=peak(z[:,22:31],w[:,22:31]),
                different_schedules=int(np.sum((z[:,13:22]!=w[:,13:22]).any(axis=1))),
                different_uniform_stops=changed(z[:,12],w[:,12]),
                different_final_stops=changed(u['passed'][k],v['passed'][k]))


def compare(fresh,reference=ROOT,settings=SETTINGS,with_mat=True):
    require(read(settings)['points'][0]==inputs()['plan']['scene'],'first sensing geometry')
    a = audit(fresh,with_mat=with_mat)
    b = audit(reference,reference=True)
    result = pair_reports(a,b)
    result['curvature'] = curvature_delta.compare(fresh,reference,result['blocks'])
    return result


def audit(root,*,reference=False,with_mat=False):
    state = read_one(root,reference=reference,with_mat=with_mat)
    extra(root,state)
    return state


def pair_reports(a,b):
    """Combine verified, separately obtained records at matching zero-based IDs."""
    counts = dict.fromkeys(PARTS,0)
    blocks = []
    for x,y in zip(a['blocks'],b['blocks'],strict=True):
        row = {k:x[k] for k in ('block','first','stop','stream')}
        require(all(y[k]==v for k,v in row.items()),'common stream and partition')
        row['fresh_exchange'] = x['state']
        for key in PARTS:
            row[key+'_new'],row[key+'_reference'] = x[key],y[key]
            counts[key] += int(x[key]==y[key])
        blocks.append(row)
    plots = [dict(file=k,new_sha256=a['charts'][k],reference_sha256=b['charts'][k]) for k in CHARTS]
    summary = dict(runtime=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
                   fresh=a['summary'],reference=b['summary'],matching_blocks=counts,
                   matched_plots=sum(p['new_sha256']==p['reference_sha256'] for p in plots),
                   extra_files={k:dict(new=v,reference=b['hashes'][k]) for k,v in a['hashes'].items()},
                   differences={k:deltas(a,b,k) for k in LAWS})
    return dict(scope=inputs(),summary=summary,blocks=table(blocks),plots=table(plots))


def exact(summary):
    return (summary['matched_plots']==23 and all(n==188 for n in summary['matching_blocks'].values())
            and all(x['new']==x['reference'] for x in summary['extra_files'].values()))


def same_solutions(summary,curvature):
    return (summary['matched_plots']==23 and curvature['identical_except_db_rounding']
            and all(n==188 for k,n in summary['matching_blocks'].items() if k!='curvature')
            and all(x['new']==x['reference'] for x in summary['extra_files'].values()))


def check_native(q,summary):
    require(q['designs']==q['trials']==12000 and q['first']==0 and q['stop']==6000,
            'MATLAB uniform coverage')
    require(len(q['max_errors'])==4 and np.all(np.asarray(q['max_errors'])>=0.) and
            max(q['max_errors'])<1.e-7,'MATLAB reconstruction')
    require(q['passed']==[summary['fresh']['by_law'][k]['uniform_passed'] for k in LAWS],
            'same uniform stop counts')


def verify(folder=HERE,reference=ROOT,settings=SETTINGS):
    """Recheck the public reference and the internal consistency of the run record."""
    require(read(settings)['points'][0]==inputs()['plan']['scene'],'geometry')
    require(read(folder/'scope.json')==inputs(),'scope')
    summary = read(folder/'summary.json')
    check_native(read(folder/'native.json'),summary)
    b = audit(reference,reference=True)
    text = (folder/'blocks.csv').read_text('utf8')
    curvature = read(folder/'curvature.json')
    curvature_delta.verify(reference,text,curvature)
    blocks = records(text)
    plots = records((folder/'plots.csv').read_text('utf8'))
    require(len(blocks)==188 and len(plots)==23,'all blocks and plots present')
    def valid(key):
        require(re.fullmatch('[0-9a-f]{64}',key) is not None,'SHA-256 digest')
    count = dict.fromkeys(PARTS,0)
    for x,y in zip(blocks,b['blocks'],strict=True):
        require(all(str(y[k])==x[k] for k in ('block','first','stop','stream')),'block stream')
        valid(x['fresh_exchange'])
        for k in PARTS:
            valid(x[k+'_new'])
            require(x[k+'_reference']==y[k],k+' reference content')
            count[k] += int(x[k+'_new']==y[k])
    require(count==summary['matching_blocks'],'block comparison counts')
    for row,name in zip(plots,CHARTS,strict=True):
        valid(row['new_sha256'])
        require(row['file']==name and row['reference_sha256']==b['charts'][name],'figure contents')
    require(sum(x['new_sha256']==x['reference_sha256'] for x in plots)==summary['matched_plots'],
            'plot comparison count')
    require(set(summary['extra_files'])==set(b['hashes']),'aggregate file coverage')
    for k,r in summary['extra_files'].items():
        valid(r['new'])
        require(r['reference']==b['hashes'][k],k+' reference aggregate')
    for name in ('fresh','reference'):
        q = summary[name]
        require(q['leaders']==376 and 0.<=q['screen_physical']<1.e-8,'leader count and raw errors')
        require(max(q['uniform_errors']+q['repair_errors'])<1.e-7,'physical records')
        for law in LAWS:
            row = q['by_law'][law]
            require(6000==row['starts']==row['uniform_passed']+row['repairs']
                    and 0<=row['uniform_passed']<=row['final_passed']<=6000,'repair counts')
            require(q['tables'][law]['map_max_abs']<1.e-7 and
                    q['tables'][law]['trajectory_max_abs']<1.e-7,'table checks')
        if name=='reference' or same_solutions(summary,curvature):
            for k in LAWS:
                for field,v in b['summary']['by_law'][k].items():
                    x = q['by_law'][k][field]
                    require(x==v if isinstance(v,int) else abs(x-v)<1.e-8,field)
    require(summary['fresh']['uniform_vectors']==12000 and
            summary['reference']['uniform_vectors']==b['summary']['uniform_vectors'],'phase coverage')
    if all(count[k]==188 for k in ('screen','uniform')) and summary['extra_files']['extra']['new']==b['hashes']['extra']:
        require(all(x==0 for d in summary['differences'].values() for x in d.values()),
                'exact tables imply zero endpoint discrepancies')
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path,nargs='?')
    p.add_argument('--examples-only',action='store_true',help='use only the JSON witnesses if --mat was omitted')
    p.add_argument('--require-exact',action='store_true',help='reject any digest difference in common records')
    p.add_argument('--require-match',action='store_true',help='allow only a rounding difference in derived dB')
    p.add_argument('--output',type=Path,help='new directory for local comparisons')
    args = p.parse_args()
    if args.directory is None:
        if args.examples_only or args.output:
            p.error('these options require a new run directory')
        report = verify()
        curvature = read(HERE/'curvature.json')
    else:
        data = compare(args.directory,with_mat=not args.examples_only)
        if args.output:
            args.output.mkdir(parents=True,exist_ok=False)
            for name,x in data.items():
                suffix = '.json' if name in KEYS else '.csv'
                contents = json.dumps(x,allow_nan=False,indent=2)+'\n' if name in KEYS else x
                with (args.output/(name+suffix)).open('xb') as f:
                    f.write(contents.encode('utf8'))
        report = data['summary']
        curvature = data['curvature']
    print(json.dumps({k:report[k] for k in ('matching_blocks','matched_plots','differences')},indent=2))
    print('All comparable records identical after normalization:',exact(report))
    print('Curvature differences:',json.dumps(curvature,indent=2))
    print('Same solutions, allowing derived dB rounding:',same_solutions(report,curvature))
    if args.require_exact:
        require(exact(report),'at least one reference digest differs')
    if args.require_match:
        require(same_solutions(report,curvature),'one or more differences beyond derived dB rounding')


if __name__=='__main__':
    main()
