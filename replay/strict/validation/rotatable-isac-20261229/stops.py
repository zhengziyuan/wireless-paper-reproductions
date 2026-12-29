"""Read and re-evaluate each recorded decision in the separate cold 045 run."""
import argparse
import csv
import gzip
import json
import math
from collections import Counter
from pathlib import Path
from fields import HERE, SCHEMES, need, load

COLS=('ordinal index iota before after w_iter w_improve w_step w_stop phase_iter phase_checked '
      'phase_final phase_stop rot_iter rot_checked rot_final rot_step rot_stop').split()
CODES={'not_applicable_no_RIS':'absent','gradient_tolerance':'phase',
       'maximum_iterations_without_criterion_stop':'cap','relative_step_tolerance':'step',
       'projected_gradient_tolerance':'rotation','relative_objective_tolerance':'objective'}


def convert(directory):
    outer=json.loads((directory/'all2005-AO-decision-contexts.json').read_text('utf-8-sig'))
    with gzip.open(directory/'all6015-stored-block-decisions.json.gz') as f:
        raw=f.read(8000000)
        need(len(raw)<8000000,'unexpected expanded size')
    blocks=json.loads(raw)
    keyed={(b['scheme'],b['outer_zero_based'],b['block']):b for b in blocks}
    need(len(keyed)==len(blocks)==6015 and set(outer)==set(SCHEMES[1:]),'control population')
    groups={}
    for code,name in enumerate(SCHEMES[1:],2):
        v=outer[name]
        need(v['iteration_budget']==500 and v['relative_tolerance']==1e-5,'outer controls')
        xs=v['utility']
        need(len(xs)==v['iterations']+1,'outer history')
        rows=[]
        for j,(a,b) in enumerate(zip(xs,xs[1:])):
            w,p,g=(keyed[name,j,k] for k in ('W','RIS','rotation'))
            need(w['saved_original_iota']==g['saved_original_iota']==p['saved_original_iota'],'scale')
            need(w['iteration_budget']==10000 and w['relative_tolerance']==1e-6 and
                 w['iterations']==w['stored_QCQP_count'],'W control')
            need(g['iteration_budget']==500 and g['relative_tolerance']==1e-8 and g['gradient_tolerance']==1e-6,'rotation')
            need(p['applicable']==(code<=4) and (not p['applicable'] or
                 (p['iteration_budget']==500 and p['gradient_tolerance']==1e-6)),'phase')
            for z in (w,p,g):
                need(z['converged']==(not z['capped_unconverged']) and
                     z['converged']==(CODES[z['termination_reason']]!='cap'),'flag')
            values=[code,j,w['saved_original_iota'],a,b,w['iterations'],w['relative_objective_improvement'],
                    w['relative_step'],CODES[w['termination_reason']],p['iterations'],
                    p.get('last_checked_normalized_gradient_norm'),p.get('final_normalized_gradient_norm'),
                    CODES[p['termination_reason']],g['iterations'],g['last_checked_projected_gradient_norm'],
                    g['final_projected_gradient_norm'],g['relative_step'],CODES[g['termination_reason']]]
            rows.append(dict(zip(COLS,values,strict=True)))
        info=check(rows,code)
        need(info['full_stop']==v['full_converged'] and info['outer_stop']==v['converged'],'terminal flags')
        groups[code]=rows
    return groups


def check(rows,code):
    need(len(rows)==(5 if code==6 else 500),'retained population')
    counts=Counter()
    final=None
    for i,row in enumerate(rows):
        d={k:v if k.endswith('_stop') else (None if v in ('',None) else float(v)) for k,v in row.items()}
        need(set(d)==set(COLS) and d['index']==i and d['ordinal']==code and d['iota']>0,'identity')
        need(final is None or d['before']==final,'AO chain')
        final=d['after']
        need(math.isfinite(final) and final>=d['before']-1e-7,'outer monotonicity')
        rel=(final-d['before'])/abs(d['before'])
        outer=rel<1e-5
        need(not outer or i==len(rows)-1,'earlier stop')
        w='objective' if d['w_improve']<1e-6 else 'step' if d['w_step']<1e-6 else 'cap'
        if code<=4:
            p='phase' if d['phase_checked']<=1e-6 else 'cap'
            counts['phase_final_above']+=int(d['phase_final']>1e-6)
        else:
            p='absent'
            need(d['phase_iter']==0 and d['phase_final'] is d['phase_checked'] is None,'no-RIS')
        if d['rot_checked']<=1e-6:
            g='rotation'
        elif d['rot_step'] is not None and d['rot_step']<=1e-8:
            g='step'
        else:
            g='cap'
        counts['rotation_final_above']+=int(d['rot_final']>1e-6)
        counts['small_step_above']+=int(g=='step' and d['rot_final']>1e-6)
        for k,reason,limit in [('w',w,10000),('phase',p,500),('rot',g,500)]:
            n=d[k+'_iter']
            need(n.is_integer() and (reason=='absent' or 0<n<=limit),'iteration')
            need(reason==d[k+'_stop'] and (reason!='cap' or n==limit),('stop',i,k))
            counts[k+'_'+reason]+=1
        counts['qcqp']+=int(d['w_iter'])
    return dict(ordinal=code,outer=len(rows),outer_stop=outer,
                full_stop=outer and not any(counts[k+'_cap'] for k in ('w','phase','rot')),counts=dict(counts))


def verify(directory=None):
    original=convert(directory) if directory is not None else None
    stats=[]
    for i in range(2,7):
        with (HERE/f'cold045-{i}.csv').open(encoding='utf8',newline='') as f:
            rows=list(csv.DictReader(f))
        if original is not None:
            for actual,want in zip(rows,original[i],strict=True):
                need(actual=={k:'' if v is None else str(v) for k,v in want.items()},'archive difference')
        stats.append(check(rows,i))
    need(stats==load('cold045.json'),'audit difference')
    return stats


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--archive',type=Path)
    stats=verify(arg.parse_args().archive)
    print('Cold 045:',sum(s['outer'] for s in stats),'outer,',
          sum(s['counts']['qcqp'] for s in stats),'stored W subproblems')
