"""Check saved stop and feasibility data for every nonpass and every cap."""
import json
from collections import Counter
from census import HERE, LANGUAGES, load, require

HEADER = ('id','domain','primal','binary','all_inner','final_inner','outer','continuation',
          'failure_exits','convergence','prescribed_budget','last_norm','last_epsilon','last_reason')


def classify(rows, detail):
    ids = [r[0] for r in rows if not r[1] or r[3]]
    require(ids==[r[0] for r in detail],'coverage of nonpasses and cap exceptions')
    groups = Counter()
    subtests = Counter()
    outliers = {}
    for entry in detail:
        d = dict(zip(HEADER,entry,strict=True))
        i = d['id']
        row = rows[i-1]
        require(i==row[0] and type(i) is int and all(type(n) is int and n in [0,1]
                for n in entry[1:8]+entry[9:11]),'malformed flags')
        require(type(d['failure_exits']) is int and 0<=d['failure_exits']<=row[2]-row[3],'inner failures')
        require(0<=d['last_norm']<float('inf') and 0<d['last_epsilon']<float('inf')
                and d['last_reason'] in {'iteration_cap','gradient_tolerance'},'final report')
        require(d['final_inner']==(d['last_norm']<=d['last_epsilon']),'final inner decision')
        require(not d['all_inner'] or d['final_inner'],'last residual')
        require(d['last_reason']!='iteration_cap' or row[3]>0,'unrecorded cap')
        require(d['primal']==(row[6]<=row[9]) and d['binary']==(row[13]-row[15]<=row[9]),'feasibility')
        conv = (d['all_inner'] and d['outer'] and d['continuation'] and not d['failure_exits'] and row[12])
        combined = conv and d['domain'] and d['primal'] and d['binary']
        require(d['convergence']==conv and row[1]==combined,'saved outcome')
        if combined:
            label='combined_pass_with_cap'
        elif not d['all_inner']:
            label=('inner_miss_both_exit_types' if d['failure_exits'] and row[3] else
                   'inner_miss_failure_exit_only' if d['failure_exits'] else
                   'inner_miss_cap_only' if row[3] else 'inner_miss_other')
        elif not row[12]:
            label='inner_ok_final_kkt_miss'
        elif not d['binary']:
            label='converged_binary_miss'
        else:
            label='other'
        groups[label]+=1
        if d['all_inner']:
            outliers[str(i)] = label
        if not combined:
            for k in ('domain','primal','binary','all_inner','final_inner','outer','continuation',
                      'convergence','prescribed_budget'):
                subtests[k]+=int(not d[k])
            subtests['final_kkt']+=int(not row[12])
            subtests['with_failure_exit']+=int(d['failure_exits']>0)
            subtests['with_cap_exit']+=int(row[3]>0)
    return dict(rows=len(ids),disjoint=dict(groups),overlapping_misses_among_nonpasses=dict(subtests),
                exceptions_with_all_inner_satisfied=outliers)


def run(folder=HERE):
    data = json.loads((folder/'subgates.json').read_text('utf8'))
    require(data['columns']==list(HEADER),'stop columns')
    return {lang:classify(load(lang,folder),data[lang]) for lang in LANGUAGES}


if __name__=='__main__':
    result = run()
    expected = json.loads((HERE/'classes.json').read_text('utf8'))
    require(result==expected,'classified exceptions changed')
    for lang,table in result.items():
        print(lang,table['disjoint'])
