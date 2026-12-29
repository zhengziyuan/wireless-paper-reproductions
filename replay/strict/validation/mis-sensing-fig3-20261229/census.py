"""Reclassify MIS sensing Figure 3 starts without rerunning an optimizer.

This reads a lossless decimal projection of the saved independent residuals
and stop counts. KKT uses a strict stationarity comparison. Primal, dual,
complementarity, phase modulus and simplex storage use inclusive bounds.
Original combined flags are never inferred from the final KKT alone.
"""
import csv
import json
import math
from collections import Counter
from pathlib import Path
from statistics import fmean, median
import sys

HERE = Path(__file__).resolve().parent
LANGUAGES = ('python','matlab')
HEADER = ('start','combined','inner_stops','cap_exits','stationarity','epsilon','primal','dual',
          'complementarity','feasibility_tol','phase_error','simplex_error','kkt','eta','relaxed','binary')
INTEGER = {0,1,2,3,12}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def check(row):
    require(len(row)==len(HEADER) and all(math.isfinite(q) for q in row), 'invalid row')
    i,passed,steps,caps,stat,eps,pr,du,comp,tol,phase,simplex,kkt,eta,relaxed,binary = row
    require(all(type(row[j]) is int for j in INTEGER) and passed in (0,1) and kkt in (0,1)
            and 1<=i<=6000 and 0<=caps<=steps<=30 and steps>0, 'domain')
    require(0 < eps and tol == 1e-6 and min(stat,pr,du,comp,phase,simplex)>=0, 'residual domain')
    storage = 32 * sys.float_info.epsilon
    tests = {'stationarity':stat<eps, 'primal':pr<=tol, 'dual':du<=tol,
             'complementarity':comp<=tol, 'phase':phase<=storage, 'simplex':simplex<=storage}
    fail = [k for k,ok in tests.items() if not ok]
    require(kkt==int(not fail), f'KKT decision changed at {i}')
    # The original convergence test uses the measured residual and counts
    # line-search failures. The name of the loop exit is a separate field.
    require(not passed or kkt, f'combined pass without final KKT at {i}')
    if passed:
        label='combined_pass'
    elif kkt:
        label='cap_with_final_kkt' if caps else 'other_gate_with_final_kkt'
    else:
        label='cap_and_final_kkt_miss' if caps else 'final_kkt_miss_without_cap'
    return label,fail


def classify(rows):
    require([r[0] for r in rows]==list(range(1,6001)), 'expected 6000 start IDs in order')
    checked = [check(r) for r in rows]
    failures = [r for r in rows if not r[1]]
    eligible = [r for r in rows if r[6]<=r[9]]
    selected = max(eligible, key=lambda r:r[13])
    eligible_combined = [r for r in eligible if r[1]]
    control = max(eligible_combined, key=lambda r:r[13])
    return dict(population=len(rows), combined_pass=sum(r[1] for r in rows),
        primal_eligible=len(eligible),
        reconstructed_selection=dict(zip(HEADER,selected)),
        best_passing_diagnostic_only=dict(zip(HEADER,control)),
        combined_failed_or_unverified=len(failures), final_kkt_pass=sum(r[12] for r in rows),
        mutually_exclusive=dict(sorted(Counter(a for a,_ in checked).items())),
        failed_kkt_criteria=dict(sorted(Counter(k for _,tests in checked for k in tests).items())),
        failed_kkt_combinations=dict(sorted(Counter('+'.join(t) for _,t in checked if t).items())),
        cap_starts=sum(r[3]>0 for r in rows), total_cap_exits=sum(r[3] for r in rows),
        cap_and_pass_ids=[r[0] for r in rows if r[1] and r[3]],
        nonpassing_with_cap=sum(r[3]>0 for r in failures),
        derived_binary_miss_ids=[r[0] for r in rows if r[13]-r[15]>r[9]],
        binary_primal_overlap=sum(r[13]-r[15]>r[9] and r[6]>r[9] for r in rows),
        nonpassing_without_cap_or_final_miss=[r[0] for r in failures if not r[3] and r[12]],
        inner_stops=sum(r[2] for r in rows),
        stop_counts=dict(sorted(Counter(str(r[2]) for r in rows).items())),
        largest_stationarity_ratio=max(r[4]/r[5] for r in rows),
        maximum_primal_residual=max(r[6] for r in rows),
        maximum_complementarity=max(r[8] for r in rows),
        mean_eta_all=fmean(r[13] for r in rows),
        mean_binary_metric_all=fmean(r[15] for r in rows),
        mean_binary_metric_combined_pass=fmean(r[15] for r in rows if r[1]),
        mean_binary_metric_failed_or_unverified=fmean(r[15] for r in failures),
        median_binary_metric_all=median(r[15] for r in rows))


def summarize(groups):
    report = {lang:classify(groups[lang]) for lang in LANGUAGES}
    a,b = (groups[lang] for lang in LANGUAGES)
    def counts(pos):
        return dict(both_true=sum(bool(x[pos]) and bool(y[pos]) for x,y in zip(a,b)),
            python_only_true=sum(bool(x[pos]) and not y[pos] for x,y in zip(a,b)),
            matlab_only_true=sum(not x[pos] and bool(y[pos]) for x,y in zip(a,b)),
            both_false=sum(not x[pos] and not y[pos] for x,y in zip(a,b)))
    report['by_start_id'] = dict(combined=counts(1),final_kkt=counts(12),
        with_cap_in_both=sum(x[3]>0 and y[3]>0 for x,y in zip(a,b)),
        mean_abs_binary_difference=fmean(abs(x[15]-y[15]) for x,y in zip(a,b)),
        max_abs_binary_difference=max(abs(x[15]-y[15]) for x,y in zip(a,b)))
    report['selected_native_3072'] = dict(zip(HEADER,b[3071]))
    require(report['matlab']['reconstructed_selection']==report['selected_native_3072']
            and not b[3071][1] and b[3071][12] and b[3071][3]==1, 'native selection or flags')
    report['paper_pass'] = False
    return report


def load(lang, folder=HERE):
    rows = []
    for first in range(1,6001,1000):
        path = folder / f'{lang}-{first:04}-{first+999:04}.csv'
        with path.open(encoding='utf8', newline='') as f:
            r = csv.reader(f)
            require(tuple(next(r))==HEADER, 'column names changed')
            current = [[int(v) if j in INTEGER else float(v) for j,v in enumerate(row)] for row in r]
        require(len(current)==1000 and current[0][0]==first, 'incomplete partition')
        rows.extend(current)
    return rows


def verify(folder=HERE):
    actual = summarize({l:load(l,folder) for l in LANGUAGES})
    expected = json.loads((folder/'summary.json').read_text(encoding='utf8'))
    def compare(v,ref):
        if isinstance(ref,dict):
            require(isinstance(v,dict) and set(v)==set(ref), 'summary fields')
            for k in ref:
                compare(v[k],ref[k])
        elif isinstance(ref,float):
            require(math.isclose(v,ref,rel_tol=1e-12,abs_tol=1e-15), 'summary number')
        else:
            require(v==ref, 'summary value')
    compare(actual,expected)
    return actual


if __name__=='__main__':
    result=verify()
    for language in LANGUAGES:
        a=result[language]
        print(language, a['combined_pass'], 'of', a['population'], 'combined passes,',
              a['final_kkt_pass'], 'final KKT passes')
        print(a['mutually_exclusive'])
    print('Matched indices', result['by_start_id']['combined'])
    print('Original flags retained. This is a stored-residual audit.')
