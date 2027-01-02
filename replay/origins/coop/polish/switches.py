"""Check apparent support changes on finite-difference probes without changing any design."""
import json
import numpy as np

from search import (BOUNDARY, Point, Problem, channels, grid, recover, price,
                    FailedStep, maximum, need)
from face import Face


def supports(points):
    """Use each observed support and each feasible single deletion as a Newton hint."""
    seen = set()
    for where, origin in zip(('center','minus','plus'),points,strict=True):
        problem = Problem(origin.x)
        hint = origin.sol
        raw = Face(problem,hint,BOUNDARY)
        for stream in [None,*map(int,raw.stream)]:
            v = hint['v'].copy()
            if stream is not None:
                j,k = divmod(stream,origin.x.ch.u)
                v[j,k] = 0.
            # Only the scalar powers, resource support and prices from this state
            # enter the seed. The target beam is always recomputed on its own channel.
            seed = dict(hint,v=v)
            check = Face(problem,seed,BOUNDARY)
            key = tuple(check.stream),tuple(check.budget)
            if not check.adequate or key in seen:
                continue
            seen.add(key)
            info = dict(source=where, drop=stream, streams=check.stream.tolist(),
                        resources=check.budget.tolist())
            yield seed,info


def attempt(origin, seed):
    """Prioritize a short interval. Keep a log for every tried support."""
    problem = Problem(origin.x)
    try:
        candidate,n,status = Face(problem,seed,BOUNDARY).correct()
    except (np.linalg.LinAlgError,FloatingPointError):
        return None, dict(status='singular')
    note = dict(status=status, iterations=n)
    if candidate is None:
        return None,note
    result = Point(origin.x,'AP-AO',candidate)
    note.update(lower=result.g,upper=candidate['upper'],gap=candidate['gap'],mask=result.mask)
    return result,note


def rerun(center, direction, h):
    points = [center]
    for sign in (-1,1):
        angle = center.x.phase*np.exp(1j*sign*h*direction)
        points.append(price(center.x.ch,'AP-AO',angle,center.sol,True))
    notes = []
    best = None
    for seed,info in supports(points):
        record = []
        closed = []
        for p in points:
            q,note = attempt(p,seed)
            record.append(note)
            if q is not None:
                closed.append(q)
        notes.append(dict(**info,trials=record))
        if len(closed)==3:
            worst = max(abs(q.sol['gap']) for q in closed)
            if best is None or worst < best[0]:
                best = worst,len(notes)-1,closed
    original = [dict(value=p.g,upper=p.sol['upper'],gap=p.sol['gap'],mask=p.mask) for p in points]
    result = dict(original=original, attempts=notes)
    if best is not None:
        error,i,states = best
        # Two different valid brackets on the same command must overlap up to rounding.
        for q,p in zip(states,points,strict=True):
            need(max(p.g,q.g) <= min(p.sol['upper'],q.sol['upper'])+1.e-8*max(1.,p.g),
                 'conflicting power intervals')
        result.update(index=i, worst=error, states=[q.record() for q in states],
                      common=len({p.mask for p in states})==1)
    return result


def secants(points,h):
    """Central and one-sided secant brackets at fixed step size."""
    (lo,hi),(a,b),(c,d) = [(p['value'],max(p['value'],p['upper'])) for p in points]
    return dict(low=(c-b)/(2*h),high=(d-a)/(2*h),left_low=(lo-b)/h,left_high=(hi-a)/h,
                right_low=(c-hi)/h,right_high=(d-lo)/h)


def metadata(r):
    return {key:r[key] for key in ('figure','case','method','state','direction','step')}


def study(folder, probes):
    """Restrict the additional diagnostic to AP probes with a changed activity flag."""
    settings = {tag:cfg for _,tag,cfg in grid()}
    rows,records = [],[]
    for r in probes:
        if not r['mask_changed'] or not r['closed'] or r['method']!='AP-AO':
            continue
        label = r['case']
        source = json.loads((folder/f'{label}-AP-AO.json').read_bytes())
        x = channels(settings[label],'sphere')[0][0]
        if r['state']=='primary':
            p = recover(x,'AP-AO',source['paths']['own']['start'])
            v = p.grad
        else:
            p = recover(x,'AP-AO',source['paths'][source['selected']]['end'])
            v = np.asarray(source['selected_gradient'])
        if r['direction']=='dense':
            v = np.cos(.371*(np.arange(v.size).reshape(v.shape)+1))
        d = v/np.linalg.norm(v)
        predicted = float(np.sum(p.grad*d))
        need(abs(predicted-r['predicted']) < 1.e-7, 'support test direction')
        h = r['step']
        row = dict(**metadata(r),predicted=predicted,raw_low=r['low'],raw_high=r['high'],
                   candidates=0,common=None,worst=None,low=None,high=None,
                   left_low=None,left_high=None,right_low=None,right_high=None,miss=None)
        try:
            info = rerun(p,d,h)
        except FailedStep as exc:
            info = dict(failure=str(exc))
        records.append(dict(**metadata(r),**info))
        rows.append(row)
        row['candidates'] = len(info.get('attempts',[]))
        if 'states' not in info:
            continue
        row.update(common=info['common'],worst=info['worst'],**secants(info['states'],h))
        row['miss'] = max(0.,row['low']-predicted,predicted-row['high'])
    checks = [r for r in rows if r['common'] is not None]
    summary = dict(flagged=len(rows),attempted=sum(r['candidates'] for r in rows),
                   complete=len(checks),same_mask=sum(r['common'] for r in checks),
                   max_gap=max((r['worst'] for r in checks),default=None),
                   max_miss=max((r['miss'] for r in checks),default=None),
                   max_width=max((r['high']-r['low'] for r in checks),default=None),
                   max_raw_width=max((r['raw_high']-r['raw_low'] for r in rows),default=None))
    return rows,records,summary
