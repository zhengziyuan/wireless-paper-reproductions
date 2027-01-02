"""Integer exclusions for complete classes of six-target assignments."""
from fractions import Fraction
from functools import lru_cache

from echo_cells import np, need
from exact_geometry import D
from prices import orbits, issue, required, result, centers, priced_grid
from priced_screen import bound
from conditional import Group
from frequency import grid, prune
from star_grid import retention, blocks
from disk_step import finish
from spectral_tail import upper

PROFILE = (8, (4,5,6))
TRIAL = Fraction(1174,10)
MODES = ("planar","phase","spread")
K = 6


@lru_cache(None)
def goal(design=PROFILE):
    return min(required(design,TRIAL,mode) for mode in MODES)-1


@lru_cache(None)
def inputs(design=PROFILE, order=6):
    fields = issue(*design)[0]
    return centers(fields), priced_grid(fields,order)


def message(size):
    return dict(checked=int(size), grid=0, candidates=0, disk=0,
                factor=0, long_factor=0, missed=0)


def refine(stops, perms, raw, request, eligible=None, depth=3):
    """All missing grid points have a prior directed polynomial bound.

    Positions failing the last estimate are reported with a conservative
    residual upper bound. No phase cell is dropped on numerical grounds.
    """
    k,order=raw.shape[:2]
    unit=k*retention(k,order)
    threshold=request*unit//D
    total=order**(k-1)
    info=message(len(perms))
    info["grid"]=len(perms)*total
    if order==6:
        indices=grid()[0]
    else:
        indices=next(blocks(k,order,total))
    need(indices.shape==(total,k), "all target angles")
    if eligible is not None:
        need(eligible.shape==(len(perms),total), "phase mask")
    group=Group(raw,stops,perms)
    limit=np.full(len(perms),request,dtype=np.int64)
    stages=np.zeros((len(perms),5),np.int64)
    for first in range(0,len(perms),48):
        last=min(first+48,len(perms))
        if eligible is None:
            flat=np.arange((last-first)*total,dtype=np.int64)
        else:
            flat=np.flatnonzero(eligible[first:last])
        if not len(flat):
            continue
        ids=flat//total+first
        phases=flat%total
        info["candidates"]+=len(ids)
        stages[:,0]+=np.bincount(ids,minlength=len(perms))
        value=np.empty(len(flat),np.int64)
        for j in range(0,len(ids),768):
            use=slice(j,j+768)
            entries=group.entries(ids[use],indices[phases[use]])
            value[use]=group.cap(ids[use],entries)
        for stage,(key,n,iterations) in enumerate((("disk",256,12),
                                      ("factor",24,48),("long_factor",24,192)),1):
            if stage>depth:
                break
            hard=np.flatnonzero(value>threshold)
            info[key]+=len(hard)
            stages[:,stage]+=np.bincount(ids[hard],minlength=len(perms))
            for j in range(0,len(hard),n):
                part=hard[j:j+n]
                entries=group.entries(ids[part],indices[phases[part]])
                if stage==1:
                    result=finish(stops,group.work,entries,iterations)
                else:
                    result=upper(group.work,stops,entries,iterations)
                value[part]=np.minimum(value[part],2*result)
        missed=value>threshold
        info["missed"]+=int(missed.sum())
        stages[:,4]+=np.bincount(ids[missed],minlength=len(perms))
        np.maximum.at(limit,ids[missed],-((-value[missed]*D)//unit))
    need(int(stages[:,0].sum())==info["candidates"] and
         int(stages[:,4].sum())==info["missed"],"angles counted")
    return limit,info,stages


def front(stops,perms,design=PROFILE):
    integer,raw=inputs(design)
    limits,base,xr,xi=bound(integer[perms],stops,detail=True)
    request=goal(design)
    candidates=np.flatnonzero(limits[:,1]>request)
    report=dict(cases=len(perms),first=int(limits[:,0].max()),
                lifted=int(limits[:,1].max()),pending=len(candidates))
    keep=limits[:,1].copy()
    work=np.zeros((len(perms),5),np.int64)
    if len(candidates):
        threshold=request*(K*retention(K,6))//D
        yes=prune(base[candidates],xr[candidates],xi[candidates],threshold)
        fresh,stats,count=refine(stops,perms[candidates],raw,request,yes)
        keep[candidates]=np.minimum(fresh,keep[candidates])
        work[candidates]=count
    else:
        stats=message(0)
    report.update(refined=int(keep.max()),unresolved=int(np.sum(keep>request)),angles=stats)
    return keep,report,work


def label(stops):
    return "".join(map(str,stops))


def by_label(name):
    options=[v for v in orbits() if label(v[0])==name]
    need(len(options)==1, "known set of offsets")
    return options[0]


def representatives(name):
    """Also quotient by the stabilizer of the selected set of six offsets."""
    stops,perms,multiplicity=by_label(name)
    weights = K**np.arange(K-1,-1,-1,dtype=np.int64)
    candidates=[]
    for transpose in (False,True):
        for reverse in (False,True):
            cells=3*(stops%3)+stops//3 if transpose else stops
            if reverse:
                cells=8-cells
            ix=np.argsort(cells)
            if np.array_equal(cells[ix],stops):
                transformed=(K-1-perms if transpose else perms)[:,ix]
                candidates.append(transformed@weights)
    need(multiplicity*len(candidates)==4, "offset stabilizer")
    codes=np.min(candidates,axis=0)
    chosen=perms[(perms@weights)==codes]
    classes,counts=np.unique(codes,return_counts=True)
    need(np.array_equal(chosen@weights,classes) and counts.sum()==720,
         "closed target relabelling")
    return stops,chosen,counts*multiplicity
