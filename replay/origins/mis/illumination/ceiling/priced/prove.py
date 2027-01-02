"""Generate and check all high-interference exclusions, or one offset class."""
from pathlib import Path
import argparse
import csv
import hashlib
import io
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from classes import (np, need, D, label, orbits, representatives, front, goal,
                     inputs, PROFILE, MODES, refine, result)


from exact_geometry import ONE, ZERO, aperture, inner, mag2, total
from echo_cells import controls
from prices import ANGLES, ETA, debit
from sphere_transfer import paths

ORDERS=(8,10)
ARCHIVE="bounds.json"


def labels():
    return [label(stops) for stops,_,_ in orbits()]


def identify(perms, limits):
    pack = hashlib.sha256()
    for p,u in zip(perms.tolist(),limits.tolist(),strict=True):
        pack.update(bytes(p)+int(u).to_bytes(4,"big"))
    return pack.hexdigest()


def counts(weights):
    return [int(np.sum(weights==s)) for s in (1,2,4)]


def compute(name, orders=ORDERS):
    """No read of published numerical results. The orbit names concern offsets."""
    stops,perms,weights=representatives(name)
    caps,report,_=front(stops,perms)
    request=goal()
    rounds={}
    for order in orders:
        active=np.flatnonzero(caps>request)
        if not len(active):
            break
        raw=inputs(PROFILE,order)[1]
        bound,log,_=refine(stops,perms[active],raw,request)
        caps[active]=np.minimum(caps[active],bound)
        rounds[str(order)]=dict(report=log,unresolved=int(np.sum(caps>request)))
    return seal(name,perms,weights,caps,report,rounds)


def seal(name,perms,weights,caps,report,rounds):
    return {
        "offsets":name, "sizes":counts(weights), "first":report,
        "extra":rounds, "max":int(caps.max()), "digest":identify(perms,caps),
        "bounds":caps.tolist()
    }


def confirm(log,checked,pending,order):
    need(log["checked"]==checked and log["grid"]==checked*order**5 and
         log["grid"]>=log["candidates"]>=log["disk"]>=log["factor"]>=
         log["long_factor"]>=log["missed"]>=pending>=0 and
         (pending==0)==(log["missed"]==0), "angular accounting")
    if order!=6:
        need(log["grid"]==log["candidates"],"all additional angles")


def inspect(item):
    name=item["offsets"]
    stops,perms,weights=representatives(name)
    caps=np.array(item["bounds"],np.int64)
    need(caps.shape==(len(perms),) and int(caps.max())==item["max"] and
         caps.min()>0 and identify(perms,caps)==item["digest"],"per-schedule caps")
    q=item["first"]
    a=q["angles"]
    need(item["sizes"]==counts(weights) and q["cases"]==len(perms) and
         q["cases"]>=q["pending"]>=q["unresolved"] and
         q["first"]>=q["lifted"]>=q["refined"]>=item["max"],"branch accounting")
    confirm(a,q["pending"],q["unresolved"],6)
    pending=q["unresolved"]
    extra=0
    for order in ORDERS:
        key=str(order)
        if pending==0:
            need(key not in item["extra"], "empty refinement")
            continue
        step=item["extra"][key]
        need(step["unresolved"]<=pending,"additional refinements")
        confirm(step["report"],pending,step["unresolved"],order)
        pending=step["unresolved"]
        extra+=step["report"]["grid"]
    need(set(item["extra"])<=set(map(str,ORDERS)) and
         int(np.sum(caps>goal()))==pending, "final pending count")
    who=perms[int(np.argmax(caps))]
    return dict(offsets=name,representatives=len(perms),injections=int(weights.sum()),
                coarse=q["first"],lifted=q["lifted"],requested=goal(),
                pending=q["pending"],grid=a["grid"],conditional=a["candidates"],
                disk=a["disk"],factor=a["factor"],factor_192=a["long_factor"],
                missed=a["missed"],additional_grid=extra,worst=item["max"],
                remaining=pending,witness_targets=label(who))


def ris_floor(mode):
    """Use only the phase commands; no saved SINR or stopping history."""
    rows=aperture(ANGLES,-1) if mode=="planar" else paths(ANGLES,mode)[0]
    codes=controls("archived",16,5)
    roots=((ONE,ZERO),(ZERO,-ONE),(-ONE,ZERO),(ZERO,ONE))
    values=[]
    for i,word in enumerate(codes):
        power=[]
        for row in rows:
            f=total(inner(x,roots[q])for x,q in zip(row,word,strict=True))
            power.append(ETA*mag2(f).square())
        values.append(power[i]/(1+sum(power[:i]+power[i+1:])))
    return min(v.lower(10**9) for v in values)


def decimal(n,places=9):
    sign="-" if n<0 else ""
    a,b=divmod(abs(int(n)),10**places)
    return f"{sign}{a}.{b:0{places}d}"


def compare(mode,stages):
    first,lift,final=[result(PROFILE,u,mode) for u in stages]
    # A shared stop gives worst SINR below one.
    need(first>=lift>=final>=1000,"decreasing ceilings, each at least one")
    high=final*10**6
    low=ris_floor(mode)
    return dict(model=mode,transfer_upper=decimal(debit(PROFILE,mode).upper(10**9)),
                first_upper=decimal(first,3),lift_upper=decimal(lift,3),
                mis_upper=decimal(final,3),ris2_floor=decimal(low),
                gap_floor=decimal(low-high),ris2_above_all_mis=int(low>high))


def review(data):
    need([r["offsets"]for r in data]==labels(), "complete offset family")
    summary=[inspect(item)for item in data]
    need(sum(t["injections"] for t in summary)==60480 and
         sum(t["representatives"] for t in summary)==15144,
         "all permutations and exact symmetries")
    stages=[max(r[k]for r in summary)for k in ("coarse","lifted","worst")]
    return summary,[compare(mode,stages)for mode in MODES]


def json_bytes(data):
    return (json.dumps(data,sort_keys=True,separators=(",",":"))+"\n").encode()


def csv_bytes(rows):
    buf=io.StringIO()
    writer=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode()


def render(data):
    summary,comparison=review(data)
    payload={ARCHIVE:json_bytes(data),"coverage.csv":csv_bytes(summary),
             "limits.csv":csv_bytes(comparison)}
    keys=("representatives","injections","pending","grid","conditional",
          "disk","factor","factor_192","missed","additional_grid","remaining")
    totals={k:sum(t[k] for t in summary) for k in keys}
    return payload,dict(counts=totals,comparisons=comparison,
                        record={k:hashlib.sha256(b).hexdigest()for k,b in payload.items()})


def run(mode,folder=None):
    need(mode in ("make","check","replay") and (mode=="make")==(folder is not None),
         "only make takes a new directory")
    if mode=="make":
        folder.mkdir(parents=True)
    if mode=="check":
        data=json.loads((HERE/ARCHIVE).read_bytes())
    else:
        data=[compute(name) for name in labels()]
    files,report=render(data)
    for name,content in files.items():
        if mode=="make":
            with (folder/name).open("xb") as out:
                out.write(content)
        else:
            need(content==(HERE/name).read_bytes().replace(b"\r\n",b"\n"),name)
    if mode!="make":
        from crosscheck import exercise
        report["tests"]=exercise()
    return dict(mode=mode,**report)


def main():
    parse=argparse.ArgumentParser(description=__doc__)
    parse.add_argument("mode",choices=("check","make","replay","one","list"),
                       default="check",nargs="?")
    parse.add_argument("argument",nargs="?")
    q=parse.parse_args()
    if q.mode=="one":
        need(q.argument in labels(),"choose a six-digit set from list")
        record=compute(q.argument)
        report=dict(row=inspect(record),sha256=record["digest"])
    elif q.mode=="list":
        report=labels()
    else:
        report=run(q.mode,Path(q.argument) if q.argument else None)
    print(json.dumps(report,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
