"""Outward replay of the controls behind the archived six-target dB comparison."""
from fractions import Fraction
from pathlib import Path
import argparse
import json
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE.parent))
from prove import (ARCHIVE, ANGLES, ETA, ONE, ZERO, aperture, inner, mag2, total,
                   paths, decimal, csv_bytes, inspect, labels)
from classes import need, PROFILE, result
from exact_geometry import PI, S, Box, rat, phasor

U=10**9
DIGITS=((ONE,ZERO),(ZERO,ONE),(-ONE,ZERO),(ZERO,-ONE))


def read(name):
    return json.loads((ROOT/name).read_bytes(),parse_float=Fraction)


def log_unit(y):
    """ln on [1,2] from 44 odd powers of (y-1)/(y+1)."""
    need(S<=y.lo<=y.hi<=2*S and 9*S<4*3**89,"log series")
    z=(y-1)/(y+1)
    v=z
    square=z.square()
    out=ZERO
    for k in range(44):
        out+=v/(2*k+1)
        v=v*square
    return (2*out).pad(1)


LOG_TWO=log_unit(2*ONE)
LOG_TEN=3*LOG_TWO+log_unit(5*ONE/4)


def db(x):
    shift=x.lo.bit_length()-129
    need(shift>=0 and S==1<<128,"dB range for these controls")
    return 10*(shift*LOG_TWO + log_unit(x/(1<<shift)))/LOG_TEN


def mul(a,b):
    return inner(a,(b[0],-b[1]))


def maximum(data):
    return Box(max(x.lo for x in data),max(x.hi for x in data))


def minimum(data):
    return Box(min(x.lo for x in data),min(x.hi for x in data))


def ratios(rows,hardware):
    power=[]
    for row in rows:
        f=total(mul(x,y)for x,y in zip(row,hardware,strict=True))
        power.append(ETA*mag2(f).square())
    return [v/(1+sum(power[:i]+power[i+1:]))for i,v in enumerate(power)]


def plate(radians,plane):
    need(len(radians)==164 and all(abs(v)<1000 for v in radians),"phase map")
    out=[]
    for i,v in enumerate(radians):
        z=rat(v)/(2*PI)
        if plane and i<100:
            z+=ONE*(i//10)/3
        out.append(phasor(z))
    return out


def mobile(rows,cmd):
    table=[]
    for r0 in range(3):
        for c0 in range(3):
            hardware=cmd[:100]
            for t,theta in enumerate(cmd[100:]):
                pos=10*(r0+t//8)+(c0+t%8)
                hardware[pos]=mul(hardware[pos],theta)
            table.append(ratios(rows,hardware))
    stops=[]
    values=[]
    for i in range(6):
        scores=[row[i]for row in table]
        stops.append(max(range(9),key=lambda j:scores[j].lo))
        values.append(maximum(scores))
    return values,stops


def planar_words():
    slots={}
    for name in ("search/part-060.json","last.json"):
        for row in read(name):
            run,sign,f,j,i,b=row["key"]
            if (run,sign,f,j,b)==("archived",-1,16,5,2):
                slots[i]=row["word"]
    need(sorted(slots)==list(range(6)),"all six planar words")
    return [slots[i]for i in range(6)]


def score(rows,i,word):
    need(len(word)==100 and all(type(c)is int and 0<=c<4 for c in word),"two-bit word")
    return ratios(rows,[DIGITS[c]for c in word])[i]


def ceiling_from_record():
    data=json.loads((HERE/ARCHIVE).read_bytes())
    need([v["offsets"]for v in data]==labels(),"all canonical offsets")
    return max(inspect(v)["worst"]for v in data)


def fields(mode):
    if mode=="planar":
        return aperture(ANGLES,-1),None,None
    n={"phase":11,"spread":35}[mode]
    z=read(f"distances/field-{n}.json")
    need((z["figure"],z["point"],z["index"],z["scale"],z["mode"],z["id"])==
         (16,5,91,"archived",mode,n),"distance model")
    fresh={a["target"]:a["improved"]["word"]for a in z["electronic"] if a["bits"]==2}
    for a in read("sphere-last.json"):
        run,t,b=a["key"]
        if (run,b)==(n,2):
            fresh[t]=a["word"]
    need(sorted(fresh)==list(range(6)),"all six retuned words")
    return paths(ANGLES,mode)[0],plate(z["mobile"]["x"],False),fresh


def lower(x):
    return decimal(x.lower(U))


def upper(x):
    return decimal(x.upper(U))


def run():
    bound=ceiling_from_record()
    source=read("polish/group-6.json")
    target,=[r for r in source["results"]if (r["point"],r["index"],r["name"])==(5,91,"archived")]
    planar=plate(target["chosen"]["x"],True)
    words=planar_words()
    output=[]
    for mode in ("planar","phase","spread"):
        cells,physical,options=fields(mode)
        held_m,stops=mobile(cells,planar)
        achieved=held_m
        if physical is not None:
            achieved,stops=mobile(cells,physical)
        held_r=[score(cells,i,w)for i,w in enumerate(words)]
        best=held_r.copy()
        selected=["P"]*6
        if options is not None:
            for i in range(6):
                proposal=score(cells,i,options[i])
                if proposal.lo>held_r[i].lo:
                    best[i]=proposal
                    selected[i]="R"
        m=minimum(achieved)
        r=minimum(best)
        gamma=result(PROFILE,bound,mode)
        cap=ONE*gamma/1000
        need(m.hi<=cap.lo and r.lo>cap.hi and minimum(held_r).lo>cap.hi,
             "achieved and guaranteed separation")
        output.append(dict(model=mode,mis_lower=lower(m),mis_ceiling=decimal(gamma,3),
            ris2_lower=lower(r),linear_margin_floor=lower(r-cap),
            mis_dB_lo=lower(db(m)),mis_dB_hi=upper(db(m)),
            mis_ceiling_dB=upper(db(cap)),ris2_dB_lo=lower(db(r)),ris2_dB_hi=upper(db(r)),
            guaranteed_dB_floor=lower(db(r)-db(cap)),
            attained_dB_lo=lower(db(r)-db(m)),attained_dB_hi=upper(db(r)-db(m)),
            held_mis_dB_lo=lower(db(minimum(held_m))),held_ris2_dB_lo=lower(db(minimum(held_r))),
            offsets="".join(map(str,stops)),words="".join(selected)))
    return output


def verify(path=None):
    rows=run()
    raw=csv_bytes(rows)
    if path is None:
        need(raw==(HERE/"attained.csv").read_bytes().replace(b"\r\n",b"\n"),"attainment table")
    else:
        with path.open("xb") as handle:
            handle.write(raw)
    return rows


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write",type=Path)
    print(json.dumps(verify(cli.parse_args().write),indent=2))
