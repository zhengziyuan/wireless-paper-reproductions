"""One-hotspot certificates under five fixed geometries and two surface choices."""
from pathlib import Path
import argparse,json,csv,io
import numpy as np
from envelope import (P,setup,solve,review,prices,adj,array,fields,diag_majorant,need,CASES)
from single import polish
from cuts import data
from policies import search
from progress import continue_search
from check_bounds import check,verify,slug

# (rate gap for the conditional steps, maximum number of updates)
LEVELS={0:(.00025,188),10:(4.e-6,18),20:(4.e-6,18),500:(4.e-6,18),950:(4.e-6,18)}


def package(sol,trace,opt=None):
    stages=[dict(prices=t['prices'],tests=t['tests'])for t in trace['trials']]
    return dict(design=sol,threshold=trace['threshold'],cap=trace['cap'],
                diagonal=trace['diag'],chain=stages,optimization=opt)


def direct(i):
    sol=solve(i,False)
    z,tau,C,D,A=setup(i,False)
    y,_=prices(C,fields(z,array(sol['phase']))[-1],tau)
    S,L,_=data(y,C,D,tau)
    cap,d,_=diag_majorant(A,S,L,D)
    return dict(design=sol,threshold=cap,cap=cap,diagonal=d.tolist(),
                chain=[dict(prices=y.tolist(),tests=[])],optimization=None)


def render(rows):
    f=io.StringIO()
    writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return f.getvalue()


def fresh(folder):
    folder.mkdir(parents=True)
    rows=[]
    for i in CASES:
        sol,stats=polish(solve(i,True))
        gap,n=LEVELS[i]
        if i==0:
            trace=continue_search(i,gap,n,initial=search(i,gap,steps=100))
        else:
            trace=search(i,gap,steps=n)
        for w in [direct(i),package(sol,trace,stats)]:
            row=check(w)
            path=folder/slug(i,w['design']['ris'])
            record=json.dumps(w,allow_nan=False,separators=(',',':'))+'\n'
            with path.open('xb')as f:f.write(record.encode())
            rows.append(row)
            print(path.name,row['gap'],row['price_margin'],flush=True)
    with (folder/'bounds.csv').open('xb')as f:f.write(render(rows).encode())
    return verify(folder)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',required=True,type=Path)
    fresh(cli.parse_args().output)
