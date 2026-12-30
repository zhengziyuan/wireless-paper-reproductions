"""One common input, Figs. 17 and 18. The output name must be unused."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from displacement import offsets,nominal,check
from estimate import estimate
from physics import generated
import users,stress


def make(n,g):
    check(n in (4,6) and 0<=g<100,'coordinates')
    d,theta,phi,z,_=generated(n,n-1,g)
    nominal_positions,_=nominal(HERE.parent,n,g)
    rows=users.cases(n)[g*50:(g+1)*50]
    saved=[[users.unpack(v,n)for v in row[3:5]]for row in rows]
    job=dict(N=n,M=n-1,power=1,kappa=100,nlos_re=z.real.tolist(),nlos_im=z.imag.tolist(),
             geometry=dict(distances_m=d.tolist(),elevation=theta.tolist(),azimuth=phi.tolist()))
    return dict(job=job,g=g,estimated=[estimate(n,g,i) for i in range(1,51)],
                positions=[[v['terminal']for v in pair]for pair in saved],
                user_means=[[v['mean']for v in pair]for pair in saved],
                nominal=nominal_positions[1].tolist(),offsets=offsets(n,g).tolist(),
                shifted_means=np.asarray(stress.cases(n)[g]['means'])[:,1].tolist())


def write(path,n,g):
    data=make(n,g)
    with Path(path).open('x',encoding='utf-8')as fp:
        json.dump(data,fp,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('N',type=int,choices=(4,6))
    parser.add_argument('geometry',type=int)
    parser.add_argument('output')
    x=parser.parse_args()
    write(x.output,x.N,x.geometry)
