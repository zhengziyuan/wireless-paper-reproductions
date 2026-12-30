"""Build one complete receiver job and the native shortlist from the frozen model."""
import argparse
from pathlib import Path
import json
from grid_data import replay, waveforms, replay_case, MODES, require
from physics import generated
from orbits import library,shortlist,merge,choose
from models import encode,decode,digest,operands,fresh,close


def receiver_job(n,d,g):
    require(n in (4,6) and 3<=d<=(18 if n==4 else 12) and 0<=g<100,'case')
    m=n-1
    r,t,p,z,_=generated(n,m,g)
    geometry=dict(distances_m=r.tolist(),elevation=t.tolist(),azimuth=p.tolist())
    return dict(figure=17+n//2,N=n,M=m,point=d,realization=g,brute_force_D=d,
                region_lower=[-1.6,-1.6],region_upper=[1.6,1.6 if n==4 else 2.4],
                kappa=100.,power=1.,A=2.,geometry=geometry,nlos_re=z.real.tolist(),nlos_im=z.imag.tolist())


def export_case(row,models,fn,wire=None):
    n,d,g=[row[k]for k in ('N','D','g')]
    replay_case(row,models)
    if wire is None:wire=encode(models[1])
    native=decode(wire,n,d)
    same=digest(wire)==digest(encode(models[1]))
    close(native,fresh(n,d,g))
    report=merge(shortlist([native],n,d,fn)[0],n,d)
    score=operands(native,n,d)
    items={}
    for mode in MODES:
        t=choose(report,mode,score)
        if same:
            require(all(t[k]==row['matlab'][mode][k]for k in ('indices','ties','total')),'frozen winners')
        t['sets']=[list(ix)for ix,v in report[mode]['entries']]
        items[mode]=t
    return dict(job=receiver_job(n,d,g),short=items,digest=digest(wire),same_operands=same)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('N',type=int,choices=(4,6))
    p.add_argument('D',type=int)
    p.add_argument('geometry',type=int)
    p.add_argument('output',type=Path)
    p.add_argument('--library',type=Path,required=True)
    p.add_argument('--wire',type=Path,help='optional hex from grid_model on a different MATLAB build')
    opt=p.parse_args()
    n=opt.N
    rows,q=replay(n)
    require(opt.D in q['axes'] and 0<=opt.geometry<100,'point')
    i=100*(opt.D-3)+opt.geometry
    data=export_case(rows[i],waveforms(n,i,rows[i]),library(opt.library),
           opt.wire.read_text('ascii').strip() if opt.wire else None)
    with opt.output.open('x',encoding='utf-8')as fp:
        json.dump(data,fp,allow_nan=False,separators=(',',':'))
    print('Same native operands as released',data['same_operands'])
