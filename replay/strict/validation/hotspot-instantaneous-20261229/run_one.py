"""Run a given zero-based numerical experiment, using the released PCG64 cursor."""
import argparse
import json
import numpy as np
from chapter_summary import HERE, load_rows, ORDER, read, need
from chapter_example import solver_imports
from archive import state_digest


def verify_starts(starts,rows,config):
    need(starts[0][0]==0,'first index')
    last=-1
    for i,state in starts:
        need(last<i<len(rows) and i-last==1,'stream order')
        if i==0:
            rng=np.random.default_rng(config['tuned_not_reported']['seed'])
            need(rng.bit_generator.state==state,'initial seed')
        else:
            need(state_digest(state)==rows[i-1]['rng']['after'],'entry cursor')
        last=i
    need(len(rows)-last==1,'last span')


def position(i,starts,rows,config):
    verify_starts(starts,rows,config)
    need(0<=i<len(rows),'realization index')
    return starts[i][1]


def compute(i,starts,rows,config):
    solver_imports()
    from check_new import verify
    from fresh import sample
    state=position(i,starts,rows,config)
    trial=dict(index=i,prior=state)
    sample(config,i,state,trial)
    out=verify(config,state,trial)
    need(out['rng']['after']==rows[i]['rng']['after'],'end cursor')
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('index',type=int,choices=range(1000),metavar='0..999')
    i=p.parse_args().index
    rows=load_rows()
    result=compute(i,read(HERE/'pcg64.json'),rows,read(HERE/'configuration.json'))
    prior=rows[i]
    print(json.dumps(dict(index=i,flags=result['flags'],stops=result['stops'],gaps=result['verified'],
          methods=ORDER,old=[r[1]for r in prior['observations']],new=[r[1]for r in result['observations']]),indent=2))
