"""Regenerate the 3,700 Figure 17 inputs and validate a fresh first beam step."""
import argparse
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'fixed'))
from fixed_ao import setup
from weight_inputs import bind
from checks import inputs,physical,read,need
from weighted import saved,NAMES


def check(core):
    bank=[setup(i,core)for i in range(700,800)]
    info=bind(core,read(HERE.parents[3]/'coverage/isac-plan.json'),HERE.parent,bank)
    base=saved(18)
    need([x['index']for x in base]==list(range(700,800)),'common endpoints')
    for row in base:
        for j,lane in enumerate(NAMES):
            v=physical(inputs(row['index']),row[lane],10.)
            for k,t in row['checks'][j].items():
                if k=='errors':
                    need(v[k].keys()==t.keys() and max(t.values())<=1.e-7,'metric errors')
                else:need(abs(v[k]-t)<=1.e-7*max(1.,abs(t)),'original power-bank check')
    info['shared_examples']=len(base)
    ref=read(HERE/'inputs.json')
    need(set(info)==set(ref),'bank fields')
    for k,v in info.items():
        if isinstance(v,float):
            need(0<=v<1.e-7 and 0<=ref[k]<1.e-7,'first step')
        else:need(v==ref[k],'fixed bank')
    return info


if __name__=='__main__':
    if not __debug__:raise RuntimeError('keep scientific assertions enabled')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,default=HERE.parents[4]/'strict/rotatable-isac')
    print(check(ap.parse_args().source.resolve()))
