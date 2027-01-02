"""Recreate the first MR power refresh without reading the old objective."""
from pathlib import Path
import argparse
import time
import numpy as np
from transfer import bank,groups,AP,FAST,channels,FullProblem,Prices,pack,need,save
from experiment import initial
from angles import maximize,mr_objective
from stage_prices import checked
from wave_solve import SEEDS


def recover(key,cfg):
    ch,direct,start,rot=channels(cfg)
    base=direct.moments(direct.default)
    res={};log={}
    prices=Prices()
    prices.case=key
    with prices.installed():
        for name in groups(cfg):
            if name==AP:continue
            tts=name==FAST
            repairs=[];trials=[];winner=None
            off=checked(FullProblem(base,base.mr(tts)),None,repairs,-1,0)
            for i in range(SEEDS):
                v=initial(start,i)*rot
                angle,step=maximize(mr_objective(ch,off['v'],tts,1.),v)
                x=ch.moments(angle)
                sol=checked(FullProblem(x,x.mr(tts)),None,repairs,i,1)
                trials.append(dict(seed=i,value=sol['value'],upper=sol['upper'],**step))
                if winner is None or sol['value']>winner['value']:
                    winner=pack(name,sol,angle,dict(seed=i))
            res[name]=winner
            log[name]=dict(trials=trials,repairs=repairs)
    return dict(id=int(key[1:]),key=key,settings=cfg.fields(),profile='exact',stage='first',
                methods=res,history=log,prices=prices.stats())


def run(first,stop,seconds=None):
    need(0<=first<stop<=216,'settings')
    items=list(bank().items())
    tick=time.monotonic()
    for key,cfg in items[first:stop]:
        yield recover(key,cfg)
        if seconds is not None and time.monotonic()-tick>=seconds:break


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    args=parser.parse_args()
    for r in run(0,216):
        save([r],args.folder/'first/states')
        print(r['key'])
