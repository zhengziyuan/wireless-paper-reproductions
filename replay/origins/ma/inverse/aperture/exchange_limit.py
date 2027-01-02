"""What changes if we require a complete sweep without a grid move?

Reconstruct each configuration that moved in sweep six using its geometry
only. Compare the prefix with the archived run after the search. Retain
both feasible continuous designs. The larger proxy need not give the
larger physical rate, even when the discrete algorithm is stable.
"""
import argparse
import json
from pathlib import Path
from coordinate import (MA,HERE,Region,CYCLES,LEVELS,POWER,N,M,D,optimize,np,require,
                        trial_values,valid,value)
from comparison import read,table,STATIONARY


def audit(ap,b,row):
    info=row['initial']
    k=10.**(row['db']/10.)
    beta=b*POWER/((1.+k)*M)
    picked=info['selected']
    base=value(ap.responses,picked,k,beta,D)
    loss=0.
    for j in range(N):
        kept=picked[:j]+picked[j+1:]
        s=trial_values(ap.responses,kept,k,beta,D)
        ok=valid(ap.aperture,kept)
        need_best=int(np.argmax(np.where(ok,s,-np.inf)))
        trial=value(ap.responses,kept+[need_best],k,beta,D)
        loss=max(loss,trial-base)
    require(abs(base-info['history'][-1])<5.e-9,'reported discrete endpoint')
    return loss


def changes(folder=HERE,solve=True):
    bank=read(MA/'inputs/geometry.json')
    if not solve:
        states=iter(read(folder/'exchange-states.json'))
    revised=[]
    rows=[]
    for i in range(100):
        ref=read(folder/f'states/layout-{i:02d}.json')
        require(i==ref['layout']and [r['db']for r in ref['levels']]==list(LEVELS),'order')
        ap=Region(np.asarray(bank['folded'][i][:M]))
        b=np.asarray(bank['gain'][i][:M])
        for old in ref['levels']:
            origin=old['initial']
            if origin['stable']:
                continue
            require(origin['cycles']==CYCLES,'sweep cutoff')
            if solve:
                fresh=dict(layout=i,**optimize(ap,b,old['db'],cycles=64))
            else:
                fresh=next(states)
                require(fresh['layout']==i and fresh['db']==old['db'],'scope')
            trace=fresh['initial']
            prefix=trace['history'][:len(origin['history'])]
            require(np.allclose(origin['history'],prefix,rtol=0.,atol=5.e-9)
                    and trace['stable'] and CYCLES<trace['cycles']<=64,'matching prefix and stop')
            before=audit(ap,b,old)
            after=audit(ap,b,fresh)
            require(after<=1.1e-9 and fresh['margin']>=-2.e-9 and
                    fresh['residual']<=STATIONARY and
                    abs(fresh['bound']['upper']-old['bound']['upper'])<1.e-7,'refinement')
            revised.append(fresh)
            rows.append(dict(layout=i,db=old['db'],cycles=trace['cycles'],
                extra_moves=trace['moves']-origin['moves'],old_best_swap=before,
                new_best_swap=after,proxy_change=trace['history'][-1]-origin['history'][-1],
                raw_change=fresh['raw']-old['raw'],six=old['rate'],stable=fresh['rate'],
                change=fresh['rate']-old['rate'],retained=max(fresh['rate'],old['rate']),
                residual=fresh['residual']))
    require(len(rows)==27 and (solve or next(states,None)is None),'all exchange cases')
    return revised,rows


def products(folder=HERE,solve=True):
    states,rows=changes(folder,solve)
    result=dict(cases=len(rows),additional_moves=sum(z['extra_moves']for z in rows),
         with_moves=sum(z['extra_moves']>0 for z in rows),last=max(z['cycles']for z in rows),
         best=max(z['change']for z in rows),worst=min(z['change']for z in rows),
         proxy=max(z['proxy_change']for z in rows),raw_low=min(z['raw_change']for z in rows),
         wins=sum(z['change']>1.e-6 for z in rows),losses=sum(z['change']< -1.e-6 for z in rows),
         gain=sum(max(0.,z['change'])for z in rows),residual=max(z['residual']for z in rows))
    return {'exchange-states.json':states,'exchange.csv':table(rows),'exchange.json':result}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--new',type=Path,help='fresh folder that already contains states/')
    parser.add_argument('--solve',action='store_true',help='also solve when comparing to the release')
    opt=parser.parse_args()
    out=products(opt.new or HERE,opt.solve or opt.new is not None)
    for name,z in out.items():
        if opt.new:
            content=z if name.endswith('.csv')else json.dumps(z,allow_nan=False,separators=(',',':'))+'\n'
            with (opt.new/name).open('xb')as f:f.write(content.encode('utf8'))
        else:
            truth=read(HERE/name) if name.endswith('json')else (HERE/name).read_text('utf8')
            require(z==truth,name)
    print(out['exchange.json'])
