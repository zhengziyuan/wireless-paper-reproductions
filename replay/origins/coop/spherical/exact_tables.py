"""Replay all finite-ray settings or rebuild the eleven physical plots."""
import argparse
import json
from pathlib import Path
from dense_links import HERE,need
from verify_exact import check_row,codes
from wave_report import series,findings,COUNTS,table,layouts,strategies
from solve_exact import search


def read_all(folder=HERE):
    return [r for group in ('multi','single')for p in sorted((folder/'states').glob(group+'-*.json'))
            for r in json.loads(p.read_bytes())]


def products(rows):
    records=[];trials=[];bank={}
    retries=power=0
    for entry,(_,i,cfg) in zip(rows,codes(),strict=True):
        val,stop=check_row(entry,cfg,i)
        records.extend(val)
        trials.extend(stop)
        bank[cfg]=entry
        for phase in entry['history'].values():
            retries+=len(phase['events'])
            power+=len(phase['power'])
    need(len(bank)==216 and len(records)==1152 and len(trials)==1656,'complete archive')
    data=series(bank)
    audit=dict(profile='finite distances at both transmitter and surface',settings=len(bank),
        endpoints=len(records),starts=len(trials),missed_starts=sum(1-z['stopped']for z in trials),
        missed_winners=sum(z['selected']*(1-z['stopped'])for z in trials),
        price_steps=power,price_retries=retries,largest_gap=max(z['gap']for z in records),
        largest_step_gap=max(z['power_gap']for z in trials),
        largest_error=max(z['largest_error']for z in records),
        rows=len(data),figure_counts=list(COUNTS),**findings(bank,data))
    files={'checks.csv':table(records),'starts.csv':table(trials),'curves.csv':table(data),
           'audit.json':json.dumps(audit,indent=2,allow_nan=False)+'\n'}
    for f in range(2,13):
        page=(strategies if f<11 else layouts)(f,[t for t in data if t['figure']==f])
        need(page.count('SIGNED DIRECTIONS')==1,'stamp')
        page=page.replace('50 W per satellite','50 W cap per satellite')
        page=page.replace('48 transmit elements and 150 W total','48 transmit elements and 150 W total budget')
        files[f'figure-{f:02d}.svg']=page.replace('SIGNED DIRECTIONS','ALL PATHS · FINITE PHASE')
    return files


def write(files,destination):
    destination.mkdir(exist_ok=True,parents=True)
    for name,body in files.items():
        with (destination/name).open('xb')as stream:stream.write(body.encode('utf8'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--from-states',type=Path)
    mode.add_argument('--solve',type=Path)
    a=p.parse_args()
    if a.solve:
        a.solve.mkdir(parents=True)
        files=products(search(0,216))
        write(files,a.solve)
    elif a.from_states:
        files=products(read_all(a.from_states))
        write(files,a.from_states)
    else:
        files=products(read_all())
        for name,body in files.items():
            # The diagnostic JSON and CSV include ill-conditioned floating-point
            # differences of two evaluators. Compare the physical chart values
            # and verify all price and residual tolerances afresh.
            if name.endswith('.svg')or name=='curves.csv':
                need((HERE/name).read_text(encoding='utf8')==body,'chart '+name)
        original=json.loads((HERE/'audit.json').read_bytes())
        current=json.loads(files['audit.json'])
        for k in current:
            if k!='largest_error':need(current[k]==original[k],k)
    print('Checked 216 settings, 1152 endpoints and 1656 phase starts.')
