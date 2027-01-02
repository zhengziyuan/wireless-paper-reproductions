"""Compare all 72 phase-search records with an independent from-geometry run."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from search import HERE, METHODS, grid, study, need


def signature(row):
    """Canonical JSON includes every attempted step and endpoint. Exclude origin metadata."""
    content = {k:v for k,v in row.items() if k!='seeds'}
    encoded = json.dumps(content,sort_keys=True,separators=(',',':'),allow_nan=False).encode('utf8')
    return sha256(encoded).hexdigest()


def generate():
    """Start without any saved phase, solver state or reference ordinate."""
    cases = [tag for _,tag,_ in grid()]
    rows = []
    for r in study(cases,source=None):
        need(r['seeds']=='fresh','cold primary')
        pick = r['paths'][r['selected']]
        rows.append(dict(case=r['case'],method=r['method'],selected=r['selected'],
                         value=pick['end']['value'],paths=len(r['paths']),
                         probes=sum(len(p['trace']) for p in r['paths'].values()),
                         sha256=signature(r)))
    need(len(rows)==72,'complete comparison')
    return rows


def compare(rows,folder):
    """Open the other records only after the independent solve."""
    keys = {(tag,m) for _,tag,_ in grid() for m in METHODS}
    need(len(rows)==len(keys) and {(r['case'],r['method']) for r in rows}==keys,'coverage')
    mismatches = []
    worst = 0.
    for row in rows:
        name = f"{row['case']}-{row['method']}.json"
        saved = json.loads((folder/name).read_bytes())
        score = saved['paths'][saved['selected']]['end']['value']
        diff = abs(score-row['value'])
        worst = max(worst,diff)
        if row['sha256']!=signature(saved):
            mismatches.append(dict(record=name,absolute=diff))
    return dict(records=len(rows),matched=len(rows)-len(mismatches),
                largest_score_difference=worst,differences=mismatches)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--records',type=Path,default=HERE/'records')
    cli.add_argument('--quick',action='store_true',help='verify the supplied cold signatures only')
    cli.add_argument('--out',type=Path,help='new file for signatures')
    args = cli.parse_args()
    data = json.loads((HERE/'cold.json').read_bytes()) if args.quick else generate()
    if args.out:
        with args.out.open('x',encoding='utf8',newline='\n') as stream:
            json.dump(data,stream,separators=(',',':'),allow_nan=False)
            stream.write('\n')
    result = compare(data,args.records)
    print(json.dumps(result,indent=2,allow_nan=False))
    if result['differences']:
        raise SystemExit('Trajectory differences. Check scores and feasibility in judge.py.')
