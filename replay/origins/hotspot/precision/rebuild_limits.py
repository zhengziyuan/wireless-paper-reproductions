"""Exact decimal export of the archived binary64 endpoints in Fig. 10.

The old display table remains byte-identical to a full solver replay.
This export reads the underlying floating-point records directly and
rejects any narrowing introduced by rounding either endpoint.
"""
from decimal import Decimal
from pathlib import Path
import json
import csv
import io
import sys
import argparse

HERE=Path(__file__).resolve().parent
HOT=HERE.parent
sys.path.insert(0,str(HOT))
PROFILES=('common','requested')
METHODS=('NoRIS','TwoStage','AO')
PRECISE=('target','lower','upper')


def need(condition,*detail):
    if not condition:
        raise ValueError(detail)


def read(path):
    return json.loads(path.read_bytes())


def number(x):
    """No rounding through an intermediate character string."""
    return format(Decimal.from_float(float(x)),'f')


def check_limits(text,rows):
    rows_out=list(csv.DictReader(io.StringIO(text)))
    need(len(rows_out)==len(rows)==108,'settings')
    for result,ref in zip(rows_out,rows,strict=True):
        for key in PRECISE:
            need(Decimal(result[key])==Decimal.from_float(ref[key]),'lost endpoint',key)
        lower,upper=map(Decimal,[result['lower'],result['upper']])
        tau=Decimal(result['target'])
        need(lower<upper and (tau<=lower if ref['feasible'] else tau>upper),'admission')
        need(result['feasible']==str(ref['feasible']),'decision')


def build(root=HOT):
    """Source may be an independent run with figures/ and common-limit-*.json."""
    records=[]
    for db in [0,10,20]:
        sample=read(root/f'common-limit-{db}.json')
        need(len(sample)==6,'hotspot counts')
        for n,case in enumerate(sample,1):
            need((db,n)==(case['db'],case['U']),'ordering')
            b,=[v for v in case['bounds']if v['watts']==100.]
            need(0.<b['lower']<b['upper'] and b['upper']-b['lower']<1.e-7,'strict bracket')
            records.append([case,b])
    reference=list(csv.DictReader(io.StringIO((root/'figures/fig10.csv').read_text('utf8'))))
    stream=io.StringIO()
    out=csv.DictWriter(stream,fieldnames=list(reference[0])+['width','minimum_slack'],
                       lineterminator='\n')
    out.writeheader()
    rows=[]
    for profile in PROFILES:
        for case,b in records:
            t=case['profiles'][profile]
            for method in METHODS:
                ref=reference[len(rows)]
                need((ref['profile'],int(ref['rician_db']),int(ref['users']),ref['method'])==
                     (profile,case['db'],case['U'],method),'table key')
                values=dict(target=t['target'],lower=b['lower'],upper=b['upper'])
                need(str(t['feasible'])==ref['feasible'] and
                     all(format(x,'.11g')==ref[k]for k,x in values.items()),'display version')
                need(bool(ref['mc'])==bool(t['feasible']),'presence of communication estimate')
                rows.append(dict(values,feasible=t['feasible']))
                delta=b['upper']-b['lower']
                need(delta==b['width'] and b['minimum_slack']>=0.,'raw values')
                out.writerow(dict(ref,**{k:number(x)for k,x in values.items()},
                                  width=number(delta),minimum_slack=number(b['minimum_slack'])))
    count=sum(r['lower']==r['upper']for r in reference)
    need(len(reference)==len(rows),'display coverage')
    text=stream.getvalue()
    check_limits(text,rows)
    return text,rows,count


def revised_plot():
    # Regenerate all curves from the older protected-user records.
    # This is the distinct earlier power sweep, not the 100 W main table.
    from protected_frontier import figure,load
    generated=figure(load())
    old='A target above the full-power curve rules out simultaneous service under this moment model, even with silent hotspot beams.'
    need(generated.count(old)==1,'expected caption')
    return generated.replace(old,'Curves show lower bounds. A target above the corresponding upper bound is infeasible. The interval in between is unresolved.')


def check_rejections(text,rows):
    # Exercise the one case where display rounding hides a nonzero bracket.
    index=next(i for i,r in enumerate(rows)if format(r['lower'],'.11g')==format(r['upper'],'.11g'))
    r=rows[index]
    for key in PRECISE:
        bad=text.replace(number(r[key]),format(r[key],'.11g'),1)
        need(bad!=text,'changed field')
        try:
            check_limits(bad,rows)
        except ValueError:
            continue
        raise AssertionError('accepted rounded '+key)


def products():
    full,rows,n=build()
    need(n==6,'original six rounded rows')
    check_rejections(full,rows)
    return {'fig10.csv':full,'protection-bounds.svg':revised_plot()}


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--input',type=Path,help='fresh 100 W output folder with figures/ and common-limit files')
    cli.add_argument('--output',type=Path,help='new folder for the table, or table and historical plot')
    args=cli.parse_args()
    if args.input:
        content,rows,hidden=build(args.input)
        data={'fig10.csv':content}
        print('Matched all controls from the provided run. Display coincidences:',hidden)
    else:
        data=products()
    if args.output:
        args.output.mkdir(parents=True)
    for name,value in data.items():
        if args.output:
            with (args.output/name).open('xb')as f:
                f.write(value.encode('utf8'))
        else:
            need(value.encode('utf8')==(HERE/name).read_bytes(),name)
        print(name)
