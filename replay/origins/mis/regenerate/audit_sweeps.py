"""Compare a newly solved sweep with the distributed records for sensing 7–16.

This module is an after-the-fact check, independent of the optimizer. It
uses no plotting library and never writes to either input directory.
"""
import argparse
from pathlib import Path
from hashlib import sha256
import json
import math
from collections import Counter


HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
PROOF=HERE/'sweep-checks.json'
GROUPS={'echo':'cases-*.json','native':'cases-*.json',
        'matching':'assigned-*.json','continued':'echo-*.json',
        'curvature':'echo-*.json','power':'cases-*.json'}
LIMITS={'echo':150,'native':150,'matching':150,
        'continued':29,'curvature':15,'power':150}
OUTPUTS=('power-statistics.json','power-summary.csv','pulse-records.json',
         'ris-records.json',*(f'figures/echo-{v:02d}.{k}'
         for v in range(7,17)for k in ('csv','svg')))


def require(good,detail):
    if not good:
        raise ValueError(detail)


def fingerprint(data):
    return sha256(json.dumps(data,sort_keys=True,separators=(',',':'),
                             allow_nan=False).encode('utf8')).hexdigest()


def raw(folder,name):
    return sha256((folder/name).read_bytes()).hexdigest()


def read_rows(files,key):
    # A fresh run writes single settings or small blocks. The distributed
    # records contain the same rows in larger blocks.
    blocks=[json.loads(f.read_bytes()) for f in sorted(files,key=lambda p:p.name)]
    require(all(isinstance(block,list) for block in blocks),key)
    values=[row for block in blocks for row in block]
    require(len(values)==LIMITS[key],(key,len(values)))
    if key in ('echo','native','matching','power'):
        require(sorted(row['index']for row in values)==list(range(150)),key)
    else:
        require(len({(z['index'],z['law']) for z in values})==len(values),key)
    return values


def normalize(actual,want,idx,counts,path=()):
    """Remove no entries. Restore only known singletons omitted by jsonencode."""
    if actual==want:
        return actual
    name=path[-1]if path else ''
    if isinstance(want,list) and len(want)==1 and [actual]==want:
        possible=name=='trace' or (idx==86 and name in (
            'multipliers','directions','schedule','offset','echo','snr',
            'per_target','interference'))
        require(possible,('unexpected singleton',idx,path))
        counts[name]+=1
        return [actual]
    if isinstance(want,dict) and isinstance(actual,dict) and want.keys()==actual.keys():
        return {k:normalize(actual[k],b,idx,counts,path+(k,)) for k,b in want.items()}
    if isinstance(want,list) and isinstance(actual,list) and len(want)==len(actual):
        return [normalize(a,b,idx,counts,path+(j,))
                for j,(a,b) in enumerate(zip(actual,want))]
    raise ValueError(('native field differs',idx,path))


def compare(key,rows,stored):
    require(len(rows)==len(stored)==LIMITS[key],key)
    detail=dict(records=len(stored),reference=fingerprint(stored),
                fresh=fingerprint(rows))
    if key=='curvature':
        # The summary field is evaluated by separate scalar formulas.
        # Identifiers, final states, steps and every other field must agree.
        delta=[]
        for i,(a,b) in enumerate(zip(rows,stored)):
            require(dict(a,after=b['after'])==b,('unexpected difference',key,i))
            # The two adjacent binary64 constants reproduce both conversions
            # of the same terminal score. No tolerance on the score itself.
            admissible={a['terminal']*scale for scale in
                        (4.3429448190325175,4.342944819032518)}
            require({a['after'],b['after']}<=admissible,('dB conversion',i))
            change=abs(a['after']-b['after'])
            require(math.isfinite(change) and change<=1.e-12,('curvature score',i))
            delta.append(change)
        detail.update(changed_after=sum(v>0 for v in delta),max_abs_after=max(delta))
    elif key=='native':
        counts=Counter()
        count=0
        for i,(a,b) in enumerate(zip(rows,stored)):
            require(a['index']==i and b['index']==i,('order',i))
            count+=a!=b
            require(normalize(a,b,i,counts)==b,('native',i))
        detail.update(scalar_fields=dict(counts),rows_reshaped=count)
    else:
        require(rows==stored,('records differ',key))
    return detail


def diagnostics(datadir,groups,reference=ROOT):
    report={}
    for key,pattern in GROUPS.items():
        original=read_rows((reference/key).glob(pattern),key)
        current=read_rows(groups[key],key)
        report[key]=compare(key,current,original)
    hashes={}
    for name in OUTPUTS:
        hashes[name]=raw(datadir,name)
        require(hashes[name]==raw(reference,name),('product bytes',name))
    return {'format':'sensing-records-v1','groups':report,'matched_products':hashes}


def verify(source=ROOT,proof=PROOF):
    """Recheck the reference side of the saved comparison, without re-solving."""
    data=json.loads(proof.read_bytes())
    require(data['format']=='sensing-records-v1' and set(data['groups'])==set(GROUPS),'scope')
    for key,pattern in GROUPS.items():
        rows=read_rows((source/key).glob(pattern),key)
        packet=data['groups'][key]
        require(packet['records']==len(rows) and
                packet['reference']==fingerprint(rows),key)
        if key in ('echo','matching','continued','power'):
            require(packet['fresh']==packet['reference'],('changed state',key))
        elif key=='curvature':
            require(0<=packet['max_abs_after']<=1e-12 and
                    0<=packet['changed_after']<=len(rows),key)
        else:
            require(0<=packet['rows_reshaped']<=len(rows) and
                    all(v>=0 for v in packet['scalar_fields'].values()),key)
    require(data['matched_products']=={name:raw(source,name)for name in OUTPUTS},'product hashes')
    return data


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fresh',type=Path,nargs='?',help='complete fresh_sweeps.py directory')
    parser.add_argument('--out',type=Path,help='new file for fresh record checks')
    args=parser.parse_args()
    if args.fresh is None:
        if args.out is not None:
            parser.error('--out requires a new sweep')
        results=verify()
        print('Saved comparison and reference hashes verified.')
    else:
        folder=args.fresh.resolve()
        require(folder!=ROOT,'provide your new sweep folder')
        groups={k:(folder/k).glob(v)for k,v in GROUPS.items()}
        results=diagnostics(folder,groups)
        if args.out:
            with args.out.open('x',encoding='utf8',newline='\n')as f:
                json.dump(results,f,ensure_ascii=False,indent=2,sort_keys=True)
                f.write('\n')
        print('New calculations compared to all saved records.')
    print(sum(t['records']for t in results['groups'].values()),
          'records and',len(results['matched_products']),'files.')


if __name__=='__main__':
    main()
