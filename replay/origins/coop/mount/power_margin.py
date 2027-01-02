"""A sufficient back-off for both numerical implementations.

Only the transmitted stream powers change. Use the recorded differences
between MATLAB and Python as a finite-set bound, not an uncertainty model
for different antennas or hardware.
"""
import argparse
import csv
import io
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
BETA=.999999
TAGS=('front','rotated','tilted','narrow')


def require(ok,why):
    if not ok:raise ValueError(why)


def tab(path):
    return list(csv.DictReader(path.read_text(encoding='utf8').splitlines()))


def table(rows):
    out=io.StringIO()
    w=csv.DictWriter(out,list(rows[0]),lineterminator='\n')
    w.writeheader();w.writerows(rows)
    return out.getvalue()


def padded(x):
    return float(x)*(1.+1.e-9)+1.e-12


def products(folder=HERE):
    records=[];differences={}
    for name in TAGS:
        native=json.loads((folder/'native'/(name+'.json')).read_bytes())
        require(native['endpoints']==384 and native['profile']==name,'native coverage')
        individual,low,_,watts,gt,_,_=map(padded,native['maxima'])
        data=tab(folder/('rates-'+name+'.csv'))
        require(len(data)==384,'complete bank')
        for x in data:
            peak=float(x['max_power'])
            received=float(x['gt'])
            p=float(x['watts'])
            cap=float(x['limit'])
            w=p-BETA*(peak+watts)
            leak=cap-BETA*(received+gt)
            sinr=[float(x[f'sinr_{i}']) for i in range(1,7)]
            bound=BETA*(min(sinr)-low)
            bottom=math.fsum(math.log2(1.+BETA*(a-individual))for a in sinr)
            top=math.fsum(math.log2(1.+a+individual)for a in sinr)
            require(min(w,leak,bound,bottom)>0. and min(sinr)>individual,'strict positive margin')
            key=name,x['case'],x['scheme']
            require(key not in differences,'uniqueness')
            differences[key]=(bound,min(sinr)+low,bottom,top)
            records.append(dict(profile=name,case=x['case'],scheme=x['scheme'],power_factor=BETA,
                                power_slack_w=w,protection_slack=leak,minimum_floor=bound,
                                minimum_ceiling=min(sinr)+low,rate_floor=bottom,rate_ceiling=top))
    votes=[]
    for q in tab(folder/'comparisons.csv'):
        name=q['profile']
        if name=='sphere':continue
        scheme=q['scheme']
        a=differences[name,q['multi'],scheme]
        b=differences[name,q['single'],scheme]
        row=dict(profile=name,scheme=scheme,multi=q['multi'],single=q['single'])
        for tag,k in [('minimum',0),('sum_rate',2)]:
            left,right=a[k]-b[k+1],a[k+1]-b[k]
            row[tag+'_lower']=left
            row[tag+'_upper']=right
            row[tag+'_winner']='multi' if left>0. else 'single' if right<0. else 'uncertain'
            nominal=float(q[tag+'_ratio'])
            require(left<=0. or nominal>1.,'nominal multi')
            require(right>=0. or nominal<1.,'nominal single')
        votes.append(row)
    require(len(records)==1536 and len(votes)==768,'hardware control counts')
    return {'strict.csv':table(records),'strict-pairs.csv':table(votes)}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    for name,body in products().items():
        if args.output:
            args.output.mkdir(parents=True,exist_ok=True)
            with (args.output/name).open('xb')as f:f.write(body.encode())
        else:
            require((HERE/name).read_text(encoding='utf8')==body,name)
    print('Verified the common power reduction on 1536 endpoints and 768 paired comparisons.')
