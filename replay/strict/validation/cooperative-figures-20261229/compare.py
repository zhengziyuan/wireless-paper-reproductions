"""Replicable scalar comparison. All gaps use reconstructed value minus graphic."""
import csv
import io
import json
import math
import re
from statistics import median

from read_vector import HERE, SCHEMES, LABELS_11, LABELS_12, require, ticks

LANES=('python','matlab')


def label11(label12):
    prefix,db=label12.split(',')
    arch,method=prefix.split('-')
    return f"{arch}_{'AP' if method=='AP' else 'MR_TTS_TS'}_kL{db[:-2]}" + (
        '' if arch=='M' else '_offset1.25')


def case_id(k,label,j):
    if k in (4,5):
        return f"kN{20 if k==4 else 0}-INR{j+1:03d}"
    if k in (11,12):
        c=label11(label) if k==12 else label
        return (147 if '_kL20' in c else 111)+(0 if c.startswith('M_') else
                12 if c.endswith('1.25') else 24)+j
    return {2:0,3:11,6:48,7:57,8:66,9:81,10:96}[k]+j


def dump_csv(rows):
    dest=io.StringIO(newline='')
    out=csv.DictWriter(dest,fieldnames=list(rows[0]),lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
    return dest.getvalue()


def key(row):
    return row['figure'],row['method'],row['ordinal']


def finite(x):
    return type(x) in (int,float) and math.isfinite(x) and x>=0


def aggregate(k,values):
    return math.fsum(math.log2(1+v) for v in values) if k==12 else min(values)


def paired(per,journal):
    require(journal['doi']=='10.1109/JSAC.2024.3460068' and journal['paper_pass'] is False,'journal')
    identifiers=set()
    for k in range(2,13):
        labels=SCHEMES if k<11 else LABELS_11 if k==11 else LABELS_12
        identifiers.update((k,m,j) for m in labels for j in range(len(ticks(k))))
    obs={key(o):o for o in journal['ordinates']}
    data={key(d):d for d in per['rows']}
    require(set(obs)==set(data)==identifiers and len(obs)==len(journal['ordinates'])==len(per['rows'])==1128,
            'incomplete or duplicate line coverage')
    configs=per['configurations']
    require(len(configs)==len(set(configs.values()))==24 and len(per['sources'])==11,'configuration or source count')
    require(all(re.fullmatch('[0-9a-f]{64}',s) for s in [*configs.values(),*per['sources'].values()]),'bad digest')
    rows=[]
    for k,m,j in sorted(data):
        d,o=data[k,m,j],obs[k,m,j]
        users=6 if k in (4,5) else 2
        require(ticks(k)[j]==o['x'] and d['bank_id']==case_id(k,m,j),'case alias')
        require(finite(o['reading']) and o['read_as'] in ('vertex','segment'),'invalid reading')
        require((d['eps'] is None if k==12 else finite(d['eps'])),'EPS presence or value')
        if users==6:
            require(d['bank_id'] in configs,'unbound U=6 row')
        r=dict(figure=k,method=m,ordinal=j,x=o['x'],users=users,bank_id=d['bank_id'],
               reading=o['reading'],read_as=o['read_as'],eps=d['eps'])
        for lane in LANES:
            v=d[lane]
            require(len(v)==users and all(finite(a) for a in v),'per-user values')
            if k==12:
                require(v==data[11,label11(m),j][lane],'sum rate uses a different saved state')
            r[lane]=aggregate(k,v)
            r[lane+'_minus_reading']=r[lane]-o['reading']
        r['matlab_minus_python']=r['matlab']-r['python']
        r['eps_step']={4:14*.001/421,5:4.5*.001/419}.get(k)
        rows.append(r)
    return rows


def distance(rows,a,b):
    ys=[r[a]-r[b] for r in rows]
    i=max(range(len(ys)),key=lambda t:abs(ys[t]))
    return dict(max_abs=abs(ys[i]),signed_at_max=ys[i],method=rows[i]['method'],ordinal=rows[i]['ordinal'],
                x=rows[i]['x'],mean_abs=math.fsum(map(abs,ys))/len(ys),
                rmse=math.sqrt(math.fsum(v*v for v in ys)/len(ys)))


def same_design(rows):
    """Reference consistency diagnostic under an explicit common-state assumption."""
    data={key(r):r for r in rows}
    out=[]
    for name in LABELS_12:
        for i in range(12):
            a=data[11,label11(name),i]
            b=data[12,name,i]
            def ratio(field):
                return b[field]/math.log2(1+a[field])
            require(min(ratio(lane) for lane in LANES)>=2-1e-11,'sum rate below twice log of minimum')
            out.append(dict(label=name,ordinal=i,min_reading=a['reading'],sum_reading=b['reading'],
                            journal_ratio=ratio('reading'),python_ratio=ratio('python'),matlab_ratio=ratio('matlab'),
                            sum_minus_six_times_log_min=b['reading']-6*math.log2(1+a['reading'])))
    return out


def summary(per,journal):
    rows=paired(per,journal)
    groups={}
    for k in range(2,13):
        subset=[r for r in rows if r['figure']==k]
        g=dict(points=len(subset),users=subset[0]['users'],segments=sum(r['read_as']=='segment' for r in subset),
               quantity='sum_rate_bps_Hz' if k==12 else 'minimum_linear_SINR',
               matlab_minus_python=distance(subset,'matlab','python'))
        for lane in LANES:
            g[lane+'_minus_journal']=distance(subset,lane,'reading')
        if k<12:
            g['eps_minus_journal']=distance(subset,'eps','reading')
        groups[str(k)]=g
    subset=[r for r in rows if r['users']==6]
    u6=dict(n=len(subset),matlab_minus_python=distance(subset,'matlab','python'))
    for lane in LANES:
        u6[lane]=dict(within_one_eps_step=sum(abs(r[lane]-r['eps'])<=r['eps_step'] for r in subset),
                      minus_journal=distance(subset,lane,'reading'),minus_eps=distance(subset,lane,'eps'))
    cross=same_design(rows)
    ratio=[x['journal_ratio'] for x in cross]
    checks=dict(pairs=len(ratio),ratio_min=min(ratio),ratio_median=median(ratio),ratio_max=max(ratio),
                six_user_tight_bound_max_abs=max(abs(r['sum_minus_six_times_log_min']) for r in cross),
                inferred_user_count=None)
    bars=journal['timings']
    require(len(bars)==18,'timing count')
    require({(b['M'],b['N'],b['J'],b['method']) for b in bars}==
            {(m,n,j,method) for m,n,j in [(25,16,3),(15,16,3),(25,48,1)]
             for method in ('AP-NoRIS','AP-AO','MR-S-PA','MR-S-TS','MR-TTS-PA','MR-TTS-TS')},'timing key')
    require(all(0<b['cpu_seconds']<b['total_seconds']<=140 for b in bars),'timing overlays')
    return (dict(points_per_lane=len(rows),groups=groups,figures_4_5=u6,figures_11_12_conditional=checks,
                 historical_timing_readings=len(bars)*2,reproduced_original_timings=False,
                 new_optimization_runs=0,optimized_equality_claim=False,reference_pass=False,paper_pass=False),
            rows,cross)


def check(a,b):
    if isinstance(a,float):
        require(type(b) in (float,int) and math.isclose(a,b,rel_tol=2e-12,abs_tol=1e-12),'numeric difference')
    elif isinstance(a,dict):
        require(a.keys()==b.keys(),'field mismatch')
        for k,v in a.items():
            check(v,b[k])
    else:
        require(type(a)==type(b) and a==b,'value mismatch')


def check_csv(rows,path):
    with path.open(encoding='utf8',newline='') as f:
        reader=csv.DictReader(f)
        require(reader.fieldnames==list(rows[0]),'CSV header')
        for a,b in zip(rows,reader,strict=True):
            for k,v in a.items():
                if isinstance(v,float):
                    check(v,float(b[k]))
                else:
                    require(b[k]==('' if v is None else str(v)),'CSV field '+k)


def load(name):
    return json.loads((HERE/name).read_text('utf8'))


if __name__=='__main__':
    article=load('journal.json')
    result,rows,cross=summary(load('per-user.json'),article)
    check(result,load('summary.json'))
    check_csv(rows,HERE/'comparison.csv')
    check_csv(cross,HERE/'joint-diagnostic.csv')
    check_csv(article['timings'],HERE/'historical-timing.csv')
    print('Cooperative satellite comparison:',len(rows),'per language,',len(cross),'cross-figure pairs. Reference remains unresolved.')
