"""Keep the finite-path optimization separate from the model transfer test."""
import argparse
import csv
import json
import statistics as st
from pathlib import Path
from dense_links import need,HERE,CO
from exact_tables import table
from wave_solve import METHODS,ARCH

EPS=1.e-7
ORDER=('nominal','backoff','allocated','reoptimized')


def rows(p):
    with p.open(encoding='utf8',newline='')as stream:return list(csv.DictReader(stream))


def curves(folder):
    bank={}
    for r in rows(folder/'curves.csv'):
        key=r['case'],r['scheme']
        if key in bank:
            need(all(r[s]==bank[key][s]for s in r if s not in ('figure','x','value')),'repeated endpoint')
        bank[key]=r
    return bank


def relative(z,a,b):
    ratios=[v[b]/v[a] for v in z]
    low=min(range(len(z)),key=ratios.__getitem__)
    high=max(range(len(z)),key=ratios.__getitem__)
    def row(i):return [z[i]['case'],z[i]['method'],ratios[i]]
    return dict(count=len(z),higher=sum(x>1.+EPS for x in ratios),
                lower=sum(x<1.-EPS for x in ratios),
                smallest=row(low),largest=row(high),median=st.median(ratios))


def votes(data):
    def sign(x):return 1 if x>1.+EPS else -1 if x<1.-EPS else 0
    return dict(n=len(data),above={t:sum(sign(r[t])>0 for r in data)for t in ORDER},
                below={t:sum(sign(r[t])<0 for r in data)for t in ORDER},
                flips=sum(sign(r['nominal'])*sign(r['reoptimized'])<0 for r in data))


def compute(folder=HERE,previous=CO/'propagation'):
    held={(r['case'],r['method']):r for r in rows(previous/'long-links.csv')}
    policy={(r['case'],r['method']):r for r in rows(previous/'orbit.csv')}
    main=curves(previous)
    solved=curves(folder)
    need(len(solved)==1152 and main.keys()==held.keys()==policy.keys()==solved.keys(),'order and scope')
    report=[];mapping={}
    for key in sorted(solved):
        a,b,c,d=main[key],held[key],policy[key],solved[key]
        need(all(a[k]==d[k]for k in ('case','scheme','layout','rows','columns','latitude','cells',
                      'leo_db','ground_db','watts','limit')),'fixed setting')
        need(abs(float(a['minimum'])-float(c['nominal']))<1.e-8 and
             abs(float(c['scaled'])-float(b['minimum']))<1.e-8,'earlier controls')
        record=dict(case=key[0],method=key[1],nominal=float(a['minimum']),raw=float(b['raw']),
            backoff=float(b['minimum']),allocated=float(c['allocated']),reoptimized=float(d['minimum']),
            nominal_rate=float(a['sum_rate']),backoff_rate=float(b['sum_rate']),
            allocated_rate=float(c['sum_rate']),reoptimized_rate=float(d['sum_rate']))
        record.update(vs_nominal=record['reoptimized']/record['nominal'],
                      vs_allocated=record['reoptimized']/record['allocated'])
        report.append(record)
        mapping[key]=record
    comparisons={}
    pairs=(('AP-AO','MR-TTS-TS'),('MR-TTS-TS','MR-S-TS'),('MR-TTS-TS','MR-TTS-PA'),
           ('MR-S-TS','MR-S-PA'),('AP-AO','AP-NoRIS'),('MR-S-TS','MR-S-NoRIS'),
           ('MR-TTS-TS','MR-TTS-NoRIS'))
    for top,base in pairs:
        for group in ('M','S'):
            tests=[]
            for c,m in mapping:
                if c[0]==group and m==top and (c,base)in mapping:
                    tests.append({k:mapping[c,m][k]/mapping[c,base][k]for k in ORDER})
            if tests:comparisons[group+' '+top+' / '+base]=votes(tests)

    architecture=[]
    for method in ARCH:
        available=[t for (c,m),t in solved.items()if m==method and c[0]=='M']
        for (c,m),item in solved.items():
            if m!=method or c[0]!='S':continue
            multi,=[t['case']for t in available if all(t[k]==item[k]for k in
                      ('cells','leo_db','ground_db','limit'))and float(t['watts'])*3==float(item['watts'])]
            a,b=mapping[multi,m],mapping[c,m]
            for what,suffix in [('minimum',''),('sum_rate','_rate')]:
                architecture.append(dict(multi=multi,single=c,method=m,metric=what,latitude=item['latitude'],
                    rows=item['rows'],**{k:a[k+suffix]/b[k+suffix]for k in ORDER}))
    need(len(architecture)==384,'two metrics for each satellite comparison')
    groups={'all':report}
    for method in METHODS:groups[method]=[r for r in report if r['method']==method]
    pairs=[('nominal','backoff'),('backoff','allocated'),('allocated','reoptimized'),
           ('nominal','reoptimized')]
    summary=dict(relative_tolerance=EPS,ratio_b_to_a={group:
        {b+'_over_'+a:relative(v,a,b)for a,b in pairs}for group,v in groups.items()},
        schemes=comparisons,
        architectures={str(lat)+' '+metric:votes([v for v in architecture
                        if float(v['latitude'])==lat and v['metric']==metric])
                       for metric in ('minimum','sum_rate')for lat in (1.25,2.5)})
    return {'paired.csv':table(report),'architecture.csv':table(architecture),
            'differences.json':json.dumps(summary,indent=2,allow_nan=False)+'\n'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fresh',type=Path,help='directory made by exact_tables.py')
    opt=parser.parse_args()
    for name,text in compute(opt.fresh or HERE).items():
        if opt.fresh:
            with (opt.fresh/name).open('xb')as f:f.write(text.encode('utf8'))
        else:need((HERE/name).read_text('utf8')==text,'comparison '+name)
    print('Matched 1152 endpoint controls and 384 distinct resource comparisons.')
