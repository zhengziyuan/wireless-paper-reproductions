"""Build the main series from simulated data. No curve extraction or figure inputs."""
from pathlib import Path
import csv
import io
import json
import math

HERE=Path(__file__).resolve().parent
STRATEGIES=('Direct','Random','AO20','Trust','Alternating','Joint')
STAT=('NoRIS','TwoStage','AO')
FOLDER=HERE/'figures'
N=1000
UNIT='bit/s/Hz'


def check(condition,message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads((HERE/path).read_bytes())


def write_table(rows):
    text=io.StringIO(newline='')
    cols=list(rows[0])
    w=csv.DictWriter(text,fieldnames=cols,lineterminator='\n')
    w.writeheader()
    for row in rows:
        check(list(row)==cols,'schema')
        w.writerow({k:format(x,'.11g')if isinstance(x,float)else x for k,x in row.items()})
    return text.getvalue()


def stats(x):
    n=len(x)
    check(n>1 and min(x)>=-1.e-8 and all(math.isfinite(v)for v in x),'population')
    m=math.fsum(x)/n
    return m,math.sqrt(math.fsum((v-m)**2 for v in x)/(n*(n-1)))


def index(panel,i):
    if (panel,i)==('9',7):
        return index('8a',4)
    return {'4a':-1,'4b':5,'8a':12,'8b':21,'9':28}[panel]+i


def record(panel,i):
    ix=index(panel,i)
    w=read(f'transferred/case-{ix:02}.json')
    h=w['description']
    check((w['panel'],w['index'])==(('8a',4)if (panel,i)==('9',7)else (panel,i)),'panel permutation')
    u=i if panel.startswith('4')else (1 if panel=='8b'else 6)
    db={'4a':10,'4b':20,'8a':3*i,'8b':3*i,'9':12}[panel]
    count=4000*(i if panel=='9'else 7)
    check((h['users'],h['cells'],h['watts'],h['bandwidth'],h['gain'])==(u,25,100.,2.e8,1.e5),'settings')
    check(abs(10*math.log10(h['ratio'])-db)<1.e-9 and abs(h['amplitude']-count/100000.)<1.e-9,'x-axis')
    check(abs(10*math.log10(h['threshold'])-3.)<1.e-10,'SINR threshold')
    check(w['n']==N and w['admission']['admitted']==N and not w['admission']['excluded'],'admission')
    return w


def sweep(panel,start,end):
    rows=[]
    for i in range(start,end+1):
        w=record(panel,i)
        x,unit=(i,'users') if panel[0]=='4'else ((4000*i,'elements/cell')if panel=='9'else (3*i,'dB'))
        for k in STRATEGIES:
            m,s=stats(w['raw'][k])
            check(len(w['raw'][k])==N,'number of channel draws')
            stops=None
            if k!='AO20':
                v=w['methods'][k]
                check(abs(v['mean']['mean']-m)<1.e-8 and abs(v['mean']['se']-s)<1.e-8,'moments')
                check(abs(math.fsum(v['user'])-m)<1.e-7,'user sum')
                check(v['min_margin']>=-2.e-6 and v['max_error']<2.e-5,'constraints')
                stops=v['stops']
                check(stops+len(v['limited'])+len(v['blocked'])==N,'stop counts')
            rows.append(dict(panel=panel,x=x,x_unit=unit,method=k,mean=m,se=s,y_unit=UNIT,n=N,
                  stopped=stops,record=index(panel,i)))
    return rows


def paired(series):
    result=[]
    for row in series:
        if row['method']!='Direct':continue
        score=read('transferred/case-%02d.json'%row['record'])['raw']
        for a,b in [('Alternating','Trust'),('Alternating','AO20'),('Joint','Alternating')]:
            z=[x-y for x,y in zip(score[a],score[b],strict=True)]
            delta=math.fsum(z)/N
            se=math.sqrt(math.fsum((v-delta)**2 for v in z)/(N*(N-1)))
            result.append(dict(panel=row['panel'],x=row['x'],x_unit=row['x_unit'],method=a,
                            base=b,change=delta,se=se,y_unit=UNIT,n=N,record=row['record']))
    return result


def distribution(panel):
    x=record(panel,6)
    key=index(panel,6)
    users=read(f'transferred/users-{key:02}.json')
    records={};means=[]
    for k in STRATEGIES:
        rows=users[k]
        check(len(rows)==N and all(len(r)==6 for r in rows),'user rates')
        err=max(abs(math.fsum(r)-t)for r,t in zip(rows,x['raw'][k],strict=True))
        check(err<1.1e-7,'sum before sorting')
        records[k]=[max(a,0.)for r in rows for a in r]
        check(min(min(r)for r in rows)>=-1.e-8,'nonnegative rates')
        for u in range(6):
            values=[r[u]for r in rows]
            m,se=stats(values)
            zero=sum(t<1.e-7 for t in values)
            means.append(dict(user=u+1,method=k,mean=m,se=se,y_unit=UNIT,
                        silent_share=zero/N,cutoff=1.e-7,n=N,record=key))
    return records,means


def ecdf_rows(data):
    items=[]
    for panel,plots in data.items():
        for method,values in plots.items():
            x=sorted(values)
            n=len(x)
            check(n==(1000 if panel=='5'else 6000),'CDF size')
            for p in range(101):
                loc=max(1,(n*p+99)//100)
                items.append(dict(panel=panel,method=method,percent=p,rank=loc,
                       rate=x[loc-1],unit=UNIT,n=n,minimum_for_zero=True))
    return items


def iteration_and_time():
    from measure import review
    records=read('duration.json')['trials']
    t=review(records)
    r=record('4b',6)
    tr=records[-1]['trace']
    rows=[]
    for k in ('Direct','Random','Alternating','Joint'):
        curve=r['methods'][k]['mean_path']
        if k=='Alternating':
            check(len(curve)==101 and max(abs(q-v)for q,v in zip(curve,tr[:101],strict=True))<2.e-7,'trace')
            check(abs(tr[20]-stats(r['raw']['AO20'])[0])<2.e-7,'budget endpoint')
            curve=tr
        else:
            check(len(curve)==601,'full budget')
        check(min(b-a for a,b in zip(curve,curve[1:]))>=-1.e-10,'nonmonotone trace')
        for j,v in enumerate(curve[:121]):
            rows.append(dict(step=j,method=k,mean=v,unit=UNIT,n=N,
                        se=records[-1]['trace_se'][j] if k=='Alternating'else None))
    return rows,t


def statistical():
    common=read('common-guard.json')['common']
    rows=[];pairs=[];j=0
    for profile in ['common','requested']:
        for d in [0,10,20]:
            for u,a in enumerate(read(f'common-limit-{d}.json'),1):
                opt=a['profiles'][profile];bound=a['bounds'][1]
                tau=opt['target'];ok=bool(opt['feasible'])
                check((u,d,100)==(a['U'],a['db'],bound['watts']),'profile order')
                check(0.<bound['upper']-bound['lower']<1.e-7,'SINR interval')
                check(abs(tau-(common if profile=='common'else 10.**.3))<1.e-10,'target')
                check(tau<=bound['lower'] if ok else tau>bound['upper'],'feasibility')
                check(ok or profile=='requested','common target')
                if ok:
                    q=read(f'common-fields/field-{j:02}.json')
                    check((q['U'],q['db'],q['target'],q['starts'])==(u,d,tau,50),'designs')
                    methods=q['designs']
                    for a1,b1 in [('AO','TwoStage'),('AO','NoRIS'),('TwoStage','NoRIS')]:
                        e,f=(methods[k]['mc']['samples']for k in [a1,b1])
                        delta=[x-y for x,y in zip(e,f,strict=True)]
                        diff=math.fsum(delta)/len(delta)
                        se=math.sqrt(math.fsum((z-diff)**2 for z in delta)/(N*(N-1)))
                        pairs.append(dict(profile=profile,rician_db=d,users=u,policy=a1,reference=b1,
                                          mean_difference=diff,paired_se=se,n=N,unit=UNIT))
                for k in STAT:
                    row=dict(profile=profile,rician_db=d,users=u,target=tau,lower=bound['lower'],upper=bound['upper'],
                             feasible=ok,method=k,moment=None,mc=None,se=None,unit=UNIT,peak_outage=None,
                             stops=None,chosen_stopped=None,starts=None,n=None,record=None)
                    if ok:
                        b=methods[k]
                        y=b['mc'];m,s=stats(y['samples'])
                        check(len(y['samples'])==N and len(y['outage'])==16-u,'MC size')
                        check(abs(math.fsum(y['users'][-u:])-m)<1.e-8,'rate ordering')
                        check(abs(m-y['mean'])<1.e-9 and abs(s-y['se'])<1.e-9,'MC moments')
                        check(len(b['trials'])==50 and b['score']==max(x['score']for x in b['trials']),'starts')
                        check(abs(b['score']-math.fsum(math.log2(1.+r)for r in b['sinr'][-u:]))<1.e-8,'moment score')
                        check(min(b['sinr'][:-u])>=tau-1.e-8,'statistical SINR')
                        winner=b['trials'][b['index']]
                        check(winner['score']==b['score'],'selection')
                        row.update(moment=b['score'],mc=m,se=s,peak_outage=max(y['outage']),
                            stops=sum(v['stopped']for v in b['trials']),chosen_stopped=winner['stopped'],
                            starts=50,n=N,record=j)
                    rows.append(row)
                if ok:j+=1
    check(len(rows)==108 and j==len(list((HERE/'common-fields').glob('field-*.json'))),'full grid')
    return rows,pairs


def tables():
    steps,duration=iteration_and_time()
    s=record('4b',6)['raw']
    hi,means=distribution('4b')
    lo,_=distribution('4a')
    data5={'5':{k:s[k]for k in STRATEGIES}}
    data7={'10 dB':lo,'20 dB':hi}
    ss,pairs=statistical()
    values={2:steps,3:duration,4:sweep('4a',1,6)+sweep('4b',1,6),5:ecdf_rows(data5),6:means,
          7:ecdf_rows(data7),8:sweep('8a',0,8)+sweep('8b',0,7),9:sweep('9',1,7),10:ss}
    sizes=[484,36,72,606,36,1212,102,42,108]
    check([len(v)for v in values.values()]==sizes,'corrected figure rows')
    pairs2=paired(values[4]+values[8]+values[9])
    check(len(pairs2)==108,'36 paired settings')
    return values,data5,data7,pairs,pairs2


if __name__=='__main__':
    values,x5,x7,pairs,pairs2=tables()
    for name,t in [(f'fig{k:02}',v)for k,v in values.items()]+[('statistical-pairs',pairs),('instant-pairs',pairs2)]:
        check((FOLDER/(name+'.csv')).read_bytes()==write_table(t).encode('utf8'),name)
        print(name,len(t))
