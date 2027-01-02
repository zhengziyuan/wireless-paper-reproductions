"""Join the three reliability tables by physical terminal and model."""
from pathlib import Path
import csv
import io
import json
import argparse

BASE=Path(__file__).resolve().parent


def check(b,why):
    if not b:raise ValueError(why)


def rows(name):
    with (BASE/(name+'.csv')).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def identity(r,one=False):
    i=int(r['user'])-int(one)
    check(0<=i<16-int(r['U']),'protected receiver')
    return int(r['db']),int(r['U']),r['method'],i


def merged():
    # Case 18 of the zero-based field archive is the one simultaneously
    # feasible scheme. Its full frame needs no separate slot run.
    a=[v for v in rows('frame-users')if v['protected']=='True']
    b=[v for v in rows('outage')if v['group']=='slot' or
       (v['group']=='field'and int(v['case'])==18)]
    c=rows('reliable-users')
    d={identity(r,True):r for r in a}
    e={identity(r):r for r in b}
    f={identity(r):r for r in c}
    check(len(a)==len(b)==len(c)==len(d)==675 and d.keys()==e.keys()==f.keys(),'complete key join')
    result=[]
    for (db,u,m,j),q in sorted(d.items()):
        r=e[db,u,m,j]
        t=f[db,u,m,j]
        check(abs(float(r['target'])-10.**.3)<1.e-9 and
              abs(float(r['sample'])-float(q['outage_active']))<1.e-10,'same sample')
        result.append(dict(layout=1+6*(db//10)+(u-1),db=db,U=u,method=m,
            receiver=j+1,user_zero=j,group=r['group'],source_case=r['case'],slot_zero=r['slot'],
            duty=q['duty'],moment_sample=r['sample'],moment_law=r['outage'],
            redesigned_duty=t['duty'],redesigned_sample=t['measured'],redesigned_law=t['outage']))
    return result


def products():
    data=merged()
    sample=[v for v in data if v['layout']==13 and v['method']=='AO']
    check(len(sample)==15,'case 13')
    empirical=max(sample,key=lambda z:float(z['moment_sample']))
    model=max(sample,key=lambda z:float(z['moment_law']))
    check((empirical['receiver'],model['receiver'])==(7,10),'two maxima')
    costs=rows('network')
    high={}
    for tag,k in [('Individual','max_individual'),('Frame','any_union_bound')]:
        values=[float(v[k])for v in costs if v['policy']==tag]
        check(len(values)==54 and max(values)<.10 and max(values)<.0999+2.e-8,'root targets')
        high[tag]=dict(abovetarget=sum(y>.0999 for y in values),maximum=max(values))
    archive=json.loads((BASE/'scenes.json').read_bytes())
    first=[]
    for item in archive:
        u=item['U']
        i=16-u
        first.append(dict(hotspots=u,receiver=i+1,position=item['pos_user'][i],
                          gain=item['mu_S_u'][i][0]))
    check(first[2]['position']==first[5]['position'] and
          first[2]['gain']>2.*first[5]['gain'],'legacy table')
    stream=io.StringIO()
    writer=csv.DictWriter(stream,list(data[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(data)
    info=dict(receivers=len(data),empirical=empirical,model=model,
              operating_limits=high,archived_first_hotspot=first)
    return {'receiver-map.csv':stream.getvalue(),'receiver-summary.json':json.dumps(info,indent=2)+'\n'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    for name,text in products().items():
        if args.output:
            args.output.mkdir(exist_ok=True,parents=True)
            with (args.output/name).open('xb')as f:f.write(text.encode('utf8'))
        else:check((BASE/name).read_text('utf8')==text,name)
    print('Checked all 675 protected terminals, 108 risk tests and 6 legacy layouts.')
