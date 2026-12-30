"""Join analytical envelopes to readings after the bounds have been computed."""
import csv
import io
from directions import *


NAMES=('direct','random','free')
CURVES=('NoRIS','RandRIS','AO20','TwoStage','AO100')
METHODS=('direct','random','free','free','free')


def compare(verified,native,axes,old):
    rows=verified['rows']
    need(len(rows)==36 and len(native['values'])==36 and native['checks']==324,'native table')
    need(max(native['errors'])<1.e-8 and list(CURVES)==axes['order'],'source checks')
    source={k:v['points'] for k,v in axes['axes'].items()}
    source['9']=old['report']['figures']['12']
    groups=panel_list()
    survey=[]
    record={}
    for j,(r,mat) in enumerate(zip(rows,native['values'],strict=True)):
        numbers=[r[k][s]['bound']for k in NAMES for s in POLICY]
        need(len(numbers)==len(mat)==9 and min(numbers)>0 and
             max(abs(x-y)for x,y in zip(numbers,mat,strict=True))<1.e-8,'native rate controls')
        panel=r['panel']
        key=r['U'],r['db'],r['elements']
        point=source[panel][groups[panel].index(key)]
        if panel=='9':need(key==(6,12,point['elements']),'aperture coordinate')
        else:need(key==(point['U'],point['db'],28000),'axis coordinate')
        for m,k in zip(CURVES,METHODS,strict=True):
            data=r[k]
            limits={s:data[s]['bound']for s in POLICY}
            need(limits['expectation']<=limits['individual_99']+1.e-8 and
                 limits['individual_99']<=limits['simultaneous_95']+1.e-8,'probability order')
            if (key,k) in record:need(record[key,k]==limits,'same physical mean')
            record[key,k]=limits
            mark=point['methods'][m]
            r0=mark['reading'];a=mark['allowance']
            gap={s:r0-a-x for s,x in limits.items()}
            survey.append(dict(panel=panel,users=key[0],db=key[1],elements=key[2],curve=m,
                     ceiling=k,reading=r0,allowance=a,bounds=limits,margin=gap,
                     above={s:y>1.e-7 for s,y in gap.items()}))
    need(len(record)==105 and len(survey)==180,'35 unique physical inputs')
    def count(subset):
        return dict(total=len(subset),**{k:sum(v['above'][k]for v in subset)for k in POLICY})
    data=dict(overall=count(survey),panels={p:count([v for v in survey if v['panel']==p])for p in groups},
        by_method={m:count([v for v in survey if v['curve']==m])for m in CURVES})
    return dict(counts=data,rows=survey)


def csv_text(q):
    out=io.StringIO()
    writer=csv.writer(out,lineterminator='\n')
    cols=('panel','users','db','elements','curve','ceiling','reading','allowance')
    writer.writerow([*cols,*POLICY,*['above_'+k for k in POLICY]])
    for v in q['rows']:
        writer.writerow([*(v[c]for c in cols),*(v['bounds'][c]for c in POLICY),*(v['above'][c]for c in POLICY)])
    return out.getvalue()


def regenerate():
    result=compare(read(HERE/'supports.json'),read(HERE/'native.json'),
                   read(ROOT/'axes/results.json'),read(ROOT/'bounds.json'))
    need(result==read(HERE/'report.json'),'published survey')
    need(csv_text(result)==(HERE/'comparison.csv').read_text('utf-8'),'CSV')
    return result


if __name__=='__main__':
    print(regenerate()['counts'])
