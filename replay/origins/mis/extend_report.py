"""Independent accounting for second-pass phase refinements."""
from collections import Counter
import numpy as np
from aperture import HERE,SENSE,read,need
from extend_steps import jobs
from comm_report import table
from compare import tabular


def records(root=HERE,inputs=SENSE):
    results=[];totals={}
    for label in ['ensemble','echo','comm']:
        z=[q for p in sorted((root/'continued').glob(label+'-*.json'))for q in read(p)]
        out=[]
        for (j,law,seed,model,x,y,scale),r in zip(jobs(label,root,inputs),z,strict=True):
            need((j,law,seed)==(r['index'],r['law'],r['seed']),'order')
            need(abs(y*scale-r['before'])<1.e-8 and abs(y-r['first'])<1.e-8,'input')
            initial=model.choose(np.array(x))[0].min()
            need(abs(initial-y)<1.e-8,'previous state')
            p=np.asarray(r['x'])
            final=model.payout(model.response(*model.angles(p))).max(axis=1)
            certificate=r['certificate']
            w=np.array(certificate['multipliers'])
            f,J=model.gradient(p,np.array(certificate['schedule']))
            need(min(w)>-1.e-12 and abs(sum(w)-1.)<1.e-9,'simplex')
            g=np.linalg.norm(w@J)
            gap=w@(f-f.min())
            need(max(abs(f-final))<1.e-8 and abs(g-certificate['gradient'])<1.e-8 and
                abs(gap-certificate['slack'])<1.e-8,'direct optimality check')
            need(abs(r['terminal']-min(f))<1.e-8 and abs(scale*min(f)-r['after'])<1.e-8,'repeated score')
            need(min(f)>=y-1.e-9 and bool(g<=1.e-5 and gap<=1.e-6)==certificate['passed'],'final status')
            trend=[q[1]for q in r['history']]+[r['terminal']]
            need(np.all(np.diff(trend)>=-1.e-9),'ascent')
            out.append(dict(group=label,index=j,method=law,start=seed,initial=r['before'],final=r['after'],
                increase=r['after']-r['before'],steps=r['steps'],calls=r['calls'],secants=r['bfgs'],
                tie_corrections=r['corrections'],status=r['reason'],passed=certificate['passed'],
                gradient=certificate['gradient'],slack=certificate['slack']))
        totals[label]=dict(count=len(z),passed=sum(r['passed']for r in out),
            reasons=dict(Counter(q['status']for q in out)))
        if label=='ensemble':
            need(len(out)==376,'all per-block winners')
            for key in ['single','archive']:
                m=[r for r in out if r['method']==key]
                totals[key]=dict(first=max(q['initial']for q in m),last=max(q['final']for q in m),
                    count=len(m),passed=sum(q['passed']for q in m),
                    gain=np.quantile([q['increase']for q in m],[0.,.5,1.]).tolist())
        results.extend(out)
    return totals,table(results)


if __name__=='__main__':
    summary,csv=records()
    tabular(csv,HERE/'continued.csv')
    print(summary)
