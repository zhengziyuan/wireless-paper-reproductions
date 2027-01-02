"""Keep the aggregate weight of the user-pair penalty fixed."""
import numpy as np
from staged_report import CASES,STORAGE,ROOT,read,validate,need,packed,GAIN


def report():
    scenes=read(ROOT/'scenes.json')
    rows=[];total=0;phase=0
    for i,(u,db)in enumerate(CASES):
        if u<=2:continue
        old=read(STORAGE/f'case-{i:02d}.json')
        new=read(ROOT/'balanced'/f'case-{i:02d}.json')
        need(new['U']==u and new['db']==db and new['balance']==u/2,'weight')
        need(new['length']==old['length']and new['keep']==old['keep'],'same active budget')
        validate(scenes[u-1],new)
        def col(d,k):
            entries=d['trials']
            need([q['seed']for q in entries]==list(range(50)),'same starts')
            return np.array([q[k]for q in entries])
        for name,d in new['designs'].items():
            phase+=sum(e['phase_pass']for e in d['trials'])
            total+=len(d['trials'])
            for base in ('indexed',name):
                o=old['designs'][base]
                for key in ('terminal','unit','protected'):
                    delta=col(d,key)-col(o,key)
                    win=d['winner']['seed'];other=o['winner']['seed']
                    rows.append(dict(case=i,U=u,db=db,scheme=name,base=base,metric=key,
                          coefficient=GAIN[u-1]*new['balance'],mean=float(col(d,key).mean()),
                          before=float(col(o,key).mean()),change=float(delta.mean()),
                          se=float(delta.std(ddof=1)/np.sqrt(len(delta))),
                          up=int((delta>1.e-7).sum()),down=int((delta< -1.e-7).sum()),
                          selected=win,value=float(col(d,key)[win]),
                          other_selected=other,other_value=float(col(o,key)[other])))
    need(total==1200 and len(rows)==144,'coverage')
    return dict(csv=packed(rows),count=total,passed=phase)


if __name__=='__main__':
    result=report()
    need(result['csv']==(ROOT/'balanced.csv').read_text('utf8'),'paired changes')
    print('Phase starts meeting the normalized gradient criterion',result['passed'],result['count'])
