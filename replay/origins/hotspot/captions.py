"""Check the two amended risk captions, keeping the earlier outputs available."""
import csv
from pathlib import Path

HERE=Path(__file__).resolve().parent
F10='figures/fig10.svg'
NET='network.svg'
LABELS={
    F10:("Highest protected outage",
         "Max observed miss frequency (1,000 draws)",3,'corrected_figures.py'),
    NET:("The individual cap is 9.99%. The frame policy divides the same risk budget among all protected users.",
         "Root target 9.99%, acceptance below 10%. The frame policy splits the target equally among protected users.",1,'frame_outage.py'),
}


def need(test,message):
    if not test:
        raise ValueError(message)


def rows(name):
    with (HERE/name).open('r',encoding='utf8',newline='') as stream:
        return list(csv.DictReader(stream))


def checked_labels():
    """Validate the three empirical percentages and the two model criteria."""
    f=rows('figures/fig10.csv')
    observations=rows('outage.csv')
    network=rows('network.csv')
    s=[q for q in f if q['profile']=='requested' and q['feasible']=='True']
    need(len(s)==3 and {v['method'] for v in s}=={'AO','TwoStage','NoRIS'},'moment designs')
    summary=[]
    for row in s:
        need((row['rician_db'],row['users'],row['n'])==('20','6','1000'),'empirical setting')
        panel=[v for v in observations if v['group']=='field' and v['case']=='18'
               and v['method']==row['method']]
        need(sorted(int(v['user']) for v in panel)==list(range(10)),'receiver labels')
        model=max(panel,key=lambda v:float(v['outage']))
        sample=max(panel,key=lambda v:float(v['sample']))
        need(float(sample['sample'])==float(row['peak_outage']),'observed frequency')
        ref,=[v for v in network if (v['db'],v['U'],v['method'],v['policy'])==
              ('20','6',row['method'],'Moment')]
        need(float(model['outage'])==float(ref['max_individual']),'model risk')
        summary.append((row['method'],sample['user'],sample['sample'],model['user'],model['outage']))
    for scheme,key,count in [('Individual','max_individual',51),('Frame','any_union_bound',36)]:
        z=[float(r[key]) for r in network if r['policy']==scheme]
        need(len(z)==54 and all(0<=v<.10 for v in z),scheme)
        need(sum(v>.0999 for v in z)==count,'root residual sign after print')
    return summary


def charts():
    """Draw from the published summaries. No image is opened in this routine."""
    from corrected_figures import shared
    from frame_outage import chart
    rates=rows('precision/fig10.csv')
    for v in rates:
        for k in ('users','rician_db'):
            v[k]=int(v[k])
        for k in ('target','upper','mc','moment','peak_outage','se'):
            v[k]=float(v[k]) if v[k] else None
        need(v['feasible'] in ('True','False'),'boolean')
        v['feasible']=v['feasible']=='True'
    frames=rows('network.csv')
    for v in frames:
        for k in ('db','U'):
            v[k]=int(v[k])
        for k in ('exact_any','hot_mean','hot_se','duty'):
            v[k]=float(v[k])
    return {F10:shared(rates),NET:chart(frames)}


def check_caption(name,fresh,root=HERE):
    """Compare bytes only after the revised figures have been produced."""
    old,new,n,script=LABELS[name]
    earlier=(root/'caption-history'/Path(name).name).read_bytes()
    prior=(root/'caption-history'/script).read_bytes()
    code=(root/script).read_bytes()
    need(prior.count(old.encode())==1 and code.count(new.encode())==1,'caption in source')
    need(earlier.count(old.encode())==fresh.count(new.encode())==n,'caption count')
    need(prior.split(old.encode())==code.split(new.encode()),'other code changed')
    need(earlier.split(old.encode())==fresh.split(new.encode()),'other changes to diagram')


if __name__=='__main__':
    for item in checked_labels():
        print(item)
    for path,document in charts().items():
        data=document.encode('utf8')
        check_caption(path,data)
        need(data==(HERE/path).read_bytes(),path)
        print(path,'caption and plot coordinates checked')
