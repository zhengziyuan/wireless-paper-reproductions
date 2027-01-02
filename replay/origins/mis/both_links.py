"""Contrast two independent surface designs and test gains against fixed-array bounds."""
from math import prod
import numpy as np
from aperture import HERE,COMM,read,need,squared,unpack
from comm_grid import load,controls,ordering,parse,SNR,Downlink
from comm_report import table
from compare import same,tabular

EPS=1.e-6


def state(name,q):
    m,n,k=parse(name)
    need((q['first'],q['second'],q['users'])==(m,n,k),'physical key')
    a=Downlink(m,n,k)
    phi,t=unpack(q['phi']),unpack(q['theta'])
    values=SNR*squared(a.response(phi,t))
    need(min(values.max(axis=1))>=q['score']-1.e-8 and
         np.max(abs(values.max(axis=1)-q['per_user']))<1.e-8,'all users')
    return values


def bound(code,q):
    m,n,k=parse(code)
    need(not prod(n),'fixed layer')
    A=Downlink(m,n,k).A
    t=np.asarray(q['diagonal'])
    w=np.asarray(q['user_weights'])
    need(min(t)>0 and min(w)>=0 and abs(sum(w)-1)<1.e-9 and abs(t.mean()-1)<1.e-9,'admissible multipliers')
    # A diagonal quadratic upper bound tested through the singular value
    # of the weighted steering operator. The phases have unit modulus.
    B=A*np.sqrt(w[:,None]/t)
    sigma=np.linalg.svd(B,compute_uv=False)[0]
    vmax=SNR*sum(t)*sigma**2
    need(abs(vmax-q['upper'])<1.e-8,'stationary upper bound')
    return q['upper']


def compare(inputs=COMM,root=HERE):
    configs=read(inputs/'configurations.json')
    bank=ordering(configs)
    D=root/'independent'
    envelopes=read(D/'fixed-bounds.json')
    caps={k:bound(k,q)for k,q in envelopes.items()}
    need(set(caps)==set(bank['fixed']),'all envelopes')
    master={};groups={}
    for group in ('fixed','users','splits','map'):
        py=load(group,root/'communications')
        mt=load(group,D/'states')
        need(set(bank[group])==set(py)==set(mt),'common dimensions')
        reports=[]
        for name in bank[group]:
            a,b=py[name],mt[name]
            v=state(name,a);w=state(name,b)
            x,y=a['score'],b['score']
            if group=='fixed':need(max(x,y)<=caps[name]+1.e-8,'compare stationary bound')
            row=dict(case=name,matlab=y,python=x,python_pass=a['certificate']['passed'],
              matlab_pass=b['certificate']['passed'],difference=x-y,absolute=abs(x-y),
              peak_fraction=abs(x-y)/max(x,y),users=len(v),positions=v.shape[1],
              dominant_positions_equal=int(sum(v.argmax(axis=1)==w.argmax(axis=1))),
              max_user_gap=max(abs(v.max(axis=1)-w.max(axis=1))))
            reports.append(row)
            master[name]=row
        groups[group]=dict(count=len(reports),python_wins=sum(t['difference']>EPS for t in reports),
            matlab_wins=sum(t['difference']<-EPS for t in reports),
            same=sum(t['absolute']<=EPS for t in reports),
            both_pass=sum(t['python_pass'] and t['matlab_pass']for t in reports),
            median_abs=float(np.median([t['absolute'] for t in reports])),
            relative_quantiles=np.percentile([t['peak_fraction']for t in reports],[50,90,100]).tolist())
    need(len(master)==859,'physical coverage')
    panels=[];ranks=[]
    for transposed,axis in enumerate(('columns','rows')):
        for c in configs:
            name,base,total=controls(c,transposed)
            a=master[name];b=master[base];t=master[total]
            x,y=a['python'],a['matlab']
            reach=lambda z:min(x,y)>caps[z]+EPS
            rows,cols=c['second']
            panels.append(dict(axes=axis,figure=c['figure'],point=c['point'],users=c['K'],case=name,
                fixed=base,square=total,second_rows=rows,second_cols=cols,first=prod(c['first']),
                cells=prod(c['first'])+prod(c['second']),mobile=prod(c['second']),
                python=x,matlab=y,py_fixed=b['python'],mt_fixed=b['matlab'],
                py_total=t['python'],mt_total=t['matlab'],upper=caps[base],total_upper=caps[total],
                py_ratio=x/b['python'],mt_ratio=y/b['matlab'],minimum=min(x,y),
                both_beat_fixed=max(b['python'],b['matlab'])+EPS<min(x,y),
                both_beat_upper=reach(base),at_least_one=max(x,y)>caps[base]+EPS,
                both_beat_total=reach(total),py_stop=a['python_pass'],mt_stop=a['matlab_pass']))
    for axis in ('columns','rows'):
        for f in (9,10,11):
            for s in ((36,64,100)if f==9 else (64,100,144)if f==10 else (64,)):
                ks=(8,16,32)if f!=11 else tuple(range(2,17,2))
                for k in ks:
                    rs=[q for q in panels if q['axes']==axis and q['figure']==f and q['users']==k and
                                     q['cells'if f==10 else 'first']==s]
                    need(len(rs)==(s if f==9 else int(np.sqrt(s))+2 if f==10 else 6),'panel design count')
                    x=max(rs,key=lambda z:z['python'])
                    y=max(rs,key=lambda z:z['matlab'])
                    ranks.append(dict(axes=axis,figure=f,cells=s,users=k,
                          py_favorite=x['case'],mt_favorite=y['case'],number=len(rs),
                          same=x['case']==y['case'],py_loss=x['python']-y['python'],
                          mt_loss=y['matlab']-x['matlab'],
                          both_upper=sum(z['both_beat_upper']for z in rs),
                          both_total=sum(z['both_beat_total']for z in rs)))
    need(len(panels)==1516 and len(ranks)==52,'both axes')
    movable={z['case']:z for z in panels if z['case']!=z['fixed']}
    need(len(movable)==732,'mobile')
    summary={k:sum(q[k]for q in movable.values())for k in
        ('both_beat_fixed','both_beat_upper','at_least_one')}
    summary['both_pass_above_upper']=sum(q['py_stop']and q['mt_stop']and q['both_beat_upper'] for q in movable.values())
    summary['median_lower_ratio']=float(np.median([q['minimum']/q['upper'] for q in movable.values()]))
    summary['comparisons']={}
    for f in (9,10,11):
        rows=[z for z in panels if z['figure']==f and z['axes']=='columns']
        ks=[z for z in ranks if z['figure']==f and z['axes']=='columns']
        summary['comparisons'][str(f)]=dict(n=len(rows),groups=len(ks),
             above=sum(q['both_beat_upper']for q in rows),total=sum(q['both_beat_total']for q in rows),
             equal=sum(q['same']for q in ks),median_loss=float(np.median([max(q['py_loss'],q['mt_loss'])for q in ks])))
    return dict(groups=groups,summary=summary),dict(states=table(list(master.values())),axes=table(panels),ranks=table(ranks))


if __name__=='__main__':
    q,t=compare()
    same(q,read(HERE/'joint-results.json'))
    for key,x in t.items():tabular(x,HERE/f'joint-{key}.csv')
    print(q['summary'])
