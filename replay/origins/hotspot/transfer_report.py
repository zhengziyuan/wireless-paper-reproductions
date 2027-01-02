"""Compare physical units, feed locations and array geometry on paired draws."""
from pathlib import Path
import numpy as np
from check_bank import FOLDER,read,rows
from channel_tables import export,series
from transfer import grid
from instant_study import stats
from channel import need

HERE=Path(__file__).resolve().parent
REF=HERE.parents[1]/'strict/validation/hotspot-instantaneous-20261229'
OUT=HERE/'transferred'
MAT=HERE/'physical-native'
PANEL=('Direct','Random','AO20','Trust','Alternating')
ALL=(*PANEL,'Joint','Normalized')


def token(panel,index):
    if panel=='9' and index==7:return grid().index(('8a',4))
    if panel=='scale' and index==7:return None
    return grid().index((panel,index))


def settings():
    return grid()[:29]+[(p,i)for p in ('9','wide','scale')for i in range(1,8)]


def columns(panel,index,archive=FOLDER,folder=OUT):
    case=token(panel,index)
    if case is None:
        a,b,_=rows('4a',6,archive)
        y=series(a,b)
        return {k:y[k]for k in ALL if k in y}
    r=read(folder/f'case-{case:02d}.json')
    return {k:np.array(v)for k,v in r['raw'].items()}


def points(panel,index,ref,y):
    row=ref.get(panel)
    axis=index*3 if panel in ('8a','8b')else index if panel in ('4a','4b','scale')else 4000*index
    label='users' if panel in ('4a','4b')else 'dB' if panel in ('8a','8b')else 'area index' if panel=='scale'else 'elements per cell'
    out=[]
    for k in ALL:
        if k not in y:continue
        v=stats(y[k])
        old=delta=band=None
        if row and k in PANEL:
            old=row['values'][PANEL.index(k)][row['x'].index(axis)]
            delta=v['mean']-old
            band=abs(delta)<=row['four_pixel_increment']
        out.append(dict(panel=panel,index=index,key=token(panel,index),x=axis,unit=label,method=k,
            n=len(y[k]),average=v['mean'],SE=v['se'],P10=v['quantiles'][0],P50=v['quantiles'][1],
            P90=v['quantiles'][2],published=old,difference=delta,inside=band))
    return out


def pair(panel,index,group,a,b,d):
    s=stats(d)
    m=s['mean'];v=s['se']
    return dict(panel=panel,index=index,comparison=group,a=a,b=b,n=len(d),mean=m,SE=v,
        low=m-1.96*v,high=m+1.96*v,better=int(sum(d>1.e-7)),worse=int(sum(d< -1.e-7)))


def link_effects(panel,index,y,folder=OUT,archive=FOLDER):
    out=[]
    for k,m in [('Random','Direct'),('Trust','Random'),('AO20','Random'),('Alternating','AO20'),
                ('Alternating','Trust'),('Joint','Direct'),('Joint','Alternating'),('Normalized','Trust')]:
        if k in y:
            out.append(pair(panel,index,'method',k,m,y[k]-y[m]))
    # The aperture families below have 1,000 admissions per configuration.
    if panel=='9':
        u=columns('wide',index,archive,folder)
        v=columns('scale',index,archive,folder)
        old1,old2,_=rows('9',index,archive)
        old=series(old1,old2)
        for k in (*PANEL,'Joint'):
            need(y[k].shape==v[k].shape==u[k].shape==old[k].shape==(1000,),'sample alignment')
            out.append(pair(panel,index,k,'wide','cluster',u[k]-y[k]))
            out.append(pair(panel,index,k,'scale','20 cells',v[k]-old[k]))
            out.append(pair(panel,index,k,'wide','scale',u[k]-v[k]))
    return out


def distributions(ref,labels,folder=OUT):
    panel5=[];panel6=[];panel7=[];panel2=[]
    q=read(folder/'case-11.json')
    c5=ref['5'];c6=ref['6'];c2=ref['2']
    x=read(folder/'users-11.json')
    for k in ALL:
        src=k in PANEL
        v=np.array(q['raw'][k])
        for j,p in enumerate(c5['probabilities']):
            quantile=float(np.quantile(v,p,method='inverted_cdf'))
            value=c5['quantiles'][PANEL.index(k)][j]if src else None
            panel5.append(dict(method=k,p=p,estimate=quantile,reading=value,
                delta=quantile-value if src else None))
        users=np.array(x[k])
        for j in range(6):
            r=stats(users[:,j])
            value=c6['values'][PANEL.index(k)][j]if src else None
            panel6.append(dict(method=k,user=j+1,estimate=r['mean'],SE=r['se'],
                silent=float(np.mean(users[:,j]<1.e-7)),reading=value,
                delta=r['mean']-value if src else None))
        if k in ('Direct','Random','Alternating','Joint'):
            path=q['methods'][k]['mean_path']
            for n in c2['x']:
                index=('Direct','Random','Alternating')
                score=c2['values'][index.index(k)][c2['x'].index(n)]if k in index else None
                estimate=path[n]if n<len(path)else None
                panel2.append(dict(method=k,step=n,estimate=estimate,reading=score,
                    delta=estimate-score if score is not None and estimate is not None else None))
    methods7=('Direct','Random','Alternating','Trust')
    for case,db in [(5,10),(11,20)]:
        users=read(folder/f'users-{case:02d}.json')
        for panel,g in labels.items():
            mapping='file' if g['file_db']==db else 'caption'
            need(g[mapping+'_db']==db,'assignment')
            for k in ALL:
                source=k in methods7
                matrix=np.asarray(users[k])
                s=stats(matrix.mean(axis=1))
                for j,p in enumerate(g['probabilities']):
                    quantile=float(np.quantile(matrix,p,method='inverted_cdf'))
                    value=g['quantiles'][methods7.index(k)][j]if source else None
                    mean=g['means'][methods7.index(k)]if source else None
                    panel7.append(dict(panel=panel,mapping=mapping,db=db,method=k,mean=s['mean'],SE=s['se'],
                       legend=mean,probability=p,estimate=quantile,reading=value,
                       delta=quantile-value if source else None))
    return dict(path=panel2,quantiles=panel5,users=panel6,assignments=panel7)


def vector(x):
    return np.array(x).ravel()


def cross(i,q,z):
    desc=q['description'];m=z['profile']
    need((z['panel'],z['index'])==('physical-'+q['panel'],q['index']),'panel')
    need(desc['source_layout']==m['layout'] and (m['U'],m['M'])==(desc['users'],desc['cells']),'shape')
    for k in ['threshold','watts','ratio','amplitude']:
        need(abs(m[k]-desc[k])<1.e-10,k)
    lost=q['admission']['excluded']
    need(vector(z['excluded']).tolist()==lost and vector(z['admitted']).tolist()==[n for n in range(1000)if n not in lost],
         'channel IDs')
    n=len(z['admitted'])
    need(z['screen']['count']==n and z['screen']['slack']>0. and z['screen']['protected_error']<1.e-8,'bounds')
    out=[]
    for k in ALL:
        if k not in q['raw']:continue
        y=np.array(q['raw'][k])
        g1=g2=c1=c2=u1=u2=v1=v2=None
        if k=='AO20':
            t=vector(z['Alternating']['AO20'])
            p=r=gap=ang=margin=power=block=cap=passed=error=None
        else:
            b=q['methods'][k]
            a=z[k]
            t=vector(a['rates'])
            h=vector(a['mean_path'])
            need(len(h)==(101 if k=='Alternating'else 601) and min(np.diff(h))>=-1.e-9 and
                 abs(h[-1]-np.mean(t))<1.e-8,'path')
            need(abs(sum(vector(a['mean_user']))-np.mean(t))<1.e-7,'user means')
            for rec in (a,b):
                passed=a['pass']if rec is a else b['stops']
                failed=vector(a['failed'])if rec is a else vector(b['limited']+b['blocked'])
                need(passed+len(failed)==n and set(vector(rec['blocked']))<=set(failed)<=set(z['admitted']),'status')
                if passed==n:need(max(rec['gap'],rec['angle'])<=1.001e-5,'residual')
            margin=min(a['min_margin'],b['min_margin'])
            power=max(a['max_power'],b['max_error'])
            error=a['max_return_error']
            need(margin>-1.e-8 and power<1.e-7 and error<1.e-7,'downlink checks')
            p=b['stops'];r=a['pass']
            gap=max(b['gap'],a['gap'])
            # The active solver holds a two-stage phase fixed. Its zero
            # angle field does not test the phase-design objective.
            ang=max(b['angle'],a['angle']) if k in ('Alternating','Joint') else None
            if k in ('Trust','Normalized'):
                x1,x2=b['phase'],a['phase']
                g1,g2=x1['max_norm'],x2['gradient']
                c1,c2=x1['curvature'],x2['curvature']
                u1,u2=x1['active_pass'],a['active_pass']
                v1,v2=x1['phase_pass'],x2['passed']
                for joint,active,phase,gradient,curvature in ((p,u1,v1,g1,c1),(r,u2,v2,g2,c2)):
                    need(max(0,active+phase-n)<=joint<=min(active,phase)<=n,'active and phase counts')
                    need(np.isfinite([gradient,curvature]).all()and gradient>=0.,'phase diagnostics')
                    if phase==n:need(max(gradient,curvature)<=1.001e-6,'phase threshold')
            block=len(b['blocked']);cap=len(vector(a['blocked']))
        need(y.shape==t.shape==(n,) and min(t)>=0.,'downlink returns')
        d=t-y
        st=stats(d)
        out.append(dict(case=i,panel=q['panel'],index=q['index'],method=k,n=n,
                python=y.mean(),matlab=t.mean(),delta=st['mean'],paired_SE=st['se'],absolute=np.mean(abs(d)),
                peak=max(abs(d)),near=int(sum(abs(d)<=1.e-5)),separated=int(sum(abs(d)>.1)),
                python_pass=p,matlab_pass=r,python_blocked=block,matlab_blocked=cap,share_gap=gap,angle_norm=ang,
                python_phase_max_norm=g1,matlab_phase_max_norm=g2,
                python_max_curvature=c1,matlab_max_curvature=c2,python_phase_pass=v1,matlab_phase_pass=v2,
                python_active_pass=u1,matlab_active_pass=u2,
                worst_margin=margin,power_error=power,downlink_error=error,
                python_time=q['seconds'].get(k),matlab_time=z[k]['seconds']if k!='AO20'else None))
    return out



def aggregate(cols,tag):
    restrict=[r for r in cols if r['method']==tag]
    need(len(restrict)==(42 if tag=='Normalized' else 48),'case count')
    q=dict(cases=len(restrict),channels=sum(t['n']for t in restrict),near=sum(t['near']for t in restrict),
           separated=sum(t['separated']for t in restrict),peak=max(t['peak']for t in restrict),
           worst_mean=max(abs(t['delta'])for t in restrict))
    if tag!='AO20':
        q.update(python=sum(t['python_pass']for t in restrict),matlab=sum(t['matlab_pass']for t in restrict),
             max_power=max(t['power_error']for t in restrict),minimum=min(t['worst_margin']for t in restrict),
             max_downlink=max(t['downlink_error']for t in restrict))
    return q


def produce(ref=REF,folder=OUT,archive=FOLDER,matlab=MAT):
    data=read(ref/'reference.json')['readings']
    axis=[];paired=[];audit=[]
    for p,i in settings():
        vals=columns(p,i,archive,folder)
        axis.extend(points(p,i,data,vals))
        paired.extend(link_effects(p,i,vals,folder,archive))
    for k,(p,i)in enumerate(grid()):
        q=read(folder/f'case-{k:02d}.json')
        z=read(matlab/f'mt-{k:02d}.json')
        need((p,i)==(q['panel'],q['index']),'profile order')
        audit.extend(cross(k,q,z))
    main=[r for r in axis if r['inside'] is not None]
    need(len(axis)==343 and len(main)==180 and len(audit)==330,'label count')
    summary={}
    for p in ('4a','4b','8a','8b','9'):
        entries=[r for r in main if r['panel']==p]
        dist=[abs(v['difference'])for v in entries]
        summary[p]=dict(n=len(entries),inside=sum(t['inside'] for t in entries),MAE=sum(dist)/len(dist),
            maximum=max(dist))
    diffs={}
    for first,second in [('Joint','Direct'),('Joint','Alternating'),('Alternating','Trust'),('Normalized','Trust')]:
        vals=[v for v in paired if v['a']==first and v['b']==second and v['panel']not in ('wide','scale')and
              (v['panel'],v['index'])!=('9',7)]
        need(len(vals)==35,'no duplication')
        diffs[first+'-'+second]=dict(cases=len(vals),improved=sum(t['mean']>1.e-7 for t in vals),
            better=sum(t['better'] for t in vals),worse=sum(t['worse']for t in vals),
            minimum=min(t['mean']for t in vals),maximum=max(t['mean']for t in vals),
            low_positive=sum(t['low']>0 for t in vals))
    tables=dict(rates=axis,paired=paired,comparison=audit,
                **distributions(data,read(ref/'user-readings.json'),folder))
    return dict(summary=dict(labels=summary,contrasts=diffs,agreement={k:aggregate(audit,k)for k in ALL}),
         tables={k:export(v)for k,v in tables.items()})


if __name__=='__main__':
    result=produce()
    need(read(HERE/'transfer-summary.json')==result['summary'],'aggregate')
    for k,t in result['tables'].items():
        need((HERE/f'transfer-{k}.csv').read_text('utf8')==t,k)
    print(result['summary'])

