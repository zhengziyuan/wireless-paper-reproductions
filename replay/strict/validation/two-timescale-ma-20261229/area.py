"""Full area and user-count comparisons at the original, fixed labels."""
from pathlib import Path
import math
import json
import statistics
import numpy as np
from power import METHODS

HERE = Path(__file__).resolve().parent
COUNT = {9:1800, 10:1800, 12:1200}
RELEASED = (9, 10, 12)
LANG = ['python','matlab']
FIELDS = ['sweeps','count','first_stop_misses','last','objectives','minimum_increment','minimum_slack',
          'objective_error','identity_error','saved_misses','gaps','primal','gap_ratio','primal_ratio',
          'power_error','max_leak_error','sample_error','mean_error']


def need(x, msg):
    if not x:
        raise ValueError(msg)


def read(p):
    return json.loads(p.read_text(encoding='utf8'))


def setting(f, i):
    if type(f)!=int or f not in COUNT or type(i)!=int or not 0<=i<COUNT[f]:
        raise ValueError('ordinal or figure')
    slot, g=divmod(i,100)
    if f==12:
        n,m=(6,slot+1) if slot<5 else (8,slot-4)
        A=2.
        k=6
        point=m
    else:
        n=6 if f==9 else 4
        m=n-1
        point=A=(5+slot%9)/10
        k=6 if slot<9 else 100
    return dict(figure=f,realization=g,N=n,M=m,point=point,power=1.,A=A,kappa=k)


def anchor(f,i):
    setting(f,i)
    if f==12:
        return (9,i%100) if 400<=i<500 else (f,i)
    return f,900*(i//900)+i%100


def dimensions(meta):
    return [meta[k] for k in ('N','M','realization','kappa','power')]


def relative_label(f, j, slot):
    point=setting(f,slot*100)
    if f==12:
        return (f"{METHODS[j]} N={point['N']}",point['M']-1) if j<4 else (None,None)
    return (f"{METHODS[j]}:kappa{point['kappa']}",slot%9) if j<2 else (None,None)


def source(f, raw):
    need(int(raw['figure'])==f and raw['paper_id']=='two-timescale-ma','reference identity')
    entries=raw['curves']
    lookup={r['label']:r for r in entries}
    need(len(lookup)==len(entries)==(8 if f==12 else 4),'reference series')
    values=[]
    for slot in range(COUNT[f]//100):
        meta=setting(f,slot*100)
        row=[]
        for j in range(5):
            label,i=relative_label(f,j,slot)
            if label is None:
                row.append(None)
                continue
            need(label in lookup,'published name')
            q=lookup[label]
            need(q['original_kappa']==meta['kappa'],'published factor')
            if f==12:
                need(q['original_N']==meta['N'] and q['original_M']==list(range(1,meta['N'])),'published array')
            else:
                need(raw['actual_original_N']==meta['N'] and raw['actual_original_M']==meta['M'],'published antenna count')
                need(q['original_scheme']==METHODS[j],'published method')
            need(len(q['x'])==len(q['y'])==(meta['N']-1 if f==12 else 9),'source series length')
            need(abs(q['x'][i]-meta['point'])<=1e-4 and math.isfinite(q['y'][i]),'published abscissa or rate')
            row.append(q['y'][i])
        values.append(row)
    return values

def expected_parent(f,i):
    meta=setting(f,i)
    g=i%100
    if meta['kappa']==100:
        return f-2,800+g
    if f==9 or f==12 and 400<=i<500:
        return 6,700+g
    if f==10 and i<800:
        return 10,800+g
    return None


def validate_origin(f,i,tags):
    need(len(tags)==2,'both lanes')
    for lane,(mask,other,ordinal) in enumerate(tags):
        need(type(mask) is int and mask in range(4),'reuse mask')
        if mask:
            need(expected_parent(f,i)==(other,ordinal),'same factor, geometry and region')
            if lane==0:
                need(f==9 and i>=1620 or f==10 and i>0,'original Python file has priority')
        else:
            need((other,ordinal)==(0,0),'empty reuse tag')


def valid_shape(values,shape):
    v=np.asarray(values)
    need(v.shape==shape and np.isfinite(v).all(),'finite record fields')
    return v


def verify_fixed(key,record):
    meta=setting(*key)
    need(record['ordinal']==key[1] and record['dimensions']==dimensions(meta),'anchor dimensions')
    need(record['scheme'] in ('independent_python_vs_matlab','recomputed_both'),'fixed evaluator')
    mu=valid_shape(record['means'],(2,3))
    cross=valid_shape(record['maximum_difference'],(3,))
    need((abs(mu[0]-mu[1])<=cross+1e-10).all(),'fixed mean error bound')
    need(np.all(mu>=0) and np.all(cross>=0),'nonnegative fixed data')
    e=valid_shape(record['sample_error'],(3,))
    m=valid_shape(record['mean_error'],(3,))
    need((e>=0).all() and (m>=0).all() and np.all(m<=e+1e-10),'rate error bounds')
    d=record['summary']
    need(1<=d['longest']<=1500 and 2000<=d['steps']<=3000000,'fixed iteration counts')
    good=(d['caps']==0 and d['power_excess']<=1e-6 and d['decrease']<=1e-6 and d['complementarity']<=1e-6
          and max(e)<=1e-8 and max(m)<=1e-9 and max(cross)<=1e-8)
    need(bool(good)==record['numerical_pass'],'fixed result flag')
    return mu,cross


def pack(v):
    return [v['ordinal'], v['input_fingerprint'], v['origin'], v['means'], v['cross'], v['old_fixed_error'],
            v['positions'], [v['stats'][k] for k in FIELDS], v['pass_own']]


def check_case(f,i,row,base):
    idx,fp,tags,mu,cross,diff,x,t,passed=row
    need(type(idx) is int and idx==i,'missing or duplicate case')
    need(len(fp)==64 and set(fp)<=set('0123456789abcdef'),'input identity')
    meta=setting(f,i)
    n=meta['N']
    key=anchor(f,i)
    need(dimensions(setting(*key))==dimensions(meta),'reuse dimensions')
    need(base['dimensions']==dimensions(meta),'anchor setting')
    if (f,i)==key:
        need(base['input_fingerprint']==fp,'fixed input identity')
    validate_origin(f,i,tags)
    error=valid_shape(diff,(3,))
    rates=valid_shape(mu,(2,5))
    d=valid_shape(cross,(5,))
    need(min(d)>=0 and min(error)>=0 and rates.min()>=0,'rate sign')
    need(np.all(abs(rates[0]-rates[1])<=d+1e-10),'paired mean bound')
    need(np.all(abs(rates[0,2:]-base['means'][0])<=error+1e-10),'old Python fixed means')
    need(np.array_equal(rates[1,2:],base['means'][1]),'native fixed means')
    need(np.max(abs(d[2:]-base['maximum_difference']-error))<1e-10,'fixed vector bound')
    p=valid_shape(x,(2,2,n,2))
    need(np.all(abs(p)<=meta['A']*np.array([1,n/4])+1e-6),'motion region')
    sep=np.linalg.norm(p[:,:,:,None,:]-p[:,:,None,:,:],axis=-1)+np.eye(n)
    need(sep.min()>=.5-1e-6,'minimum spacing')
    s=dict(zip(FIELDS,t,strict=True))
    for v in s.values():
        if isinstance(v,list):
            valid_shape(v,(4,))
        else:
            need(math.isfinite(v),'finite numerical diagnostics')
    need(all(type(q)==int and 1<=q<=10000 for q in s['sweeps']),'sweep budget')
    need(n*sum(s['sweeps'])==s['count'],'number of moves')
    need(all(y>0 for y in s['objectives']),'terminal objective')
    for q in ('first_stop_misses','gaps','primal','saved_misses'):
        need(type(s[q])==int and s[q]>=0,'failure count')
    for a,b in [('gap_ratio','gaps'),('primal_ratio','primal')]:
        need((s[a]>1)==(s[b]>0),'certificate counts')
    own=(not any(s[k] for k in ['first_stop_misses','gaps','primal','saved_misses'])
         and max(s['last'])<5e-5 and s['minimum_increment']>=-1e-6 and s['minimum_slack']>=-1e-6
         and s['objective_error']<1e-8 and s['identity_error']<=1e-8 and s['power_error']<1e-8
         and s['max_leak_error']<1e-9 and s['sample_error']<1e-8 and s['mean_error']<1e-9
         and base['numerical_pass'] and max(error)<=1e-8)
    need(bool(own)==passed,'numerical result flag')
    return s, rates, float(np.max(abs(p[0]-p[1])))


def aggregate(f,rows,bases,raw):
    need(len(rows)==COUNT[f],'setting count')
    need(set(bases)=={anchor(f,i) for i in range(COUNT[f])},'fixed key set')
    for key,b in bases.items():
        verify_fixed(key,b)
    ref=source(f,raw)
    cases=[]
    samples=[]
    positions=[]
    carried=[0,0]
    for i,row in enumerate(rows):
        q,r,gap=check_case(f,i,row,bases[anchor(f,i)])
        for j,t in enumerate(row[2]):
            carried[j]+=t[0].bit_count()
        cases.append(q)
        samples.append(r)
        positions.append(gap)
    values=np.array(samples).reshape(-1,100,2,5)
    table=[]
    for slot,block in enumerate(values):
        meta=setting(f,slot*100)
        for j,method in enumerate(METHODS):
            y=ref[slot][j]
            for l,language in enumerate(LANG):
                v=block[:,l,j].tolist()
                mu=math.fsum(v)/100
                table.append(dict(slot=slot,N=meta['N'],M=meta['M'],point=meta['point'],kappa=meta['kappa'],
                   method=method,language=language,mean=mu,se=statistics.stdev(v)/10,
                   reference=y,signed=mu-y if y is not None else None))
    eps={}
    for language in LANG:
        published=[r for r in table if r['language']==language and r['signed'] is not None]
        need(len(published)==(48 if f==12 else 36),'number of published reference points')
        worst=max(published,key=lambda r:abs(r['signed']))
        eps[language]=dict(count=len(published),mean_absolute_error=statistics.fmean(abs(t['signed']) for t in published),
                  maximum_absolute_error=abs(worst['signed']),worst=worst)
    prev=[1620 if f==9 else 1 if f==10 else 1040,1 if f==10 else 0]
    stats=dict(figure=f,paired_geometries=len(cases),mobile_samples=4000*len(cases),
       fixed_keys=len(bases),fixed_samples=6000*len(bases),
       earlier_paired_input_designs_by_lane=[2*v for v in prev],wider_designs_by_lane=carried,
       fresh_designs_by_lane=[2*len(cases)-2*p-c for p,c in zip(prev,carried)],
       fixed_caps=sum(b['summary']['caps'] for b in bases.values()),
       max_fixed_error=max(max(b['sample_error']) for b in bases.values()),
       max_fixed_qt_length=max(b['summary']['longest'] for b in bases.values()),
       fixed_steps=sum(b['summary']['steps'] for b in bases.values()),
       max_old_fixed_error=max(max(v[5]) for v in rows), max_position_difference=max(positions),
       mean_gaps_by_method=abs(values[:,:,0]-values[:,:,1]).max(axis=(0,1)).tolist(),
       draw_gap_bounds_by_method=np.max([r[4] for r in rows],axis=0).tolist(),
       counters={k:sum(t[k] for t in cases) for k in ('count','first_stop_misses','saved_misses','gaps','primal')},
       minima={k:min(t[k] for t in cases) for k in ('minimum_increment','minimum_slack')},
       maxima={k:max(t[k] for t in cases) for k in FIELDS[7:] if k not in ('saved_misses','gaps','primal')},
       most_sweeps=max(max(t['sweeps']) for t in cases),
       numerical_misses=[r[0] for r in rows if not r[-1]],graphic_errors=eps,paper_pass=False)
    return stats,table


def consistent(observed, saved):
    if isinstance(observed,dict):
        need(isinstance(saved,dict) and observed.keys()==saved.keys(),'summary fields')
        for key in observed:
            consistent(observed[key],saved[key])
    elif isinstance(observed,list):
        for a,b in zip(observed,saved,strict=True):
            consistent(a,b)
    elif isinstance(saved,float) or isinstance(observed,float):
        need(abs(observed-saved)<=1e-10,'saved value')
    else:
        need(observed==saved,'saved count or label')


def directory(f):
    return HERE/f'fig{f:02d}'


def load_blocks(f):
    out=[]
    for ix in range(0,COUNT[f],50):
        block=read(directory(f)/f'area-{ix:04d}.json')
        need(len(block)==50,'geometry block')
        out.extend(block)
    return out


def blocks(f):
    ids={anchor(f,i) for i in range(COUNT[f])}
    data={}
    for a,b in sorted(ids):
        if b%50==0:
            z=read(directory(a)/f'fixed-{b:04d}.json')
            need(len(z)==50,'anchor block')
            for i,item in enumerate(z,b):
                need(item['ordinal']==i,'anchor index')
                data[(a,i)]=item
    need(set(data)==ids,'anchor key list')
    return data


def verify(f):
    root=directory(f)
    out,table=aggregate(f,load_blocks(f),blocks(f),read(root/'area-source.json'))
    consistent(out,read(root/'area-checks.json'))
    consistent(table,read(root/'area-means.json'))
    return out


if __name__=='__main__':
    for fig in RELEASED:
        d=verify(fig)
        print('Figure',fig,d['paired_geometries'],'paired cases,',d['fixed_keys'],'distinct fixed inputs,',
              d['numerical_misses'],'local misses, largest graphic disagreement',
              d['graphic_errors']['matlab']['maximum_absolute_error'])

