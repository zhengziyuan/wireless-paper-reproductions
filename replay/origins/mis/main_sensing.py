"""Independent reconstruction of sensing panels from feasible phase states.

No ordinates, article graphics, digitized curves or preprint labels are
read here. Geometry is constructed below and compared to the index. The
extra settings contribute only other feasible initial phase pairs.
"""
from itertools import product
import numpy as np
from aperture import HERE,SENSE,read,unpack,need,steering,rays,squared
from sensing import chirp,analytic_schedule,targets,Echo,PITCH,level
from power_design import candidates,inputs,groups,phasor,controls,DB
from sense_grid import cases,KINDS,get
from sense_report import ceiling
from independent_ris import verify,LABELS
from comm_report import table


def config(m,n,a,p,w=30):
    return dict(ms1=[m,m],ms2=[n,n],Kphi=a,Ktheta=p,power_dbm=w)


def grid(f):
    if 2<=f<=6:yield config(20,16,3,3)
    elif f in (7,8):
        for w,n in product(range(15,31,3),range(6,10)):yield config(10,n,2,2,w)
    elif f in (9,10):
        for m,d in product(range(10,15),range(1,5)):yield config(m,m-d,2,2)
    elif f in (11,12):
        first=10 if f==11 else 7
        for m,n in product(range(first,first+6),range(first-2,first+1)):yield config(m,n,2,2)
    elif f in (13,14):
        for a,(n,p)in product(range(2,8),[(17,2),(16,2),(15,2),(16,3)]):yield config(20,n,a,p)
    elif f==15:
        for w in range(15,31,3):yield config(10,8,2,2,w)
    elif f==16:
        for a in range(1,7):yield config(10,8,a,1)
    else:raise ValueError(f)


def index(root=SENSE):
    original=read(root/'settings.json')
    points=original['points']
    cells=[[f,j,points.index(s)]for f in range(2,17)for j,s in enumerate(grid(f))]
    need(cells==original['lookup'] and len(cells)==189 and
         set(range(92))=={i for f,j,i in cells},'figure grid independent reconstruction')
    return cells


def fields(m,x,schedule=None):
    """Direct placement loops. Form the numerator and all unwanted echoes anew."""
    s=m.scene
    a,b=s['ms1'][0],s['ms2'][0]
    p,t=m.angles(x)
    p=p.reshape(a,a);t=t.reshape(b,b)
    y=targets(s)
    A=steering([a,a],rays(*y.T),PITCH,False)
    columns=[]
    for row,col in product(range(a-b+1),repeat=2):
        v=p.copy()
        v[row:row+b,col:col+b]*=t
        need(np.max(abs(abs(v)-1.))<1.e-10,'passivity')
        columns.append(m.eta*np.abs(A@v.ravel())**4)
    power=np.asarray(columns)
    ratio=np.asarray([power[:,j]/(1.+power[:,np.arange(m.k)!=j].sum(axis=1))for j in range(m.k)])
    chosen=np.argmax(ratio,axis=1)if schedule is None else np.asarray(schedule,int)
    need(np.all((chosen>=0)&(chosen<len(columns))),'legal displacements')
    z=10.*np.log10(np.maximum(ratio[np.arange(m.k),chosen],1.e-300))
    return z,chosen


def check(model,r):
    x=phasor(r)
    sol=r['solution'];cert=r['certificate']
    idx=np.asarray(sol['schedule'])
    a=fields(model,x,idx)[0];b=fields(model,x)[0]
    c=model.metrics(x,idx)
    need(max(abs(a-sol['per_target']))<1.e-7 and abs(min(a)-sol['worst'])<1.e-7 and
         max(abs(a-b))<1.e-7 and len(set(idx))==sol['offset_count'],'true score')
    need(max(abs(np.array(c['snr'])-sol['snr']))<1.e-7 and
         max(abs(np.array(c['interference'])-sol['interference']))<1.e-7,'power split')
    y,G=model.gradient(x,idx)
    w=np.asarray(cert['multipliers'])
    g=np.linalg.norm(w@G);d=w@(y-min(y))
    need(np.array_equal(idx,cert['schedule'])and abs(sum(w)-1.)<1.e-8 and min(w)>-1.e-10,'KKT simplex')
    need(max(abs(g-cert['gradient']),abs(d-cert['slack']),abs(min(y)-cert['last']),
         abs(min(a)-min(y)*DB))<1.e-7,'angle derivatives')
    need(cert['passed']==(cert['gradient']<=1.e-5 and cert['slack']<=1.e-6),'branch residual')
    need(min(a)<=ceiling(model)+1.e-7 and abs(model.eta-r['level'])<1.e-16,'physical upper bound')
    if len(set(idx))<model.k:need(min(a)<1.e-8,'one target loses with a reused slot')
    extra=r['curvature']
    if extra is not None:
        st=extra['start']
        need(not st['passed'] and extra['steps']<=extra['cap']==80,'trigger and second-order budget')
        f,B=model.gradient(np.array(extra['before']),np.array(st['schedule']))
        q=np.asarray(st['multipliers'])
        a0=float(min(f)*DB)
        need(max(abs(a0-extra['initial']),abs(np.linalg.norm(q@B)-st['gradient']),
                 abs(q@(f-min(f))-st['slack']))<1.e-7,'first return')
        need(a0>=r['before']-1.e-7 and len(extra['trace'])==extra['steps'],'eligible start')
        for i,e in enumerate(extra['trace']):
            need(e[0]==i and abs(e[1]*DB-a0)<1.e-7 and e[2]>=e[1],'accepted change')
            a0=e[2]*DB
        need(abs(a0-sol['worst'])<1.e-7,'second-order result')
    opposite=next(v for v in KINDS.values()if abs(level(model.scene,v)-model.eta)>1.e-16)
    other=fields(Echo(model.scene,opposite),x,idx)[0]
    need(abs(min(other)-r['other'])<1.e-7,'fixed-phase rescaling')
    if model.offsets>1:
        h=chirp(model.scene)
        y=fields(model,h,analytic_schedule(model.scene))[0]
        z=fields(model,h)[0]
        need(min(a)>=min(z)-1.e-7 and min(z)>=min(y)-1.e-7,'control dominance')
        for name,values in [('analytic',y),('assigned',z)]:
            base=r['controls'][name]
            need(abs(min(values)-base['worst'])<1.e-7 and
                 max(abs(values-base['per_target']))<1.e-7,'closed form')
    else:
        need(r['controls']is None and model.k>1,'no travel')
    return x


def scores(root=SENSE,work=HERE):
    files=inputs(root,work)
    points=files[0]
    power=get(work/'power')
    need(len(power)==len(points)==150,'all cases')
    values={}
    for j,indices in enumerate(groups(points)):
        for tag in KINDS:
            pool={}
            for i in indices:
                for kind,(x,dB)in candidates(files,i,tag).items():pool[i,kind]=x
            last=None
            for i in indices:
                r=power[i];s=points[i]
                need(r['index']==i and r['group']==j and r['scene']==s,'configuration id')
                row=r['designs'][tag]
                m=Echo(s,KINDS[tag])
                x=check(m,row)
                trial={k:m.metrics(a)['worst']for k,a in pool.items()}
                local={k:v for (h,k),v in trial.items()if h==i}
                need(set(local)==set(row['local']) and
                     max(abs(v-row['local'][k])for k,v in local.items())<1.e-7,'per-cell input')
                peak=max(trial.values())
                need(len(pool)==row['available'] and abs(trial[tuple(row['origin'])]-peak)<1.e-7 and
                     abs(peak-row['before'])<1.e-7 and row['steps']<=row['cap'],'seed choice')
                y=row['solution']['worst']
                need(y+1.e-7>=peak and (last is None or y+1.e-7>=last),'power sweep')
                last=y;pool[i,'forward']=x
                controls=row['controls'];c=row['certificate']
                b=row['local'];extra=row['curvature']
                values[i,tag]=dict(index=i,scale=tag,m=s['ms1'][0],n=s['ms2'][0],power_dBm=s['power_dbm'],
                    azimuths=s['Kphi'],polar=s['Ktheta'],targets=m.k,slots=m.offsets,
                    used=row['solution']['offset_count'],coefficient=m.eta,python_dB=b['python'],
                    matlab_dB=b['matlab'],matched_dB=b.get('match'),continued_dB=b.get('extra'),
                    curved_dB=b.get('curved'),geometric_dB=controls['analytic']['worst']if controls else None,
                    reassigned_dB=controls['assigned']['worst']if controls else None,
                    source_index=row['origin'][0],source=row['origin'][1],initial_dB=row['before'],
                    calls=row['calls'],steps=row['steps'],exit=row['reason'],
                    first_return_dB=extra['initial']if extra else y,
                    curvature_steps=extra['steps']if extra else 0,curvature_calls=extra['calls']if extra else 0,
                    curvature_exit=extra['reason']if extra else None,optimized_dB=y,
                    rescaled_dB=row['other'],ceiling_dB=ceiling(m),stationary=c['passed'],
                    gradient=c['gradient'],slack=c['slack'])
    need(len(values)==300,'one corrected value per setting and echo law')
    return values

def ris_tables(root=SENSE,work=HERE):
    data={}
    for lab,prefix in [('archive','ris'),('single_PRI','pulse')]:
        t=verify(read(work/(prefix+'-records.json')),root,KINDS[lab])
        need(len(t)==36 and all(w['incidence']==1 for w in t),'RIS geometry with illumination')
        for v in t:
            ix=(lab,v['figure'],v['point'],v['bits'])
            need(ix not in data and v['best']<=v['upper']+1.e-7,'RIS feasible envelope')
            data[ix]=v
    return data


def panels(root=SENSE,work=HERE):
    cells=index(root)
    data=scores(root,work);ris=ris_tables(root,work)
    output={}
    for f,j,i in cells:
        if f<=6:continue
        for tag in KINDS:
            r=data[i,tag]
            special=f in (8,10,14)
            field='geometric_dB' if special else 'optimized_dB'
            entries=dict(figure=f,point=j,**r,design='geometric' if special else 'optimized',
                      value_dB=r[field])
            if special:
                # Author-designated reference groups retain their identity
                # even if the new numerical ranking changes.
                chosen=(f==8 and r['n']==6 or f==10 and r['m']-r['n']==4
                       or f==14 and r['n']==16 and r['polar']==3)
                entries['reference_dB']=r['optimized_dB'] if chosen else None
            if special and r[field]is None:
                need(r['m']==r['n'],'singular case must be immobile')
                entries['design']='stationary-aperture'
                entries['value_dB']=r['optimized_dB']
            if f>=15:
                for bits in LABELS:
                    g=ris[tag,f,j,bits]
                    need(g['index']==i and r['m']==10 and r['n']==8,'same target set and power')
                    k='ris_'+(str(bits)+'bit'if bits else 'continuous')
                    for name in ('best','upper','rounded'):entries[k+'_'+name+'_dB']=g[name]
            output.setdefault(f,[]).append(entries)
    need(sum(len(z)for z in output.values())==368,'all sweeps')
    for f,size in ((8,6),(10,5),(14,6)):
        computed={(r['scale'],r['index']):r['value_dB'] for r in output[f-1]}
        targets=[r for r in output[f] if r['reference_dB'] is not None]
        need(len(targets)==2*size and all(r['reference_dB']==computed[r['scale'],r['index']]
             for r in targets),'paired reference group')
    return output,[data[k]for k in sorted(data)]


def describe(values):
    report={}
    for tag in KINDS:
        rows=[r for r in values if r['scale']==tag]
        movable=[r for r in rows if r['slots']>1]
        match=[r['matched_dB']-max(r['python_dB'],r['matlab_dB'])for r in movable]
        gain=[r['optimized_dB']-r['geometric_dB']for r in movable]
        report[tag]=dict(configurations=len(rows),stopped=sum(r['stationary']for r in rows),
            improved=sum(r['optimized_dB']>max(r['python_dB'],r['matlab_dB'])+1.e-6 for r in rows),
            shifted=sum(r['source_index']!=r['index']for r in rows),
            unavailable_chirp=len(rows)-len(movable),changed_slot=sum(r['reassigned_dB']>r['geometric_dB']+1.e-6 for r in movable),
            matched_better=sum(g>1.e-6 for g in match),matched_worse=sum(g< -1.e-6 for g in match),
            match_margin=np.quantile(match,[0,.5,1]).tolist(),gain=np.quantile(gain,[0,.5,1]).tolist(),
            gradient=max(r['gradient']for r in rows),slack=max(r['slack']for r in rows))
    return report


if __name__=='__main__':
    from compare import tabular
    data,values=panels()
    tabular(table(values),HERE/'power-summary.csv')
    for f,w in data.items():tabular(table(w),HERE/'figures'/f'echo-{f:02d}.csv')
    print(describe(values))

