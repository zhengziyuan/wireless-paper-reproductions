"""Audit all 711 ordered visits, position budgets and numerical certificates."""
from route import (HOME,np,need,json,tables,length,geometry,feasible,
                   LIMIT,MULTIPLES,EPS,tests)
from compare import same,tabular
from main_communication import csv_text
from chartformat import Canvas,rectangle,GREEN,ORANGE,MUTED,INK,BG


def records(folder=HOME):
    return [r for tag in ('map','splits','users')
            for f in sorted((folder/'cases').glob(tag+'-*.json'))
            for r in json.loads(f.read_bytes())]


def check(row,meta,a):
    for k,v in meta.items():same(v,row[k],k)
    k,h,w=a.shape
    d=geometry(a)
    f=a.reshape(k,-1)
    best=f.max(1)
    free=float(best.min())
    same(row['free'],free)
    trip=2*(h+w-2)
    need(row['points']==list(MULTIPLES)and row['trip']==trip,'distances')
    # Tied powers can give a different argmax on another math library.
    witness=np.array(row['direct'])
    same(f[np.arange(k),witness].tolist(),best.tolist(),'strongest stop powers')
    need(length(witness,d)==row['naive'],'strongest stops')
    target=np.array(row['values'])
    costs=np.array(row['costs'])
    limits=trip*np.array(MULTIPLES)
    goals=np.array([free-1.e-8,.95*free,row['ceiling']+EPS])
    lower=feasible(a,np.r_[target-1.e-9,goals-1.e-9])
    upper=feasible(a,np.r_[target+1.e-9,goals+1.e-9])
    count=len(target)
    need(count==len(limits)and np.all(lower[:count]<=costs)and np.all(costs<=limits)
          and np.all(limits<upper[:count]) and (np.diff(target)>=0.).all(),'budget bracket')
    route_costs=np.array([price if price>=0 else LIMIT for price in row['goals']])
    need(np.all(lower[count:]<=route_costs)and np.all(route_costs<=upper[count:]),'motion bracket')
    need(0<=row['goals'][1]<=row['goals'][0]<=row['naive'],'goal order')
    for i,(route,value,cost)in enumerate(zip(row['routes']+row['paths'],
           np.r_[target,goals],np.r_[costs,route_costs],strict=True)):
        if cost==LIMIT:
            need(i==count+2 and route==[-1]*k,'impossible upper target')
            continue
        need(len(route)==k and all(type(x)is int and 0<=x<h*w for x in route),'ordered visit')
        need(length(route,d)==cost and not cost%2,'return to the corner')
        v=f[np.arange(k),route].min()
        need(v>=value-1.e-8 and (i>=count or abs(v-value)<1.e-8),'physical score')


def entry(z):
    out={k:z[k]for k in ('figure','point','code','K','source','first','compare','ceiling',
                         'free','trip','naive')}
    out.update(full=z['goals'][0],p95=z['goals'][1],above=z['goals'][2])
    for n,q,c in zip(z['points'],z['values'],z['costs'],strict=True):
        out[f'snr_{n}']=float(q)
        out[f'travel_{n}']=c
    return out


def counts(rows):
    parts=[]
    for f,n in ((9,591),(10,72),(11,48)):
        sub=[z for z in rows if z['figure']==f]
        need(len(sub)==n,'figure size')
        for j in MULTIPLES:
            a=sum(z[f'snr_{j}']>=.95*z['free']for z in sub)
            b=sum(z[f'snr_{j}']>=z['ceiling']+EPS for z in sub)
            need(a==sum(z['p95']<=j*z['trip']for z in sub)
                and b==sum(0<=z['above']<=j*z['trip']for z in sub),'attained counts')
            parts.append(dict(figure=f,points=n,trips=j,retained=a,certified=b,
                original=sum(z['full']<=j*z['trip']for z in sub),
                better=sum(z[f'snr_{j}']>z['compare']+EPS for z in sub)))
    return parts


def picture(data):
    c=Canvas(1320,655,'Movement budget   /   Can the surface reach each user in turn?',
         'Ascending azimuth, with a return to the corner     •     Phases fixed at the main design     •     Counts include every movable setting')
    for x,col,txt in [(35,GREEN,'At least 95% of unrestricted SNR'),(410,ORANGE,'Above the stationary upper bound')]:
        rectangle(c,x,99,16,16,col)
        c.label(x+27,113,txt,16,col,bold=True)
    for q,(title,ref)in enumerate([('Fig. 9   /   Shape sweep','Same first layer'),
          ('Fig. 10   /   Element splits','Same total element count'),('Fig. 11   /   User count','Same first layer')]):
        rows=data[q*6:(q+1)*6]
        left=54+433*q
        span=368
        bottom=445
        top=222
        n=rows[0]['points']
        c.label(left,162,title,19,INK,bold=True)
        c.label(left,188,f'{n} settings   ·   {ref}',15,MUTED)
        for f in (0,.25,.5,.75,1.):
            y=bottom-(bottom-top)*f
            if f in (0,.5,1.):c.label(left-9,y+4,f'{round(f*100)}%',12,MUTED,'end')
            c.line(left,y,left+span,y)
        for j,r in enumerate(rows):
            mid=left+(j+.5)*span/6
            for sign,col,k in [(-1,GREEN,'retained'),(1,ORANGE,'certified')]:
                m=r[k]
                h=(bottom-top)*m/n
                x=mid+sign*13
                if m:rectangle(c,x-10.5,bottom-h,21,h,col)
                c.label(x,bottom-h-6,str(m),11.5,col,'middle',True)
            c.label(mid,bottom+24,str(r['trips']),15,INK,'middle',True)
    c.label(660,507,'Allowed travel in multiples of a round trip to the opposite corner',17,INK,'middle',True)
    rectangle(c,30,533,1260,95,BG)
    c.label(47,562,'The numbers above the bars count settings. The two events can overlap. The static reference in Fig. 10 is the whole square.',15,INK)
    c.label(47,587,'At zero travel the selected phases stay fixed at the starting offset. A separate stationary design can use different phases.',15,MUTED)
    c.label(47,612,'The travel allowance counts row and column steps. No speed, switching delay or hardware loss is inferred.',15,MUTED)
    return c.finish()


def results(folder=HOME):
    total=tests()
    bank=records(folder)
    for z,(meta,a)in zip(bank,tables(),strict=True):check(z,meta,a)
    rows=[entry(z)for z in bank]
    data=counts(rows)
    groups={}
    for f in (9,10,11):
        r=[z for z in rows if z['figure']==f]
        groups[str(f)]=dict(n=len(r),naive=sum(z['naive']for z in r),
            full=sum(z['full']for z in r),p95=sum(z['p95']for z in r),
            fewer=sum(z['full']<z['naive'] for z in r),
            beats=sum(z['above']>=0 for z in r))
    return dict(table=csv_text(rows),counts=csv_text(data),stats=dict(tiny=total,groups=groups),
                svg=picture(data))


if __name__=='__main__':
    info=results()
    tabular(info['table'],HOME/'travel.csv')
    tabular(info['counts'],HOME/'fractions.csv')
    same(info['stats'],json.loads((HOME/'summary.json').read_bytes()))
    need(info['svg']==(HOME/'cost.svg').read_text('utf8'),'motion chart')
    m=json.loads((HOME/'native.json').read_bytes())
    need(m['cases']==[591,72,48]and m['optima']==4266 and max(m['errors'])<1.e-8,'native checks')
    need(m['above']==np.array([z['certified']for z in counts([entry(s)for s in records()])]).reshape(3,6).tolist(),
         'matching MATLAB bound counts')
    print('All 711 movement records and 4,266 optimal scheduled values checked.')
