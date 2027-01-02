"""Evaluate the physical designs without rerunning the inner optimizer."""
import json,csv,io
from pathlib import Path
import numpy as np
from mixture import HERE,Field,HIGH,NOISE,need,adj,F

LIMIT=2.e-11
CENTRES=(500,950)


def read(path):
    return json.loads(path.read_bytes())


def sample(field,c,r,V,q,check,service=False):
    """Recompute every endpoint and interval bound in ascending order."""
    need(V.shape==(16,15) and np.max(abs(np.linalg.norm(V,axis=0)-1.))<1.e-11,'unit column')
    need(q.shape==(15,) and min(q)>0. and abs(q.sum()-1.)<1.e-11,'power simplex')
    W=V/np.linalg.norm(V,axis=0)*np.sqrt(q/q.sum())
    q=np.sum(abs(W)**2,axis=0)
    points=np.array(check['nodes'])
    need(points.ndim==1 and points[0]==c-r and points[-1]==c+r and
         np.all(np.diff(points)>0.),'abutting segments')
    if len(points)==1:
        points=np.r_[points,points]
    # Form all stream contributions; remove the intended stream explicitly.
    curves=[]
    for s in points:
        G=(adj(W)@field(float(s))@W).diagonal(axis1=-2,axis2=-1).real.copy()
        useful=G.diagonal().copy()
        np.fill_diagonal(G,0.)
        curves.append(np.array([useful,G.sum(axis=1)]))
    A,D=np.array(curves).transpose(1,0,2)
    z=np.diff(points)[:,None]*1.e-3
    e=field.M*z**2/8.
    if service:
        values=A/(NOISE+D)
        lo=np.minimum((A[:-1]-(e+LIMIT)*q)/(NOISE+D[:-1]+(e+LIMIT)*(1.-q)),
                      (A[1:]-(e+LIMIT)*q)/(NOISE+D[1:]+(e+LIMIT)*(1.-q)))
        low=max(0.,float(lo.min()))
        seen=check['sample']
    else:
        values=A/HIGH-D
        lo=np.minimum(values[:-1],values[1:])-e*(q/HIGH+1.-q)-LIMIT
        low=float(lo.min())
        seen=check['tested']
    i=check['user']
    j=check['nodes'].index(check['pitch'])
    need(0<=i<15 and abs(seen-values.min())<1.e-9 and
         abs(values[j,i]-seen)<1.e-9 and abs(low-check['lower'])<1.e-9,'continuous chord')
    return check['lower'],seen


def bound(field,c,r,dual):
    weights=np.array(dual['mix'])
    ask=dual['questions']
    need(len(weights)==len(ask) and min(weights)>=0. and
         abs(weights.sum()-1.)<1.e-11,'normalized prices')
    p=weights/weights.sum()
    average=np.zeros((15,16,16),complex)
    for (i,s),v in zip(ask,p):
        need(type(i)==int and 0<=i<15 and c-r<=s<=c+r,'question')
        average[i]+=v*field(s)[i]
    gain=average/F-average.sum(axis=0)
    val=np.linalg.eigvalsh(.5*(gain+adj(gain)))
    high=dual['high']
    need(1.e-10<high-val.max()<1.e-9,'outward dual margin')
    np.linalg.cholesky(high*np.eye(16)-gain)
    need(abs(dual['separation']-min(val[:,-1]-val[:,-2]))<1.e-10,'direction separation')
    return high


def unpack(item):
    return np.asarray(item['real'])+1j*np.asarray(item['imag']),np.array(item['powers'])


def check_case(field,z):
    c,r=z['c'],z['r']
    need(c in CENTRES and 0<=r<=50,'scope')
    high=bound(field,c,r,z['dual'])
    physical=z['physical']
    low=None
    if physical is not None:
        low,_=sample(field,c,r,*unpack(physical),physical)
        need(low<=high,'price upper')
    if z['goal']=='threshold':
        if z['status']=='admitted':
            need(low>NOISE+2.e-9,'within 100 W')
        else:
            need(z['status']=='excluded' and high<NOISE-2.e-9,'failure at 100 W')
    return low,high


def endpoints(field,z):
    c,r=z['c'],z['r']
    price=z['price']
    p=np.array(price['prices'])
    q=np.array(price['shares'])
    V=np.array(price['V']['real'])+1j*np.array(price['V']['imag'])
    W=V*np.sqrt(q)
    grid=np.stack([field(c-r),field(c+r)])
    G=adj(W)@grid@W
    power=G.diagonal(axis1=-2,axis2=-1).real
    top=power.diagonal(axis1=-2,axis2=-1)
    snr=top/(NOISE+power.sum(2)-top)
    need(abs(snr.min()-z['endpoints'])<1.e-9 and snr.min()>HIGH,'endpoint-only witness')
    mix=np.asarray(z['mix'])
    need(mix.min()>=0. and np.max(abs(mix.sum(1)-1.))<1.e-12,'edge mixtures')
    need(p.min()>0 and abs(p.sum()-1.)<1.e-12,'edge prices')
    C=np.sum(mix.T[:,:,None,None]*grid,0)*p[:,None,None]
    P=price['upper']
    residual=P/(1.+P)*(np.sum(C,0)+NOISE*np.eye(16))-C
    gap=float(np.linalg.eigvalsh(.5*(residual+adj(residual))).min())
    need(gap>0. and abs(gap-z['price_slack'])<1.e-11 and P>=z['endpoints']-1.e-9,'endpoint price')
    low,actual=sample(field,c,r,V,q,z['interval'],True)
    need(actual<HIGH and actual-low<2.1e-6,'interior rival')
    failed=z['excluded']
    need(failed['c']==c and failed['r']==r,'same interval')
    _,high=check_case(field,failed)
    need(high<NOISE,'exclusion')
    return dict(centre_mm=c,radius_mm=r,edge_snr=z['endpoints'],edge_upper=P,
                full_low=low,full_sample=actual,pitch_mm=z['interval']['pitch'],
                user_zero_based=z['interval']['user'],best_inverse_watts_upper=high)


def record_curve(field,items,aux):
    rows=[]
    known={}
    need(len(items)==len(aux)==21,'paired designs')
    codes=set()
    for z,a in zip(items,aux):
        c,r=z['c'],z['r']
        need((c,r)==(a['c'],a['r']) and (c,r) not in codes,'nominal comparison')
        codes.add((c,r))
        if not r:
            known[c]=unpack(z['physical'])
        lo,up=check_case(field,z)
        need(z['status']=='enclosed' and 0.<lo<=up<=lo+2.e-7,'narrow interval')
        v,top=sample(field,c,r,*known[c],a['margin'])
        free,fixed=sample(field,c,r,*known[c],a['service'],True)
        need(top-v<=2.1e-8 and fixed-free<2.1e-6 and v<=up,'reference replay')
        need(v>0. or top<=0.,'baseline sign')
        lower=1./up
        upper=1./lo
        rows.append(dict(centre_mm=c,radius_mm=r,watts_low=lower,watts_high=upper,
                         nominal_watts_low=1./top if top>0. else '',
                         nominal_watts_high=1./v if v>0. else '',
                         nominal_min_snr_low=free,nominal_min_snr_sample=fixed,
                         nominal_margin_lower=v,nominal_margin_sample=top,passes=int(upper<=100.),tested_mm=z['physical']['pitch'],
                         user_zero_based=z['physical']['user'],rounds=len(z['history']),
                         questions=len(z['dual']['questions']),nodes=len(z['physical']['nodes'])))
        need(upper<100. or lower>100.,'clear classification')
    for x,y in zip(rows,rows[1:]):
        if x['centre_mm']==y['centre_mm']:
            need(x['radius_mm']<y['radius_mm'] and x['watts_high']<=y['watts_low'],
                 'nested uncertainty set')
    return rows


def margins(field,case,c):
    a=case['admitted']
    b=case['excluded']
    need(a['c']==b['c']==c and 0.<b['r']-a['r']<=1.e-4,'radius enclosure')
    low,_=check_case(field,a)
    _,high=check_case(field,b)
    need(low>NOISE>high>0.,'distinct outcomes')
    return dict(centre_mm=c,admitted_mm=a['r'],excluded_mm=b['r'],
                sufficient_watts=1./low,necessary_watts=1./high,
                sample_worst_mm=a['physical']['pitch'],user_zero_based=a['physical']['user'],
                question_count=len(b['dual']['questions']))


def penalty(field,z):
    c,r=z['c'],z['r']
    b=np.array(z['weights'])
    need(min(b)>0 and len(b)==len(z['questions']),'unnormalized prices')
    S=np.zeros((15,16,16),complex)
    for (j,s),v in zip(z['questions'],b):
        need(j==int(j) and 0<=j<15 and c-r<=s<=c+r,'settings')
        S[int(j)]+=v*field(s)[int(j)]
    slack=np.eye(16)+S.sum(axis=0)-S/F
    gap=float(np.linalg.eigvalsh(.5*(slack+adj(slack))).min())
    need(gap>0 and abs(gap-z['gap'])<1.e-9,'dual check before reparameterization')
    design=z['state']
    power=''
    if design is not None:
        m,_=sample(field,c,r,*unpack(design),design)
        if m>0:
            power=1./m
    hist=z['history']
    need(hist[-1][-1]=='shrink','identity allowance')
    return dict(centre_mm=c,radius_mm=r,power_lower=float(b.sum()),power_upper=power,
                gap=gap,steps=sum(v[1]for v in hist),limited=sum(v[-1]=='limit' for v in hist),
                unscaled_minimum=hist[-1][0],shrink=hist[-1][3])


def text(rows):
    stream=io.StringIO()
    writer=csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def review(folder=HERE):
    field=Field()
    items=[v for c in CENTRES for v in read(folder/f'cost-{c}.json')]
    other=read(folder/'controls.json')
    need(len(other['ends'])==2 and len(other['plain'])==4 and
         max(other['derivatives'])<1.e-7,'diagnostics')
    return dict(curve=record_curve(field,items,other['centre']),
                thresholds=[margins(field,read(folder/f'radius-{c}.json'),c) for c in CENTRES],
                ends=[endpoints(field,z) for z in other['ends']],
                prices=[penalty(field,z)for z in other['plain']])


def tables(results):
    return {key+'.csv':text(v) for key,v in results.items()}


def compare(folder,data):
    for name,contents in data.items():
        x=list(csv.reader(io.StringIO((folder/name).read_text(encoding='utf8'))))
        y=list(csv.reader(io.StringIO(contents)))
        need(len(x)==len(y) and x[0]==y[0],'schema')
        for u,v in zip(x[1:],y[1:]):
            need(len(u)==len(v)==len(x[0]),'field count')
            for a,b in zip(u,v):
                if a!=b:
                    need(np.isclose(float(a),float(b),atol=1.e-9,rtol=1.e-10),name)


if __name__=='__main__':
    data=review()
    compare(HERE,tables(data))
    print('Verified',len(data['curve']),'fixed-beam designs, two transitions and two endpoint tests')

