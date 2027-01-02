"""Figure 9 sensitivity to phase variation within each finite subpanel."""
import csv
import json
import math
from replay_sum import *
from plots import Canvas,axis,curve,MUTED,GREEN,BLUE,PURPLE,ORANGE,GREY

REF=(29,30,31,32,33,34,16)
LABELS=('Direct','Joint',*CASES)


def reference(level):
    j=REF[level-1]
    f=TOP/'transferred'/f'case-{j:02d}.json'
    obj=json.loads(f.read_bytes())
    d=obj['description']
    need(d['users']==6 and d['watts']==P and abs(d['threshold']-TARGET)<1.e-12 and
         abs(d['amplitude']-.04*level)<1.e-12 and abs(10.*np.log10(d['ratio'])-12.)<1.e-12,
         'exact geometry, power and satellite factor')
    return obj


def level_rows(level):
    ref=reference(level)
    direct,ideal=(np.asarray(ref['raw'][k])for k in LABELS[:2])
    prep=geometry(level,full=True)
    values={};conditions={}
    for case in CASES:
        text=(HERE/filename(level,case)).read_text(encoding='utf8')
        err,a=audit(level,case,text,prep)
        need(a.shape[0]==1000,'all trials')
        conditions[case]=err.tolist()
        values[case]=a
    rows=[]
    for name in LABELS:
        control=name in CASES
        if control:
            z=values[name]
            h=z[:,7]
            ok,blocked=map(int,z[:,1:3].sum(axis=0))
            gap=float(z[:,5].max())
            phase=float(z[:,6].max())
        else:
            h=np.asarray(ref['raw'][name])
            rec=ref['methods'][name]
            ok,blocked=rec['stops'],len(rec['blocked'])
            gap=rec['gap'];phase=rec['angle']
        need(len(h)==1000 and h.min()>=0.,'physical rates')
        rows.append(dict(level=level,elements=4000*level,method=name,mean=h.mean(),
              paired_direct=(h-direct).mean(),se_direct=(h-direct).std(ddof=1)/np.sqrt(len(h)),
              paired_ideal=(h-ideal).mean(),se_ideal=(h-ideal).std(ddof=1)/np.sqrt(len(h)),
              ahead_direct=int(np.sum(h>direct+1.e-7)),ahead_ideal=int(np.sum(h>ideal+1.e-7)),
              passed=ok,blocked=blocked,cap=1000-ok-blocked,max_gap=gap,max_gradient=phase))
    geometry_rows=[]
    for name,amp in prep[2].items():
        eff=abs(amp)**2
        geometry_rows.append(dict(level=level,elements=4000*level,method=name,
            min_power=eff.min(),mean_power=eff.mean(),max_power=eff.max(),
            mean_voltage=np.abs(amp).mean(),feed_radians=prep[3]))
    return rows,geometry_rows,conditions


def text(rows):
    f=io.StringIO()
    w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({k:(format(y,'.10g')if isinstance(y,(float,np.floating))else y)for k,y in r.items()})
    return f.getvalue()


def draw(table):
    c=Canvas(1150,593,'09    |    What changes when one subpanel has a finite aperture?',
       'Six users    /    12 dB satellite factor    /    1,000 common channel draws    /    Every curve uses physical downlink rates')
    values=list(csv.DictReader(io.StringIO(table)))
    lo=2*math.floor((min(float(r['mean'])for r in values)-.3)/2)
    hi=2*math.ceil((max(float(r['mean'])for r in values)+.3)/2)
    names=['Direct path only','Ideal aperture','Uniform phase','Focus at ring centre']
    colors=[MUTED,BLUE,ORANGE,GREEN]
    for x,k,col in zip([65,318,554,776],names,colors,strict=True):
        c.line(x,111,x+30,111,col,2.5)
        c.dot(x+15,111,col,3.8,col==MUTED)
        c.label(x+44,116,k,14,col,bold=True)
    for j,title in enumerate(['Panel-scale scattering','Independent cell scattering']):
        xy=axis(c,74+555*j,191,455,263,title+'   (bit/s/Hz)',range(4,29,4),
                range(lo,hi+1,2),'Elements per panel (thousands)')
        tag='-independent'if j else ''
        for i,name in enumerate(['Direct','Joint','flat'+tag,'focus'+tag]):
            vals=[(int(r['elements'])/1000,float(r['mean']))for r in values if r['method']==name]
            need([x for x,_ in vals]==list(range(4,29,4)),'ordered axis')
            curve(c,xy,vals,colors[i],'dashed'if i==0 else 'points')
    c.label(32,548,'Blue and grey repeat the same reference in both panels. Orange and green re-optimize 25 shared phase controls for each channel.',14)
    c.label(32,572,'The two scattering assumptions test sensitivity. No per-cell measurements are used to choose between them.',14,MUTED)
    return c.finish()


def output():
    rows=[];power=[];summary=[]
    with limits(P,TARGET):
        for j in range(1,8):
            d,e,s=level_rows(j)
            rows.extend(d);power.extend(e);summary.append(s)
    need(len(rows)==42 and len(power)==14,'complete levels')
    grid=text(rows)
    return dict(rates=grid,geometry=text(power),svg=draw(grid),validation=summary)


def check_table(name,generated):
    a=list(csv.DictReader(io.StringIO(generated)))
    with (HERE/name).open(encoding='utf8')as f:b=list(csv.DictReader(f))
    need(len(a)==len(b)and len(a)>0,'row coverage')
    for y,z in zip(a,b,strict=True):
        need(y.keys()==z.keys()and y['method']==z['method'],'control identity')
        for k,x in y.items():
            if k!='method':need(abs(float(x)-float(z[k]))<1.e-8,'check '+k)


if __name__=='__main__':
    data=output()
    check_table('rates.csv',data['rates'])
    check_table('geometry.csv',data['geometry'])
    need(data['svg']==(HERE/'aperture.svg').read_text(encoding='utf8'),'figure')
    print('28,000 finite-aperture designs. Largest cold reconstruction difference',
          max(max(max(z)for z in row.values())for row in data['validation']))
