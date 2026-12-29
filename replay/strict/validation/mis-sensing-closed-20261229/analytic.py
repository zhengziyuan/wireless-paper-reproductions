"""Independent separable evaluation of the two chirp layers and their selected echoes."""
from pathlib import Path
import json
import math
import numpy as np

HERE=Path(__file__).resolve().parent
BETA=10.**(-73.88/10)
D=1/3


def need(result, why):
    if not result:
        raise ValueError(why)


def read(p):
    return json.loads(p.read_text(encoding='utf8'))


def grid(point):
    def steps(a,b,n):
        return [(a+b)/2] if n==1 else [a+(b-a)*j/(n-1) for j in range(n)]
    az=steps(0,90,point['Kphi'])
    el=steps(30,70,point['Ktheta'])
    return np.array([(u,v) for v in el for u in az])


def direction(angles):
    a,e=np.deg2rad(np.asarray(angles)).T
    return np.stack((np.sin(e)*np.cos(a),np.sin(e)*np.sin(a)),axis=1)


def size(point):
    m,r=point['ms1']
    n,c=point['ms2']
    need(m==r and n==c and 0<n<=m,'square overlapping arrays')
    return m,n,m-n

def power(point,angles,positions):
    """Factor the field into complete, obscured and double-layer rectangles."""
    m,n,h=size(point)
    need(h>0,'the equal-size closed form is undefined')
    t=np.arange(m)
    curvature=math.pi*D/h
    xy=direction(angles)
    rows=np.array(positions,dtype=int)//(h+1)
    cols=np.array(positions,dtype=int)%(h+1)
    need(min(rows)>=0 and max(rows)<=h,'admissible placement')
    base=np.exp(1j*(2*math.pi*D*xy[:,:,None]*t-curvature*t**2))
    active=np.exp(1j*curvature*t[:n]**2)
    # No offset is added to the phase law of the movable layer.
    parts=[]
    for dim,offset in enumerate((rows,cols)):
        i=offset[:,None]+t[:n]
        q=base[:,dim,i]
        parts.append((base[:,dim].sum(axis=1)[:,None],q.sum(axis=-1),(q*active).sum(axis=-1)))
    (r,u,v),(c,s,t)=parts
    return abs(r*c-u*s+v*t)**2


def positions(point):
    h=size(point)[-1]
    need(h>0,'singular chirp')
    allowed=np.arange(h+1)
    real=direction(grid(point))*h
    delta=abs(real[:,:,None]-allowed)
    return delta<=delta.min(axis=-1,keepdims=True)+5e-13


def schedule(point):
    """Use the published positive-displacement law with explicit half-up ties."""
    h=size(point)[-1]
    need(h>0,'singular chirp')
    alpha=np.pi/D*(1/h)
    az,el=np.deg2rad(grid(point)).T
    scale=np.pi/(alpha*D)*np.sin(el)
    row=np.clip(np.floor(scale*np.cos(az)+.5),0,h).astype(int)
    col=np.clip(np.floor(scale*np.sin(az)+.5),0,h).astype(int)
    return (row*(h+1)+col).tolist()


def rates(point):
    m,n,h=size(point)
    azel=grid(point)
    p=power(point,azel,range((h+1)**2))
    energy=(10**((point['power_dbm']-30)/10)*BETA)*p**2
    # Off-target echo sum evaluated directly to avoid self-subtraction errors.
    sinr=energy/np.array([1+np.delete(energy,k,axis=0).sum(axis=0) for k in range(len(energy))])
    return p,sinr


def nearest(point,choices):
    ties=positions(point)
    need(len(choices)==len(ties),'target count')
    width=size(point)[-1]+1
    ambiguous=[]
    for j,q in enumerate(choices):
        need(type(q) is int and 0<=q<width**2,'placement index')
        a,b=divmod(q,width)
        need(ties[j,0,a] and ties[j,1,b],'nearest admissible index')
        if ties[j].sum()>2:
            ambiguous.append(j)
    return ambiguous


def pslr(point,choices):
    other=np.array([(a,b) for b in np.linspace(30,70,60) for a in np.linspace(0,90,60)])
    targets=grid(point)
    full=np.vstack([targets,other])
    S=BETA*power(point,full,choices)**2
    out={k:[] for k in ('peak','exact','counts','initial','final')}
    for i,(a,b) in enumerate(targets):
        outside=(abs(other[:,0]-a)>22.5)|(abs(other[:,1]-b)>10)
        mask=np.r_[np.arange(len(targets))!=i,outside]
        opponent=S[mask,i]
        signal=S[i,i]
        peak=float(np.max(opponent))
        out['peak'].append(peak)
        out['exact'].append(float(signal/peak))
        out['counts'].append(len(opponent))
        ratios=signal/(opponent+1e-12)
        for name,mu in [('initial',10.),('final',.001)]:
            out[name].append(float(-mu*np.logaddexp.reduce(-ratios/mu)))
    return out


def cap(m,p_dbm,ref_db=-73.88):
    """Four field factors, m by m first layer, one raw PRI and inverse watts."""
    return ref_db+p_dbm-30+40*math.log10(m*m)


def against_readings(source):
    keys=['MIS','RIS 1-bit','RIS 2-bit','RIS continuous']
    need([v['label'] for v in source['points']]==keys,'Figure 15 labels')
    table=[]
    for v in source['points']:
        need(v['x']==[15,18,21,24,27,30],'Figure 15 dBm axis')
        for db,y in zip(v['x'],v['y'],strict=True):
            ub=cap(10,db)
            table.append([v['label'],db,y,ub,y-ub])
    return table


def hemisphere(point,choices):
    """Evaluate the 91 × 361 hemisphere. Each map uses a fixed denominator."""
    target_angles=grid(point)
    power_w=10**((point['power_dbm']-30)/10)
    echo=power_w*BETA*power(point,target_angles,choices)**2
    floor=np.array([1+np.delete(echo[:,i],i).sum() for i in range(len(echo))])
    angles=np.array([(a,b) for b in range(91) for a in range(-180,181)])
    gain=np.vstack([power(point,chunk,choices) for chunk in np.array_split(angles,16)])
    gain=gain.T.reshape(len(choices),91,361)
    return gain/gain.max(axis=(1,2),keepdims=True),power_w*BETA*gain**2/floor[:,None,None]


def close(x,y,eps=1e-9):
    a=np.asarray(x)
    b=np.asarray(y)
    need(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all(),'shape and finiteness')
    gap=float(np.max(abs(a-b)))
    need(gap<eps,'numerical identity')
    return gap


def verify():
    s=read(HERE/'settings.json')
    r=read(HERE/'verification.json')
    cfg=s['physics']
    need(cfg['reference_echo_db']==-73.88 and cfg['reference_echo_unit']=='inverse_watt','echo per watt')
    need(cfg['reference_echo_noise_domain']=='raw_per_PRI' and cfg['effective_reference_gain_factor']==1,'noise domain')
    need(cfg['power_dbm']==30 and cfg['spacing_over_wavelength']==D and cfg['incidence_direction_cosines']==[0,0],
         'incident power or geometry')
    need(cfg['pslr_grid']==[60,60] and cfg['pslr_mu_initial']==10 and cfg['pslr_mu_terminal']==.001
         and cfg['pslr_epsilon']==1e-12 and cfg['clutter_relative_echo']==1
         and cfg['mainlobe_guard_azimuth_deg']==22.5 and cfg['mainlobe_guard_elevation_deg']==10,'guard')
    counts=[1,1,1,1,1,24,24,20,20,18,18,24,24,6,6]
    need([(v[0],v[1]) for v in s['lookup']]==[(f,j) for f,n in enumerate(counts,2) for j in range(n)],'case mapping')
    need(len(s['points'])==92 and set(t[2] for t in s['lookup'])==set(range(92)),'distinct point count')
    need(len({json.dumps(x,sort_keys=True) for x in s['points']})==92,'duplicate input')
    total=ambiguous=0
    misses=[]
    for i,(point,record) in enumerate(zip(s['points'],r['jobs'],strict=True)):
        need(i==record['index'],'row index')
        m,n,h=size(point)
        if not h:
            need(not record['defined'] and 'units' not in record,'equal size limit')
            misses.append(i)
            continue
        need(record['defined'] and len(record['units'])==2,'both native results')
        g,x=rates(point)
        total+=g.size

        first,second=record['units']
        need(first['choices']==second['choices'],'recorded placements')
        fresh=schedule(point)
        ambiguous_set=nearest(point,fresh)
        # Library implementations of sin(pi/6) can differ in their last bit.
        need(all(a==b or j in ambiguous_set for j,(a,b) in enumerate(zip(fresh,first['choices'],strict=True))),
             'rounded placement without tie')
        close(first['target'],second['target'])
        for v in record['units']:
            ix=v['choices']
            close(x[np.arange(len(ix)),ix],v['target'])
            need(v['minimum']==min(v['target']),'worst-target selection')
            need(v['ties']==nearest(point,ix),'ambiguous rounding labels')
            ambiguous+=len(v['ties'])
            need(v['phase_error']<1e-12 and v['field_error']<3e-8 and v['sinr_error']<1e-9,'retained errors')
            need(10*math.log10(v['minimum'])<=cap(m,point['power_dbm'])+1e-9,'coherent bound')
    need([(f,j) for f,j,i in s['lookup'] if i in misses]==[(11,2),(12,2)],'undefined cases')
    need(total==r['field_cells_per_language']==11060 and ambiguous==r['ambiguous_rows_both_languages']==176,
         'numerical coverage')
    where=r['jobs'][0]['units'][0]['choices']
    baseline=s['points'][0]
    mask=pslr(baseline,where)
    for v in r['pslr'].values():
        for k in mask:
            close(mask[k],v[k],1e-8)

    norm,sinr=hemisphere(baseline,where)
    info=r['hemisphere']
    need(info['elements']==4*sinr.size and np.asarray(info['independent_recheck']).shape==(2,9,2),'map size')
    need(np.max(info['independent_recheck'])<1e-9,'map discrepancies')
    for i,v in enumerate(info['peaks']):
        az,el=v['target_deg']
        peak_az,peak_el=v['peak_deg']
        close(sinr[i,peak_el,peak_az+180],v['peak_sinr'])
        close(sinr[i].max(),v['peak_sinr'])
        close(norm[i,el,az+180],v['target_gain'])
        close(sinr[i,el,az+180],r['jobs'][0]['units'][0]['target'][i])
    table=against_readings(read(HERE/'figure15.json'))
    for d,e in zip(table,r['bound'],strict=True):
        need(d[0]==e[0] and d[4]>0,'conditional ceiling')
        close(d[1:],e[1:])
    return r


if __name__=='__main__':
    result=verify()
    print('Checked 92 configurations, 90 finite closed forms, nine full grids and 24 conditional Figure 15 bounds')

