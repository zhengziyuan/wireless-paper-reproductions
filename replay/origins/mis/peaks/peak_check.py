"""Independent fixed-slot checks of total echoes, log derivatives and peak enclosures."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from off_grid import branch

ETA=10.**(-7.388)
FLOOR=1.e-12
DB=10./np.log(10.)
DIRECTIONS=np.array([(a,p)for p in (30.,50.,70.)for a in (0.,45.,90.)])


def require(test,label):
    if not test:raise ValueError(label)


def parse(q):
    return np.asarray(q)@np.array([1.,1j])


def array(x,y,slot):
    a=x.reshape(20,20).copy()
    row,col=divmod(slot,5)
    a[row:row+16,col:col+16]*=y.reshape(16,16)
    return a


def matrix(angles):
    az,pol=np.deg2rad(angles).T
    p=2j*np.pi*np.sin(pol)/3.
    y=np.exp(np.outer(p*np.cos(az),np.arange(20)))
    z=np.exp(np.outer(p*np.sin(az),np.arange(20)))
    return (y[:,:,None]*z[:,None,:]).reshape(len(az),400)


def mesh(n):
    xy=np.array([(a,p)for p in np.linspace(30.,70.,n)for a in np.linspace(0.,90.,n)])
    return np.vstack((DIRECTIONS,xy))


def measured(saved,W):
    xy=mesh(saved['grid'])
    data=ETA*abs(matrix(xy)@W.T)**4
    peak=0.;bottom=[]
    for k,point in enumerate(DIRECTIONS):
        legal=np.any(abs(xy-point)>[22.5,10.],axis=1)
        legal[:9]=np.arange(9)!=k
        chosen=saved['strongest'][k]
        require(legal[chosen],'admissible strongest grid direction')
        main=data[k,k]
        opp=np.max(data[legal,k])
        ratio=main/(opp+FLOOR)
        peak=max(peak,abs(main-saved['desired'][k]),abs(opp-saved['off_axis'][k]),
             abs(opp-data[chosen,k]),abs(ratio-saved['ratio'][k]),
             np.max(abs(data[:9,k]-saved['target_power'][k])))
        bottom.append(ratio)
    require(peak<1.e-7 and abs(10*np.log10(min(bottom))-saved['min_db'])<1.e-8,
            'independent mesh')
    return float(peak)


def fields_at(x,y,slots,active):
    stored=[]
    for k in range(9):
        ix=[r for r in active if r['target']==k]
        coords=np.array([DIRECTIONS[k]]+[r['angles']for r in ix])
        w=array(x,y,slots[k]).ravel()
        E=matrix(coords)*w
        S=E.sum(axis=1)
        intensity=abs(S)**2
        power=ETA*intensity**2
        d=-4.*ETA*(intensity[:,None]*np.imag(E*S.conj()[:,None]))
        u=power[0]
        row,col=divmod(slots[k],5)
        for j,r in enumerate(ix,1):
            value=power[j]+FLOOR
            f=np.log(u/value)
            gradient=d[0]/u-d[j]/value
            overlap=gradient.reshape(20,20)[row:row+16,col:col+16]
            full=np.r_[gradient,overlap.ravel()]
            stored.append((r,f,full))
    return stored


def angles_valid(z,point):
    return np.all(z>=[-1.e-8,30.-1.e-8]) and np.all(z<=[90.+1.e-8,70.+1.e-8]) and (
        abs(z[0]-point[0])>=22.5-1.e-8 or abs(z[1]-point[1])>=10.-1.e-8)


def derivative(x,y,slots,test,mode,lower):
    rows=fields_at(x,y,slots,test['active'])
    idx=mesh(60)
    w=np.array([r['weight']for r,_,_ in rows])
    require(len(rows)==len(test['active']) and min(w)>0 and abs(w.sum()-1.)<1.e-9,'dual mass')
    w/=w.sum()
    f=np.array([v for _,v,_ in rows])
    G=np.array([g for _,_,g in rows])
    for r,v,g in rows:
        k=r['target']
        angle=np.asarray(r['angles'])
        require(0<=k<9 and angles_valid(angle,DIRECTIONS[k]) and
                abs(v-r['log_ratio'])<1.e-9,'fixed angular witness')
        if mode=='grid':
            require(r['index']>=0 and np.max(abs(angle-idx[r['index']]))<=1.e-9,'grid index')
    power_grad=np.zeros(656)
    power_slack=0.
    floor_rows=[]
    if 'floor'in test:
        limit=test['floor']
        base=np.asarray(limit['minimum'])
        nu=np.asarray(limit['multipliers'])
        require(nu.shape==(9,) and min(nu)>=0. and min(base)>0.,'power multipliers')
        T=matrix(DIRECTIONS)
        for k,slot in enumerate(slots):
            cell=T[k]*array(x,y,slot).ravel()
            total=cell.sum()
            ratio=ETA*abs(total)**4/base[k]
            require(ratio>=1.-1.e-8 and abs(np.log(ratio)-limit['log_surplus'][k])<1.e-9,
                    'absolute target power')
            row,col=divmod(slot,5)
            g=-4.*np.imag(cell/total)
            overlap=g.reshape(20,20)[row:row+16,col:col+16]
            floor_rows.append(np.r_[g,overlap.ravel()])
            power_grad+=nu[k]*floor_rows[-1]
            power_slack+=nu[k]*np.log(ratio)
    norm=float(np.linalg.norm(w@G+power_grad))
    slack=float(w@(f-lower)+power_slack)
    require(abs(norm-test['gradient'])<1.e-8 and np.min(f)>=lower-1.e-8,'weighted gradients')
    # The multipliers transform under R=exp(f). Provide both unit systems.
    a=w*np.exp(-f)
    factor=1./a.sum();a*=factor
    raw=G*np.exp(f)[:,None]
    raw_norm=float(np.linalg.norm(a@raw+factor*power_grad))
    raw_slack=float(a@(np.exp(f)-np.exp(lower))+factor*power_slack)
    require(abs(raw_norm-norm*factor)<1.e-8,'log and linear scales')
    # A central difference on each layer directly tests all active rows.
    peak=0.
    for layer in (0,1):
        direction=np.zeros(656)
        block=slice(400)if layer==0 else slice(400,656)
        direction[block]=np.cos((np.arange(direction[block].size)+.3)*1.417)
        direction/=np.linalg.norm(direction)
        data=[];floor_data=[]
        for sign in (-1,1):
            candidate=np.r_[x,y]*np.exp(1j*sign*1.e-5*direction)
            state=fields_at(candidate[:400],candidate[400:],slots,test['active'])
            data.append(np.array([v for _,v,g in state]))
            if floor_rows:
                trial_array=np.array([array(candidate[:400],candidate[400:],j).ravel()for j in slots])
                floor_data.append(np.log(ETA*abs((T*trial_array).sum(axis=1))**4/base))
        finite=(data[1]-data[0])/(2.e-5)
        peak=max(peak,float(np.max(abs(finite-G@direction))))
        if floor_rows:
            diff=(floor_data[1]-floor_data[0])/(2.e-5)
            peak=max(peak,float(np.max(abs(diff-np.asarray(floor_rows)@direction))))
    require(peak<1.e-6,'active gradient finite differences')
    return dict(active=len(w),mass=float(w.sum()),gradient=norm,slack=slack,
                linear_gradient=raw_norm,linear_slack=raw_slack,difference=peak,
                log_pass=bool(norm<1.e-5 and -1.e-8<=slack<1.e-6),
                linear_pass=bool(raw_norm<1.e-5 and -1.e-7<=raw_slack<1.e-6))


def services(W):
    """Other target echoes use the same scheduled displacement as the signal."""
    received=ETA*abs(matrix(DIRECTIONS)@W.T)**4
    power=received.diagonal().copy()
    np.fill_diagonal(received,0.)
    interference=received.sum(axis=0)
    ratio=power/(1.+interference)
    archive=(.04*.0016)**2/.001
    factor=archive/ETA
    alt=factor*power/(1.+factor*interference)
    return dict(noise=1.,normalized_gain=ETA,power=power.tolist(),interference=interference.tolist(),
                sinr=ratio.tolist(),minimum_power=float(min(power)),
                archive_gain=archive,archive_sinr=alt.tolist(),
                archive_minimum_sinr_db=float(10.*np.log10(min(alt))),
                minimum_sinr_db=float(10.*np.log10(min(ratio))))


def check(q,limit=None,*,control=False,retained=None):
    """Rebuild reported powers. Use retained bounds only for quick inspection."""
    x=parse(q['phi']);y=parse(q['theta']);slots=q['point']['slots']
    require(x.shape==(400,)and y.shape==(256,)and np.max(abs(abs(np.r_[x,y])-1.))<1.e-10,
            'unit circle and dimensions')
    require(slots==q['dense']['slots'] and len(slots)==9 and min(slots)>=0 and max(slots)<25,
            'same nine legal offsets')
    W=np.array([array(x,y,j).ravel()for j in slots])
    error=[measured(q[k],W)for k in ('point','dense')]
    mode='control'if control else q['mode']
    require(mode in ('control','grid','sector'),'constraint domain')
    if limit is None:limit=.001 if mode!='sector'else 2.5e-6
    require(q['point']['grid']==60 and q['dense']['grid']==121,'specified scans')
    boxes=[]
    for k,point in enumerate(DIRECTIONS):
        directions=[q[t]['rival_angles'][k]for t in ('point','dense')]
        if not control:
            directions.extend(row['angles']for row in q['test']['active']if row['target']==k)
        elif 'levels'in q:directions.append(q['levels'][k]['sample'])
        require(all(angles_valid(np.asarray(a),point)for a in directions),'bound seeds')
        if retained is None:
            low,high,angle,count,steps=branch(W[k],point,directions,limit=limit)
            depth=steps[-1][0]
        else:
            row=retained['peaks'][k]
            angle=row['angle']
            low=float(abs(matrix(np.array([angle]))@W[k])[0])
            high=row['bound']
            count=row['boxes']
            depth=row['depth']
            require(angles_valid(np.array(angle),point)and abs(low-row['amplitude'])<1.e-8
                    and low-1.e-9<=high and 40.*np.log10(high/low)<=limit+1.e-9
                    and 1<=count<=2000000 and 0<=depth<=55,'retained angular witness')
        power=ETA*abs(matrix(point[None,:])@W[k])[0]**4
        db=lambda strength:float(DB*np.log(power/(ETA*strength**4+FLOOR)))
        require(db(low)<=min(10.*np.log10(q[t]['ratio'][k])for t in ('point','dense'))+1.e-7,
                'sector includes design and dense grid')
        boxes.append(dict(target=k,slot=slots[k],angle=angle,amplitude=low,bound=high,
            desired=float(power),lower_db=db(high),upper_db=db(low),boxes=count,depth=depth))
    upper=min(z['upper_db']for z in boxes)
    lower=min(z['lower_db']for z in boxes)
    require(-1.e-10<=upper-lower<=limit+1.e-9,'continuous enclosure')
    residual=None if control else derivative(x,y,slots,q['test'],mode,
                                      (q['point']['min_db']if mode=='grid'else lower)/DB)
    return dict(grid_db=q['point']['min_db'],dense_db=q['dense']['min_db'],grid_error=error,
             lower_db=lower,upper_db=upper,box_budget=sum(v['boxes']for v in boxes),
             width=limit,peaks=boxes,service=services(W),certificate=residual)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path,nargs='+')
    opt=p.parse_args()
    for path in opt.results:
        q=json.loads(path.read_bytes())
        report=check(q)
        print(path.name,report['grid_db'],report['dense_db'],report['lower_db'],report['upper_db'],
              report['certificate'])
