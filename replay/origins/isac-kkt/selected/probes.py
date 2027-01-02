"""Verify all selected designs, the numerical summaries and the first-seed probes."""
from grazing import (HERE,ROOT,FIELDS,DIST,CHANGE,TOL,MEASURES,layout,witnesses,audit,selected,
                     check_geometry,need,csv,io,json,np)
from joint_status import native,compare_table,same,compare
from rescan import csv_data
from channels import NOISE


def source_data(root):
    data={}
    for j in range(390):
        rec=json.loads((root/'results'/f'run-{j:03d}.json').read_bytes())
        values=list(csv.DictReader(io.StringIO(rec['csv'])))
        d={key:np.asarray([float(v[key])for v in values])
           for key in ('rate','nmse','overlap','seed','id')}
        need(np.array_equal(d['seed'],np.arange(1,101))and (d['id']==j).all(),'reference')
        d['powers']=np.asarray(rec['powers'],float)
        data[j]=d
    return data


def recompute(i,z,data):
    """Use separate, noise-free interference terms for every rescaled case."""
    ps=layout()[0]
    p=ps[i]
    for j in np.unique(z['source'].astype(int)):
        q=ps[j]
        need(p.contains(q),'source and destination model')
        loc=z['source']==j
        t=data[j]
        ratio=p.power/q.power
        if ratio==1.:
            rates=t['rate'][loc]
        else:
            raw=t['powers'][loc]
            same(raw[:,0],z['seed'][loc])
            sinr=raw[:,1:3]/(NOISE/ratio+raw[:,3:5])
            rates=np.log1p(sinr).sum(1)/np.log(2.)
        same(z['rate'][loc],rates,1.e-7)
        same(z['nmse'][loc],t['nmse'][loc],1.e-7)
        same(z['overlap'][loc],ratio*t['overlap'][loc],1.e-7)
    same(z['utility'],z['rate']-p.rho*z['nmse'])


def read(i,folder,source,data,examples,ref):
    f=folder/'results'/f'draws-{i:03d}.csv'
    with f.open(encoding='utf8')as fd:
        rows=csv.reader(fd)
        need(tuple(next(rows))==FIELDS,'probe fields')
        raw=np.array(list(rows),float)
    need(raw.shape==(100,len(FIELDS))and np.isfinite(raw).all(),'numerical rows')
    z=dict(zip(FIELDS,raw.T,strict=True))
    need((z['id']==i).all()and np.array_equal(z['source'],source)
         and np.array_equal(z['seed'],np.arange(1,101)),'channel labels')
    recompute(i,z,data)
    check_geometry(z)
    need(int(ref['id'])==i,'summary order')
    for k in ('utility','rate','nmse'):
        same(z[k].mean(),float(ref[k]),1.e-7)
        same(z[k].std(ddof=1)/10.,float(ref[k+'_se']),1.e-7)
    p=layout()[0][i]
    bound=6*int(bool(p.bs))+6*int(bool(p.ris))
    for tag,_ in DIST:
        d={k.split('_',1)[1]:v for k,v in z.items()if k.startswith(tag+'_')}
        for k,v in d.items():
            if k not in ('best','worst'):
                need((v==v.astype(int)).all()and (k=='axis'or v.min()>=0.),'probe counts')
        need((d['tried']<=bound).all()and (d['tried']>=bound//2).all()
          and (d['valid']+d['lost']<=d['tried']).all()and (d['crossed']<=d['valid']).all()
          and (d['up']+d['down']<=d['valid']).all(),'admissible counts')
        need(d['best'].min()>=0. and d['worst'].max()<=0. and
             np.array_equal(d['best']>CHANGE,d['up']>0)and
             np.array_equal(d['worst']< -CHANGE,d['down']>0)and
             np.array_equal(d['best']>0.,d['axis']!=0)and
             abs(d['axis']).max()<=6,'signed changes')
    d,_=audit(i,examples,source[:1])
    for k in FIELDS:
        # A numerically tied move can choose another label without changing
        # any count or material gain. Do not require that tiebreak here.
        if k.endswith('_axis'):continue
        same(z[k][:1],d[k],2.e-6 if k in ('branch','slack','rotation_residual')else 2.e-7)
    z['b']=np.full(100,p.b,int)
    z['moved']=z['source']!=i
    z['free']=np.full(100,bound>0,bool)
    z['ordinary']=np.maximum.reduce([z[k]for k in ('w_residual','phase_residual','rotation_residual')])
    z['side']=np.maximum.reduce([z[k]for k in ('w_residual','phase_residual','branch','slack')])
    return z


def summary(data):
    z=dict(draws=len(data['seed']),transfers=int(data['moved'].sum()),
           active=int(data['free'].sum()),close=int((data['cosine']<=2.e-6).sum()),
           ordinary=int((data['ordinary']<=TOL).sum()),branch=int((data['side']<=TOL).sum()),
           loose=int((data['ordinary']<=.01).sum()),side_loose=int((data['side']<=.01).sum()),
           max_residual=float(data['ordinary'].max()),max_side=float(data['side'].max()))
    for name,_ in DIST:
        f=name+'_'
        for k in ('tried','valid','crossed','up','down','lost'):
            z[f+k]=int(data[f+k].sum())
            if k not in ('tried','valid'):z[f+k+'_draws']=int((data[f+k]>0).sum())
        z[f+'max_gain']=float(data[f+'best'].max())
        z[f+'max_loss']=float(-data[f+'worst'].min())
        z[f+'mean_gain']=float(data[f+'best'].mean())
        z[f+'mean_loss']=float(-data[f+'worst'].mean())
    return z


def report(folder=HERE):
    root=folder.parent
    labels=selected(root)
    w=witnesses(root)
    inputs=source_data(root)
    with (root/'settings.csv').open(encoding='utf8')as f:grid=list(csv.DictReader(f))
    d={i:read(i,folder,labels[i],inputs,w,grid[i])for i in range(390)}
    stacked={k:np.concatenate([x[k]for x in d.values()])for k in d[0]}
    subsets={'all':np.ones(39000,bool),'transferred':stacked['moved'],
        'local':~stacked['moved'],'zero':stacked['b']==0,'two':stacked['b']==2}
    out={k:summary({s:v[m]for s,v in stacked.items()})for k,m in subsets.items()}
    out['native']=native(folder,{1000+i:z for i,z in d.items()})
    table=csv_data([dict(id=i,**summary(v))for i,v in d.items()])
    return out,table


def verify(folder=HERE):
    out,table=report(folder)
    compare(out,json.loads((folder/'probes.json').read_bytes()))
    compare_table(folder/'probes.csv',table)
    return out


if __name__=='__main__':
    data=verify()
    print('Selected physical states and signed micro-rotations',data['all'])
