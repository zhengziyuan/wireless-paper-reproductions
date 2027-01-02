"""Check every AP feasible design, global price bound and paired interval."""
import argparse
import csv
import json
from collections import Counter
from statistics import median
from pathlib import Path
from io import StringIO

from envelope import (GUARD, HERE, INTERVALS, AP, material, channels, upper,
                      costs, links, need, np, solve, hermitian)
from close_angles import Channel, decode, fields, finite

ARCHIVE=HERE.parent.parent/'matched'/'finish'


def read(folder):
    records=[]
    for label in ('multi','single'):
        records.extend(json.loads((folder/(label+'.json')).read_bytes()))
    return records


def build(target):
    cfgs,rows=material()
    target.mkdir(parents=True,exist_ok=False)
    for label in ('multi','single'):
        records=[solve(k,c,rows[k]) for k,c in cfgs.items() if bool(c.single)==(label=='single')]
        with (target/(label+'.json')).open('x',encoding='utf8') as stream:
            json.dump(records,stream,separators=(',',':'),allow_nan=False)
            stream.write('\n')


def tab(rows):
    s=StringIO()
    writer=csv.DictWriter(s,fieldnames=list(rows[0]),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return s.getvalue()


def same(x,y,name):
    need(abs(x-float(y))<5.e-9*max(1.,abs(x)),(name,x,y))


def attainable(cfg,sol):
    # New scoring of the scaled-down physical policy with positive margins.
    raw,_=fields(cfg,'sphere')
    direct=[Channel(cfg,d,raw)for d in (False,True)]
    corr,_=finite(cfg)
    policy=dict(sol,coeff=np.asarray(sol['coeff'])*(1.-GUARD))
    s,_,p,g=decode(policy,{AP:policy},AP,cfg,direct,corr)
    need(max(p)<cfg.power and g<cfg.limit and min(s)>0.,'feasible lower witness')
    need(np.min(s/np.asarray(sol['sinr'])) >= 1.-GUARD-1.e-9,'receiver backoff')
    return float(min(s)),float(cfg.power-max(p)),float(cfg.limit-g)


def phases(ch,solution,index):
    yield np.exp(1j*np.asarray(solution['angles']))
    for j in range(ch.j):
        beta=np.einsum('in,inm->im',ch.d[j].conj(),ch.J[j])
        v=np.exp(-1j*np.angle(beta))
        yield v
        yield -v
    rng=np.random.default_rng(3328+index)
    for _ in range(9):
        yield np.exp(2j*np.pi*rng.random((ch.u,ch.m)))


def samples(cfg,ch,solution,row,index):
    """Direct fixed-phase Rayleigh quotients, independent of the relaxation."""
    w=np.asarray(row['lambda'])
    R=costs(ch,cfg,row['rho'])
    if row['rule']=='scaled':
        coef=[]
        for i in range(6):
            v=links(ch,0,i)
            beta=v[:,0].conj()@v
            coef.append(beta/abs(beta).sum())
    top=0.;count=0
    for z in phases(ch,solution,index):
        state=ch.moments(z)
        eta=state.offset
        if row['rule']=='paid': price=w/eta
        elif row['rule']=='scaled':
            price=w/(abs(np.sum(np.array(coef)*np.column_stack((np.ones(6),z)),axis=1))**2)
        else:price=w
        inc=state.h
        H=inc[...,None]*inc[:,:,None,:].conj()
        base=np.sum((ch.cov+H)*price[None,:,None,None],axis=1)+float(price@eta)*R
        D=hermitian(base[:,None]-H*price[None,:,None,None])
        v=np.linalg.solve(D,inc[...,None])[...,0]
        t=(price*np.sum(v*inc.conj(),axis=2).real)
        need(np.isfinite(t).all() and t.min()>0.,'sampled price')
        top=max(top,float(t.max()))
        count+=t.size
    need(top<=row['upper']+5.e-9*max(1.,top),'phase challenge')
    return count,top


def pairings(inventory):
    out=[]
    with (ARCHIVE/'comparisons.csv').open(encoding='utf8') as stream:
        for v in csv.DictReader(stream):
            if v['method']!='AP-Joint':continue
            a,b=(inventory[v[k]]for k in ('multi','single'))
            same(a['achieved'],v['multi_final'],'same multi AP')
            same(b['achieved'],v['single_final'],'same single AP')
            low=a['lower']/b['upper']
            high=a['upper']/b['lower']
            ratio=a['achieved']/b['achieved']
            same(ratio,v['minimum_ratio'],'achieved ratio')
            need(low<=ratio<=high,'attained ratio inside')
            status='multi' if low>1. else ('single' if high<1. else 'open')
            out.append(dict(multi=v['multi'],single=v['single'],latitude=float(v['latitude']),
                rows=int(v['rows']),leo_db=int(v['leo_db']),limit=float(v['limit']),
                multi_lower=a['lower'],multi_upper=a['upper'],single_lower=b['lower'],
                single_upper=b['upper'],ratio_low=low,ratio_high=high,observed=ratio,winner=status))
    need(len(out)==96 and len({z['single']for z in out})==96,'complete single satellites')
    return out


def products(folder):
    cfgs,policies=material()
    rows=read(folder)
    checked={}
    native=[]
    tests=prices=0
    for index,((k,cfg),state) in enumerate(zip(cfgs.items(),rows,strict=True)):
        need(k==state['case']and k not in checked,'physical case')
        sol=policies[k]
        ch=channels(cfg)[0]
        pos=state['selected']
        chosen=state['options'][pos]
        verify=[]
        for trial in state['options']:
            val=upper(ch,cfg,trial)
            same(val,trial['upper'],'all upper prices')
            verify.append(val)
        prices+=len(verify)
        same(verify[pos],min(verify),'selection')
        value=verify[pos]
        same(value+GUARD*max(1.,value),state['upper'],'upper rounding')
        same(sol['value']*(1.-GUARD),state['lower'],'lower rounding')
        actual,p,g=attainable(cfg,sol)
        low=min(actual,state['lower'])
        high=state['upper']
        need(0.<low<=sol['value']<=high,'bracket')
        count,peak=samples(cfg,ch,sol,chosen,index)
        tests+=count
        raw=min(v['upper']for v in state['options']if v['rule']=='raw')
        paid=min(v['upper']for v in state['options']if v['rule']=='paid')
        scaled=min((v['upper']for v in state['options']if v['rule']=='scaled'),default='')
        original=min(v['upper']for v in state['options']if v['source']=='original')
        checked[k]=dict(case=k,leo_db=cfg.leo_db,ground_db=cfg.ground_db,
             power=cfg.power,limit=cfg.limit,cells=cfg.cells,achieved=sol['value'],
             actual_backoff=actual,margin_w=p,margin_gt=g,lower=low,upper=high,
             gap_percent=100.*(high/low-1.),rule=chosen['rule'],source=chosen['source'],
             raw=raw,paid=paid,scaled=scaled,original_prices=original,
             tested_streams=count,largest_tested_price=peak)
        native.append(dict(id=k,lower=low,upper=high,bound=chosen['upper'],intervals=INTERVALS,
                           **{s:chosen[s]for s in ('lambda','rho','rule','parameter')}))
    pairs=pairings(checked)
    summary=dict(checks=prices,stream_tests=tests,methods=dict(Counter(c['rule']for c in native)),
        source=dict(Counter(v['source']for v in checked.values())))
    for j,side in enumerate(('multi','single')):
        z=[r for k,r in checked.items()if k[0]==side.upper()[0]]
        h=[r['gap_percent']for r in z]
        need(len(h)==(120,96)[j],'distinct price cases')
        summary[side]=dict(count=len(h),below_one=sum(t<1. for t in h),below_five=sum(t<5. for t in h),
             median=median(h),worst=max(h),where=z[h.index(max(h))]['case'],
             largest_original=max(100*(v['original_prices']/v['lower']-1.)for v in z),
             min_w=min(r['margin_w']for r in z),min_gt=min(r['margin_gt']for r in z))
    for lat in (1.25,2.5):
        q=[z for z in pairs if z['latitude']==lat]
        need(len(q)==48,'architecture pairs')
        summary[str(lat)]=dict(winners=dict(Counter(x['winner'] for x in q)),
            lowest=min(x['ratio_low']for x in q),highest=max(x['ratio_high']for x in q))
    return {'selected.json':json.dumps(native,separators=(',',':'),allow_nan=False)+'\n',
            'bounds.csv':tab(list(checked.values())),'pairs.csv':tab(pairs),
            'summary.json':json.dumps(summary,indent=2,allow_nan=False)+'\n'}


def check(folder):
    for name,data in products(folder).items():
        path=folder/name
        if path.suffix=='.json':
            a,b=json.loads(data),json.loads(path.read_bytes())
            if name=='selected.json':
                for x,y in zip(a,b,strict=True):
                    same(x.pop('lower'),y.pop('lower'),'safe lower')
                need(a==b,name)
            else:
                for k in a:
                    if k in ('multi','single','1.25','2.5'):
                        for j,v in a[k].items():
                            if isinstance(v,float):same(v,b[k][j],j)
                            else:need(v==b[k][j],j)
                    else:need(a[k]==b[k],k)
        else:
            fresh=csv.DictReader(data.splitlines())
            archived=csv.DictReader(path.read_text('utf8').splitlines())
            need(fresh.fieldnames==archived.fieldnames,'columns')
            for x,y in zip(fresh,archived,strict=True):
                for j,w in x.items():
                    if w!=y[j]:same(float(w),y[j],j)
    print('Checked 216 outer bounds and 96 paired AP comparisons.')


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--new',type=Path,help='search for prices in a new output directory')
    args.add_argument('--folder',type=Path,default=HERE,help='existing results for verification')
    opt=args.parse_args()
    if opt.new:
        build(opt.new)
        for name,body in products(opt.new).items():
            with (opt.new/name).open('xb')as f:f.write(body.encode('utf8'))
    else:check(opt.folder)
