"""Recheck the two physical states of each final-setting search.

Use a common sign convention at nearly tangential rays when comparing
floating point derivatives. Do not change the forward pattern or rates.
"""
import argparse
from collections import Counter
import csv
import io
import numpy as np
from scope import (ROOT,HERE,MEASURES,DIST,CHANGE,TOL,need,layout,load,near,source,
                   diagnostics,screen,read,compare)
from retune import pivots,TIE,CAP,accurate
from visibility import rotation,check_ray,CUTOFF,D,NAMES
from direction import POLISH_CAP

COLUMNS=(*MEASURES[1:],'cosine','branch','slack','ordinary','side')
WIDE=8


def csv_text(rows,keys=None):
    stream=io.StringIO()
    w=csv.DictWriter(stream,list(rows[0])if keys is None else keys,lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue()


def rays(label,row,x,r):
    p=layout()[0][row['id']]
    if p.b==0:
        return
    seed=row['seed']
    for j,A in enumerate((x.bs,x.ris)):
        if j and not x.enabled:
            continue
        t=r[None,3*j:3*j+3]
        z=(A.u@rotation(t))[0,:,2]
        for k in np.flatnonzero(abs(z)<=CUTOFF):
            k=int(k)
            y=float(z[k])
            d=check_ray(p,seed,j+1,k,t[0],68)
            e=check_ray(p,seed,j+1,k,t[0],46)
            need(abs(d-e)<D('1e-43')and abs(y-float(d))<=3.e-15,'tangent sign check')
            yield dict(zip(NAMES,(label,seed,j+1,k+1,y,float(d),*t[0].tolist()),strict=True))


def screened(folder):
    return [r for i in range(390)for r in source(i,folder) if screen(r)!='skip']


def verify_pair(index,a,b,expected,deep):
    need(all(a[k]==b[k]for k in ['id','seed','source','why']),'paired identity')
    before=compare(a,expected)
    x,s=load(a)
    _,t=load(b)
    after=diagnostics(x,t)
    gain=after['utility']-before['utility']
    need(gain>=-TIE,'retained incoming design')
    branch=b['chosen']
    if branch=='incoming':
        need(b['state']==a['state'],'retained controls')
    elif gain<=TIE:
        need(not x.archive,'high precision convention')
        d=float(accurate(x,t)-accurate(x,s))
        need(d>0. and any(label==branch and abs(d-value)<1.e-16
                          for label,value in b['checks']),'confirmed close comparison')
    path=b['paths']
    need(1<=len(path)<=2 and path[0]['start']=='receiving'and
         len(path)==1+int(max(b['start'].values())>CHANGE),'number of starts')
    need(all(0<=z['steps']<=CAP and z.get('polish_steps',0)<=POLISH_CAP and
             z['utility']>=z['initial']-TIE for z in path),'trust region log')
    need(branch=='incoming'or any(branch in (z['start'],z['start']+'-polish')
                                     for z in path),'algorithm label')
    point=layout()[0][a['id']]
    entry=dict(pair=index,id=a['id'],seed=a['seed'],source=a['source'],exponent=point.b,
               rho=point.rho,why=a['why'],chosen=branch,starts=len(path),
               steps=sum(z['steps']for z in path),trials=sum(z['calls']for z in path),
               cap=sum(z['reason']=='budget'for z in path),
               extra=sum(z.get('polish_steps',0)for z in path))
    signs=[]
    for n,(key,q,state,probes)in enumerate([('before',before,s,b['start']),('after',after,t,b['end'])]):
        signs.extend(rays(2*index+1+n,a,x,state[2]))
        if deep:
            alternate,est=pivots(x,state,q)
            for k,_ in DIST:near(est[k],probes[k],1.e-9)
        entry.update({key+'_'+k:q[k]for k in COLUMNS})
        for k,_ in DIST:
            if not n:near(float(expected[k+'_best']),probes[k])
            entry[key+'_'+k]=probes[k]
        entry[key+'_clear']=int(q['side']<=TOL and max(probes.values())<=CHANGE)
    for k in ('utility','rate','nmse'):
        entry['change_'+k]=after[k]-before[k]
    near(entry['change_utility'],entry['change_rate']-point.rho*entry['change_nmse'],1.e-8)
    return entry,signs


def products(first,stop,folder=HERE,prior=ROOT/'selected/results',deep=True):
    need(0<=first<stop<=46,'group range')
    records=screened(prior)
    need(len(records)==1831,'screening coverage')
    data=[]
    contacts=[]
    for j in range(first,stop):
        name=f'group-{j:03d}.json'
        old=read(folder/'starts'/name)
        new=read(folder/'results'/name)
        for i,(a,b,c) in enumerate(zip(old,new,records[40*j:40*(j+1)],strict=True)):
            row,keys=verify_pair(40*j+i,a,b,c,deep)
            data.append(row);contacts.extend(keys)
    label=f'{first:02d}-{stop:02d}.csv'
    return {'pairs-'+label:csv_text(data),'contacts-'+label:csv_text(contacts,NAMES)}


def intervals():
    return [(a,min(46,a+WIDE))for a in range(0,46,WIDE)]


def replay(folder=HERE,prior=ROOT/'selected/results',deep=True):
    data=[]
    for a,b in intervals():
        files=products(a,b,folder,prior,deep)
        for name,text in files.items():
            saved=(folder/'checks'/name).read_text('utf8')
            if saved!=text:
                need(saved.splitlines()[0]==text.splitlines()[0],'column order')
                for a,b in zip(csv.DictReader(saved.splitlines()),csv.DictReader(text.splitlines()),strict=True):
                    for k,u in a.items():
                        if k in ('why','chosen','numpy','decimal','a','b','c'):
                            need(u==b[k],'active visibility sign and inputs')
                        elif k.endswith(('_branch','_slack','_rotation_residual')):
                            near(float(u),float(b[k]),2.e-6)
                        else:
                            near(float(u),float(b[k]),1.e-8)
            if name.startswith('pairs-'):data.extend(csv.DictReader(saved.splitlines()))
    need(len(data)==1831 and [int(r['pair'])for r in data]==list(range(1831)),'received pairs')
    return data


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--deep',action='store_true',help='repeat the two coordinate-probe radii')
    cmd=p.parse_args()
    rows=replay(deep=cmd.deep)
    print('Verified',len(rows),'pairs.')
    print(Counter(z['chosen']for z in rows))
