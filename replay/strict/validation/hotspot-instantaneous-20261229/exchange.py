"""Portable same-state export for the numerical MATLAB checks."""
from pathlib import Path
import numpy as np
from scipy.io import savemat
from instant import need
from records import ORDER
from rebuild import decode,scene,stream,c2


def from_new(q):
    a=q['AO']
    beams=[]
    for j,key in enumerate(ORDER):
        r=q[key] if j<4 else a['endpoints'][key[2:]] or a
        row=dict(w=r['w'])
        if key.startswith('AO'):
            row['phi']=r['phi']
        if key=='TwoStage':
            row.update(phi=q['phase']['phi'],residual=q['phase']['residual'])
        beams.append(row)
    return dict(prior=q['prior'],beams=beams)


def from_recovery(moment,q):
    beams=[]
    for key in ORDER:
        if key=='AO':
            r=q['ao']['final']
        elif key.startswith('AO'):
            r=q['ao'][key]
        else:
            r=q['baselines'][key]
        if 'w' not in r:
            need(key=='AO20' and moment['iteration']==21,'unavailable endpoint')
            beams.append(None)
            continue
        item=dict(w=r['w'])
        if key.startswith('AO') or key=='TwoStage':
            item['phi']=r['phi']
        if key=='TwoStage':
            item['residual']=r['stops'][4]
        beams.append(item)
    return dict(prior=moment['prior'],beams=beams,point=moment,returned=q['phase'])


def lift(i,f,rng,part):
    p=part['point']
    r=part['returned']
    need(p['index']==r['index']==i and p['iteration']==r['iteration'],'lift identity')
    for j,x in enumerate(stream(rng),1):
        if j==p['iteration']:
            z=x
    need(p['after']==rng.bit_generator.state,'lift RNG')
    return dict(index=i,direct=f['direct'],cascade=f['cascade'],nhu=f['nhu'],W=decode(p['w']),
              phi=decode(p['phi']),qt=decode(p['a']),z=z,V=decode(r['V']),selected=decode(r['selected']),
              dual=np.array(r['report']['dual']),gain=r['report']['objective'],rounded=r['report']['rounded'],
              rate=r['rate'],sinr=np.array(r['sinr']))


def data(cfg,rows,packets,supplements):
    records=[]
    out={}
    lifts=[]
    totals=[0,0,0]
    for rec in rows:
        i=rec['index']
        p=packets.get(i)
        extra=supplements.get(i)
        add=[]
        for j,obs in enumerate(rec['observations']):
            records.append([i,j,0,*obs])
            if p and p['beams'][j] is not None:
                add.append((len(records),j,p['beams'][j]))
        if extra:
            for k,name in enumerate(('python','matlab'),1):
                if name in extra:
                    s=extra[name]
                    records.append([i,1,k,*s['observation']])
                    add.append((len(records),1,s))
        if not add:
            continue
        f,rng=scene(cfg,p['prior'] if p else extra['prior'])
        ids=[];weights=[];phases=[];gradients=[]
        for row,j,component in add:
            weights.append(decode(component['w']))
            v=np.zeros(25,complex) if j==2 else f['phi0'] if j==3 else decode(component['phi'])
            phases.append(v)
            gradients.append(component['residual'] if j==1 else 0.)
            ids.append(row)
            totals[1]+=int(j==1)
        totals[0]+=len(ids)
        out[f'case{i}']=dict(D=f['direct'],G=f['cascade'],P=f['nhu'],ids=np.asarray(ids),
              W=np.stack(weights,axis=-1),X=np.stack(phases,axis=-1),residual=np.asarray(gradients))
        if p and 'point' in p:
            lifts.append(lift(i,f,rng,p))
    if lifts:
        for s in lifts:
            out['lift'+str(s['index'])]=s
        out['liftids']=np.array([s['index']for s in lifts])
        totals[2]=len(lifts)
    out['records']=np.asarray(records,float)
    need(out['records'].shape==(len(records),21),'positions')
    return out,dict(rows=len(records),states=totals[0],gradients=totals[1],lifts=totals[2])


def export(path,cfg,rows,packets,supplements):
    out,stats=data(cfg,rows,packets,supplements)
    with Path(path).open('xb') as stream:
        savemat(stream,out,oned_as='column')
    return stats
