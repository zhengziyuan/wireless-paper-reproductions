"""Tight numerical brackets for simultaneous statistical service.

This diagnostic isolates the protected receivers. There is no hotspot beam.
At infinite power the noise term disappears. The protected channel
covariances still contain the entire diffuse component.
"""
from pathlib import Path
import json
import csv
import math
import io
import numpy as np
from uplink import model,need,adj

HERE=Path(__file__).resolve().parent
WATTS=(12.5,25.,50.,100.,None)
TARGET=10.**.3


def natural(logits):
    t=np.r_[logits,0.]
    p=np.exp(t-t.max())
    return p/p.sum()


def residual(C,noise,y):
    p=natural(y)
    S=np.einsum('i,ijk->jk',p,C)+noise*np.eye(16)
    L=np.linalg.inv(np.linalg.cholesky(S))
    A=L@C@adj(L)
    e,R=np.linalg.eigh((A+adj(A))*.5)
    V=adj(L)@R[:,:,-1].T
    V/=np.linalg.norm(V,axis=0)
    G=np.einsum('ij,aij->aj',V.conj(),C@V).real
    d=noise+p@G
    high=p*G.diagonal()/d
    need(np.all(G>0.)and np.max(abs(high-e[:,-1]*p))<1.e-9,'whitened power')
    # Equality of the upper fractions is just a search heuristic. The
    # lower and upper endpoints are verified separately on the final V,p.
    z=np.log(high)
    D=np.eye(len(p))-((G.T+noise)*p)/d[:,None]
    return z[:-1]-z[-1],D[:-1,:-1]-D[-1,:-1],(p,S,V,G,high)


def bracket(C,watts,tight=False):
    k=len(C);nu=0. if watts is None else 1./watts
    y=np.zeros(k-1)
    for it in range(100):
        r,J,data=residual(C,nu,y)
        if np.max(abs(r))<2.e-12:break
        d=np.linalg.solve(J,-r)
        for step in range(16):
            trial=y+(2.**-step)*d
            if np.linalg.norm(residual(C,nu,trial)[0])<np.linalg.norm(r):
                y=trial;break
        else:y-=.5*r
    p,S,V,G,high=data
    # Given the directions, a positive Perron vector equalizes SINRs.
    Z=(G+nu)/G.diagonal()[:,None]
    eig,B=np.linalg.eig(Z)
    pick=np.argmax(eig.real)
    q=B[:,pick].real
    q=q/q.sum()
    need(min(q)>0. and max(abs(Z@q-eig[pick]*q))<1.e-9,'positive Perron mode')
    v=G.diagonal()*q/(nu+G@q)
    # Converting a fraction to SINR magnifies an additive interval by
    # 1/(1-f)^2. The focused, high-power controls need a smaller padding.
    # Both checks below and audit() still require strict positive slack.
    eps=min(1.e-11,2.5e-8*(1.-max(high))**2) if tight else 1.e-11
    lo=float(min(v)-eps)
    hi=float(max(high)+eps)
    slack=np.linalg.eigvalsh(hi*S-p[:,None,None]*C).min()
    need(slack>0. and 0.<lo<hi<1. and max(abs(v-lo))<1.e-8,'numerical primal/dual')
    a=lo/(1.-lo);b=hi/(1.-hi)
    need(b-a<1.e-7,('SINR bracket',a,b,eps,it))
    return dict(watts=watts,lower=a,upper=b,width=b-a,minimum_slack=float(slack),steps=it,
         prices=p.tolist(),shares=q.tolist(),V=dict(real=V.real.tolist(),imag=V.imag.tolist()))


def audit(C,t):
    P=t['watts'];n=0. if P is None else 1./P
    p,q=map(lambda z:np.array(t[z]),['prices','shares'])
    V=t['V'];V=np.array(V['real'])+1j*np.array(V['imag'])
    need(min(p)>0 and min(q)>0 and abs(sum(p)-1)<1.e-12 and abs(sum(q)-1)<1.e-12,
        'primal and dual simplexes')
    need(max(abs(np.linalg.norm(V,axis=0)-1.))<1.e-12 and V.shape==(16,len(C)),'directions')
    W=V*np.sqrt(q)
    R=np.array([np.diag(adj(W)@A@W).real for A in C])
    target=R.diagonal().copy()
    np.fill_diagonal(R,0.)
    achieved=target/(n+R.sum(axis=1))
    S=sum(x*A for x,A in zip(p,C))+n*np.eye(16)
    U=t['upper']/(1.+t['upper'])
    D=[np.linalg.eigvalsh(U*S-x*A).min()for x,A in zip(p,C)]
    need(min(achieved)>t['lower'] and max(achieved)<t['upper'] and
        min(D)>0. and abs(min(D)-t['minimum_slack'])<1.e-10,'separate interval check')
    need(0.<t['upper']-t['lower']<1.e-7,'precision')
    return float(min(achieved)-t['lower']),float(min(D))


def table(items):
    buf=io.StringIO()
    keys=['U','db','power','lower','upper','dB_low','dB_high','width','min_psd','steps',
          'at_0_5','at_plus3dB']
    writer=csv.DictWriter(buf,fieldnames=keys,lineterminator='\n')
    writer.writeheader()
    for r in items:
        for t in r['limits']:
            writer.writerow(dict(U=r['U'],db=r['db'],power=t['watts']or 'infinite',
                lower=t['lower'],upper=t['upper'],width=t['width'],min_psd=t['minimum_slack'],
                dB_low=10*np.log10(t['lower']),dB_high=10*np.log10(t['upper']),steps=t['steps'],
                at_0_5=t['lower']>=.5,at_plus3dB=t['lower']>=TARGET))
    return buf.getvalue()


def generate(saved=None):
    scene=json.loads((HERE/'scenes.json').read_bytes())
    gates=json.loads((HERE/'admission.json').read_bytes())['admission']
    all_rows=[]
    for db in (0,10,20):
        for u in range(1,7):
            C=model(scene[u-1],db)['protected']
            q=saved[len(all_rows)]if saved else None
            rows=[]
            for j,w in enumerate(WATTS):
                t=q['limits'][j]if q else bracket(C,w)
                need(t['watts']==w and all(not (t['lower']<=a<=t['upper'])for a in (.5,TARGET)),
                     'unambiguous')
                audit(C,t)
                if rows:need(rows[-1]['upper']<t['lower'],'power trend')
                if w==25.:
                    for a in gates:
                        if a['U']==u and a['db']==db:
                            need((a['target']<=t['lower'])==a['feasible'],'admission identity')
                rows.append(t)
            all_rows.append(dict(U=u,db=db,limits=rows))
    return all_rows


def load():
    return [z for db in (0,10,20)
        for z in json.loads((HERE/f'protection-bounds-{db}.json').read_bytes())]


def figure(items):
    from plots import Canvas,axis,curve,BLUE,GOLD,PURPLE,GREEN,ORANGE,MUTED,INK
    palette=[BLUE,GREEN,GOLD,ORANGE,PURPLE]
    values=[10*math.log10(t['lower'])for s in items for t in s['limits']]
    step=2 if max(values)-min(values)<18 else 4
    a=step*math.floor(min(*values,-3.0103)/step)
    b=step*math.ceil(max(*values,3.)/step)
    c=Canvas(1152,634,'Figure 10    |    Which service targets fit all protected links?',
        'Maximum common SINR in dB     ·     Ratio of average powers     ·     All available power goes to protected beams.')
    for j,w in enumerate(WATTS):
        x=35+140*j
        c.line(x,112,x+26,112,palette[j],2.3)
        c.dot(x+13,112,palette[j],3.7,w is None)
        c.label(x+36,117,f'{w:g} W' if w else 'Infinite power',14,palette[j],bold=True)
    for x,w,text in ((785,2,'+3 dB'),(928,1,'0.5 linear')):
        c.line(x,112,x+35,112,INK,1.6,'6 4' if w==2 else '2 4')
        c.label(x+45,117,text,14,INK)
    for i,db in enumerate([0,10,20]):
        xy=axis(c,69+i*373,203,300,285,f'Satellite factor    {db} dB',range(1,7),range(a,b+1,step),'Hotspot users')
        X,Y=xy
        c.line(X(1),Y(3.),X(6),Y(3.),INK,1.5,'6 4')
        c.line(X(1),Y(10.*math.log10(.5)),X(6),Y(10.*math.log10(.5)),INK,1.5,'2 4')
        for j in range(5):
            pts=[(s['U'],10*math.log10(s['limits'][j]['lower']))for s in items if s['db']==db]
            curve(c,xy,pts,palette[j],'points' if j<4 else 'dashed',4.2)
    c.label(34,583,'Each panel has 16 receivers. The number of protected links falls from 15 to 10 as the hotspot count increases.',15,INK)
    c.label(34,609,'A target above the full-power curve rules out simultaneous service under this moment model, even with silent hotspot beams.',14,MUTED)
    return c.finish()


if __name__=='__main__':
    old=load()
    need(old==generate(old),'records')
    need((HERE/'protection-bounds.svg').read_text('utf8')==figure(old),'plot')
    print('Power brackets',sum(len(t['limits'])for t in old),'worst gap',
          max(y['width']for q in old for y in q['limits']))
