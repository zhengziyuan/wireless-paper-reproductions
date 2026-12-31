"""Recover the statistics represented by an archived beam. Does not run MATLAB code."""
import io
import math
import argparse
from pathlib import Path
import json
import numpy as np
from scipy.io import loadmat,savemat,whosmat

NAMES=('G_sr_LoS H_u_LoS r_u_LoS Xi_u Xi_chol_u Upsilon phi W beta_S beta_G mu_G_u mu_S_0 mu_S_u '
       'pos_unit pos_array pos_user pos_RIS lambda_c P_T iterations SINR achievable_rate sum_rate x final_record_capacity '
       'U K M N J max_Capa_real final_record').split()


def need(cond,label):
    if not cond:raise ValueError(label)


def mx(a):
    return float(np.max(abs(a)))


def read_packet(raw):
    s=io.BytesIO(raw)
    names=[k for k,shape,t in whosmat(s)if k in NAMES and t in (
        'double','single','int8','int16','int32','int64','uint8','uint16','uint32','uint64')]
    z=loadmat(io.BytesIO(raw),variable_names=names)
    return {k:z[k].astype(complex if np.iscomplexobj(z[k])else float)for k in names}


def layout(q):
    return {k:q[k].tolist() for k in ('pos_user','pos_array','pos_unit','pos_RIS','lambda_c','mu_S_u','mu_S_0')}


def los(v):
    coeff=2j*np.pi/np.asarray(v['lambda_c']).item()
    def law(a,b):
        dist=np.linalg.norm(np.array(v[a])[:,None,:]-np.array(v[b])[None,:,:],axis=2)
        return np.exp(coeff*dist)
    return law('pos_array','pos_user'),law('pos_array','pos_unit'),law('pos_unit','pos_user')


def moments(h,g,r,mu,m0,mg,b,c,p):
    # Independent direct-plus-cascade expansion in column-channel convention.
    a=h*math.sqrt(mu*b/(1.+b))+(g@(p.conj()*r))*math.sqrt(m0*mg*b*c/((1+b)*(1+c)))
    diffuse=(mu+m0*mg*len(r))/(1+b)
    return np.outer(a,a.conj())+np.eye(len(h))*diffuse+(g@g.conj().T)*(m0*mg*b/((1+b)*(1+c)))


def pairs(W,cov,first):
    rows=[]
    for j,C in enumerate(cov,first):
        got=np.sum(W.conj()*(C@W),axis=0)
        need(mx(got.imag)<1.e-8 and got.real.min()>-1.e-8,'real received powers')
        rows.append([float(got[j].real),math.fsum(float(t.real)for m,t in enumerate(got)if m!=j)])
    return np.asarray(rows)


def values(t):
    s,i=t.T
    need(i.min()>0,'nonzero interference')
    return [float(np.log2(1+s/(i+b)).sum())for b in (0.,1.)]


def state(q):
    u=int(q['U'].item())
    k=16-u
    need(1<=u<=6 and q['K'].item()==k and q['M'].item()==25,'one surface, sixteen receivers')
    h=q['H_u_LoS'];g=q['G_sr_LoS'];r=q['r_u_LoS']
    b,c,mg,m0=[float(q[z].item())for z in ('beta_S','beta_G','mu_G_u','mu_S_0')]
    m=q['mu_S_u'].ravel()
    a,d,e=los(layout(q))
    z=dict(U=u,beta_S=b,beta_G=c,mu_G=mg,los_error=[mx(h-a),mx(g-d),mx(r-e[:,k:])])
    if 'W' not in q:return dict(z,beam=None)
    W=q['W'];need(W.shape==(16,16),'one beam per stream')
    p=q['phi'].ravel()
    Xi=q['Xi_u'].reshape(16,16,u).transpose(2,0,1)
    L=q['Xi_chol_u'].reshape(16,16,u).transpose(2,0,1)
    A=L.conj().transpose(0,2,1)
    lower=mx(L@A-Xi)
    upper=mx(A@L-Xi)
    need(min(lower,upper)<1.e-7,'stored square root')
    need(mx(Xi-Xi.conj().transpose(0,2,1))<1.e-8,'Hermitian moments')
    test=np.array([moments(h[:,k+j],g,r[:,j],m[k+j],m0,mg,b,c,p)for j in range(u)])
    ground=np.array([m[j]*(np.eye(16)+b*np.outer(h[:,j],h[:,j].conj()))/(1+b)for j in range(k)])
    hot=pairs(W,Xi,k);other=pairs(W,ground,0)
    legacy,unit=values(hot)
    power=float(np.sum(abs(W)**2))
    gamma=q['Upsilon'].ravel()[:k]
    need(mx(gamma-gamma[0])<1.e-14,'same protected target')
    flat=np.sum(W[:,:k].conj()*h[:,:k],axis=0)
    left=np.sqrt(1+b/gamma)*flat.real
    right=np.sqrt(2*b*power+(1+1/gamma)*np.sum(abs(W[:,:k])**2,axis=0)+(1+b)/m[:k])
    guard=float(np.min(other[:,0]/(1+other[:,1])))
    rate=float(q['sum_rate'].real.item())
    need(legacy>=unit-1.e-10,'effect of noise')
    z['beam']=dict(rate=rate,recorded_terminal=float(q['max_Capa_real'].real.ravel()[-1]),
        unit=unit,zero=legacy,hot=hot.tolist(),other=other.tolist(),power=power,budget=float(q['P_T'].item()),
        min_protected=guard,target=float(gamma[0]),cone_margin=float(np.min(left-right)),imaginary=mx(flat.imag),
        phase_error=mx(abs(p)-1),moment_difference=mx(test-Xi),root_error=min(lower,upper),
        factor='lower' if lower<=upper else 'upper',steps=int(q['iterations'].item()),
        recorded_sinr_error=mx(hot[:,0]/(1+hot[:,1])-q['SINR'].ravel()))
    return z


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file',type=Path)
    parser.add_argument('--exchange',type=Path)
    args=parser.parse_args()
    data=read_packet(args.file.read_bytes())
    print(json.dumps(state(data),allow_nan=False,indent=2))
    if args.exchange:
        with args.exchange.open('xb')as f:savemat(f,{'s1':data},do_compression=True)
