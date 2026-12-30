"""Panel mapping, cross-panel tests and independent power constraints for v1."""
from pathlib import Path
from math import prod
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from beams import read,patterns,response,require,RHO,positions
from geometry import enumerate_rows
from pair_users import validate


def ordered(angles,states):
    return np.column_stack([patterns(states[s],angles)for s in ('MIS','SMS')])


def errors(ref,z,tol):
    a=abs(ref-z)
    return dict(count=int(a.size),above=int((a>tol).sum()),maximum=float(a.max()),
                by_line=[float(v)for v in a.max(axis=0)],
                worst=list(map(int,np.unravel_index(a.argmax(),a.shape))))


def beams(data,selected,original):
    out={}
    for i,row in enumerate(data['angles']):
        old=str(i+7)
        x=row['x'];ref=np.array(row['y']).T
        tests={l:errors(ref,ordered(x,q),1.e-5)for l,q in selected[old].items()}
        tests['asymmetry']=np.max(abs(ref-ref[::-1]),axis=0).tolist()
        if i:
            tests['versions']={k:errors(ref,q['linear'],1.e-5)for k,q in original.items()}
        out[str(6+i)]=tests
    return out


def configurations(data):
    for row in enumerate_rows():
        f=row['figure']-1
        if f<=7:
            continue
        s=row['second'];m=row['first'];k=row['K']
        if f==8:
            t,=[v for v in data['heatmaps']if v['M']==prod(m)and v['K']==k]
            value=t['gains'][s[0]-1][s[1]-1]
            err=.005
        elif f==9:
            t,=[v for v in data['splits']if v['x'][-1]*2==prod(m)+prod(s)]
            g=(8,16,32).index(k)+3*(row['scheme']-1)
            value=t['y'][g][t['x'].index(prod(s))]
            err=t['allowance']
        else:
            t=data['users']
            g=(36,16,4).index(prod(s))+3*(m[0]!=1)
            value=t['y'][g][t['x'].index(k)]
            err=t['allowance']
        yield dict(v1=f,point=row['point'],K=k,first=m,second=s,scheme=row['scheme'],
                   offsets=row['patterns'],value=value,allowance=err)


def relationships(data):
    out=[]
    for j,k in enumerate([8,16]):
        heat=data['heatmaps'][3+j]
        split=data['splits'][0]
        users=data['users']
        require(heat['M']==64 and heat['K']==k and split['x'][1]==8,'M=64')
        baseline=split['y'][j][0];e=split['allowance']
        for t,n in enumerate([6,4,2]):
            ratio=heat['gains'][n-1][n-1]
            snr=users['y'][3+t][users['x'].index(k)]
            g=users['allowance']
            lo=(snr-g)/(ratio+.005)
            hi=(snr+g)/(ratio-.005)
            out.append(dict(K=k,side=n,snr=snr,sms=baseline,gain=ratio,
                predicted=snr/baseline,implied_interval=[lo,hi],overlap=lo<=baseline+e and hi>=baseline-e))
    return out



def spectral(first,second,k):
    # Any common unimodular aperture has squared norm M. The mean user
    # power cannot exceed M times the largest eigenvalue of A'*A/K.
    # If shifts are possible, the amplitude can change by at most 2N.
    h=response(first,np.linspace(-60.,60.,k))
    eig=np.linalg.eigvalsh(h@h.conj().T)[-1]/k
    m=prod(first)
    n=0 if first==second else prod(second)
    sms=float(RHO*m*eig)
    ceiling=float(RHO*min(m,np.sqrt(m*eig)+2*n)**2)
    return sms,ceiling



def gains(data):
    peaks=[]
    for g in data['heatmaps']:
        t=np.asarray(g['gains'])
        m=len(t)
        require(t.shape==(m,m)and t[-1,-1]==1 and t.min()>=1,'SMS full-size')
        peaks.append(dict(M=g['M'],K=g['K'],mean=float(t.mean()),peak=float(t.max()),
                          cells=(np.argwhere(t==t.max())+1).tolist()))
    decreases=[]
    for i in range(0,len(peaks),3):
        a,b,c=(np.array(g['gains'])for g in data['heatmaps'][i:i+3])
        decreases.append(dict(M=peaks[i]['M'],cells=int(a.size),
                    nonincreasing=int(((a>=b)&(b>=c)).sum()),
                    rises_beyond_rounding=int(((b>a+.010001)|(c>b+.010001)).sum())))
    splits=[]
    for h in data['splits']:
        for j,k in enumerate([8,16,32]):
            a=np.array([h['y'][j],h['y'][j+3]])
            require(a[0,0]==a[1,0],'common SMS')
            i,r=map(int,np.unravel_index(a.argmax(),a.shape))
            splits.append(dict(total=2*h['x'][-1],K=k,sms=float(a[0,0]),best=float(a[i,r]),
                       scheme=i+1,N=h['x'][r],gain=float(a[i,r]/a[0,0])))
    return dict(heatmaps=peaks,user_trends=decreases,allocation=splits)


def bound_rows(data,pair):
    out=[]
    for r in configurations(data):
        k,m,n=r['K'],r['first'],r['second']
        require(r['offsets']==len(positions(m,n)),'offset count')
        if r['v1']==8:
            # No absolute SMS level is supplied in this panel.
            out.append(r)
            continue
        direct,upper=spectral(m,n,k)
        r['sms_upper']=direct
        if r['v1']==10:
            ix=(36,16,4).index(prod(n))
            ix+=6*(m[0]!=1)
            for tag,j,a,b in [('model',ix,m,n),('transposed',ix+3,m[::-1],n[::-1])]if m[0]==1 else [('model',ix,m,n)]:
                p=pair[j]
                require(p['state']['ms1']==a and p['state']['ms2']==b,'pair geometry')
                _,cap=spectral(a,b,k)
                # Every K uses the same two endpoints. A joint design
                # serving more users is also feasible for those two.
                limit=min(p['peak'],cap)
                r[tag]=dict(pair=p['peak'],spectral=cap,upper=limit,
                            excess=r['value']-limit,
                            excluded=r['value']-r['allowance']>limit+1.e-9)
        else:
            r['model']=dict(spectral=upper,upper=upper,excess=r['value']-upper,
                            excluded=r['value']-r['allowance']>upper+1.e-9)
        out.append(r)
    require([sum(p['v1']==f for p in out)for f in (8,9,10)]==[600,108,48],'mapping')
    return out


def analysis(data,two,matlab,directory=HERE.parent):
    selected=read(directory/'selected.json')
    prior=read(directory/'figure8-readings.json')
    errors=validate(two,matlab)
    tests=bound_rows(data,two)
    f11=selected['11']['python']['MIS']
    snr=float(patterns(f11,[-60,60]).max(axis=1).min())
    require(abs(f11['saved_binary']-snr)<1e-9,'earlier stop')
    require(snr<=errors[0]['peak']+1.e-9,'feasible control')
    return dict(angles=beams(data,selected,prior),two_users=errors,selected=snr,
                relationships=relationships(data),patterns=gains(data),rows=tests)


if __name__=='__main__':
    from verify_communications import compare
    q=analysis(read(HERE/'references.json'),read(HERE/'two.json'),read(HERE/'two-native.json'))
    from power_limits import apply_limits,start_comparison
    q['starts']=start_comparison(read(HERE/'two.json'))
    q.update(apply_limits(q,read(HERE/'weights.json'),read(HERE/'native-limits.json')))
    compare(q,read(HERE/'assessment.json'),1.e-9)
    print(len(q['rows']),'configurations,',sum(v['pairs']for v in q['two_users']),'ordered offset pairs')

