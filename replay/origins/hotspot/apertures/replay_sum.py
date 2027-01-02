"""Compact control tables retaining every share and phase for independent checks."""
import argparse
import io
from finite_sum import *

HEADER=['draw','passed','blocked','steps','evaluations','gap','phase_norm','sum_rate','power','margin']
HEADER+=['share'+str(j)for j in range(6)]
HEADER+=['angle'+str(j)for j in range(25)]


def filename(level,method):
    need(method in CASES and level in range(1,8),'control')
    return f'level-{level}-{method}.csv'


def table(sol):
    n=len(sol['steps'])
    data=np.column_stack([np.arange(n),sol['stopped'],sol['blocked'],
        sol['steps'],sol['evaluations'],sol['gap'],sol['angle'],sol['rates'].sum(axis=1),
        sol['power'],sol['margin'],sol['weights'],sol['theta']])
    need(np.isfinite(data).all()and data.shape==(n,len(HEADER)),'output matrix')
    buf=io.StringIO()
    np.savetxt(buf,data,header=','.join(HEADER),comments='',delimiter=',',
         fmt=['%d']*5+['%.14g']*(len(HEADER)-5))
    return buf.getvalue()


def read_table(text):
    need(text.splitlines()[0]==','.join(HEADER),'table columns')
    a=np.loadtxt(io.StringIO(text),delimiter=',',skiprows=1,ndmin=2)
    n=len(a)
    need(a.shape==(n,41)and np.array_equal(a[:,0],np.arange(n)),'ordered realization IDs')
    need(np.all(np.isfinite(a)) and np.all(a[:,1:5]==a[:,1:5].astype(int))
         and np.min(a[:,1:5])>=0 and np.max(a[:,1:3])<=1,'finite and integer')
    need(np.max(a[:,3])<=600 and np.all(a[:,4]>=a[:,3]+1),'step budget')
    need(np.array_equal(a[:,1]==1,(a[:,2]==0)&(a[:,5]<=1.e-5)&(a[:,6]<=1.e-5)),
         'stopping flags')
    w=a[:,10:16]
    need(w.min()>=0. and max(abs(w.sum(axis=1)-1.))<1.e-11,'shares')
    return a


def audit(level,method,text,prepared):
    H,G,B,t,p=adjusted(level,method,*prepared[:3])
    a=read_table(text)
    theta=a[:,16:]
    w=a[:,10:16]
    # Start with the protected-only solution and no previous price vector.
    y=evaluate(H,G,B,theta,w,p)
    gap,angle=residuals(y,w,True)
    W,R,margin,power=downlink(combine(H,G,B,theta),y,10)
    values=np.c_[gap,angle,R.sum(axis=1),power,margin]
    err=np.max(abs(values-a[:,5:10]),axis=0)
    need(err.max()<2.e-7 and margin.min()>-1.e-8 and max(abs(power-P))<1.e-8,
         'recovery from phase and share table')
    return err,a


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--level',type=int,default=7,choices=range(1,8))
    ap.add_argument('--control',choices=CASES,default='focus')
    ap.add_argument('--draws',type=int,metavar='N',choices=range(2,1001),default=32)
    ap.add_argument('--save',type=Path)
    arg=ap.parse_args()
    with limits(P,TARGET):
        prep=geometry(arg.level,arg.draws,True)
        result=table(representation(arg.level,arg.control,arg.draws,prep))
        errors,data=audit(arg.level,arg.control,result,prep)
        print('Mean rate',np.mean(data[:,7]),'converged',int(sum(data[:,1])),'of',len(data))
        print('Cold checks',errors,'max phase approximation in radians',prep[-1])
        if arg.save:
            with arg.save.open('x',encoding='utf8',newline='')as h:h.write(result)
