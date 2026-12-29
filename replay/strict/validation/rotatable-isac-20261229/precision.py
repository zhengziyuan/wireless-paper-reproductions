"""Full-path arithmetic at a requested decimal precision for the 95 fixed trials.

Optional mpmath dependency. Arrays are promoted from their stored binary64
values, including any small differences in the radii of the saved phases.
"""
import argparse
from mpmath import mp
from fields import load, need


def rotation(r):
    a,b,c=[mp.mpf(t) for t in r]
    sa,ca,sb,cb,sc,cc=mp.sin(a),mp.cos(a),mp.sin(b),mp.cos(b),mp.sin(c),mp.cos(c)

    def turn(point):
        x,y,z=[mp.mpf(t) for t in point]
        x,y=cc*x-sc*y,sc*x+cc*y
        z,x=cb*z-sb*x,sb*z+cb*x
        y,z=ca*y-sa*z,sa*y+ca*z
        return (x,y,z)
    return turn


def array(c,side,r):
    turn=rotation(r)
    points=[tuple(a+b for a,b in zip(turn(p),c[side+'_center'])) for p in c[side+'_coordinates']]
    normal=turn((0,0,1))
    factor=2*mp.pi/mp.mpf(c['wavelength'])

    def response(direction):
        d=list(map(mp.mpf,direction))
        cosine=mp.fdot(d,normal)
        if cosine<=0:
            return [mp.mpc(0)]*len(points)
        gain=mp.sqrt(mp.mpf(c['maximum_gain'])*cosine**c['directivity_exponent'])
        return [gain*mp.expj(factor*mp.fdot(d,p)) for p in points]
    return response


def vec(real,imag):
    return [mp.mpc(a,b) for a,b in zip(real,imag,strict=True)]


def base(c,st,r,iota):
    bs=array(c,'bs',r[:3])
    ris=array(c,'ris',r[3:])
    streams=list(zip(*(vec(x,y) for x,y in zip(st['w_re'],st['w_im'],strict=True))))
    k=len(c['noise'])
    p=c['paths_per_link']

    def links(response,side):
        res=[]
        for u in range(k):
            coeff=vec(c[side+'u_gain_re'][u],c[side+'u_gain_im'][u])
            rays=[response(d) for d in c[side+'u_directions'][u]]
            res.append([mp.fdot(coeff,column) for column in zip(*rays)])
        return res+[response(d) for d in c[side+'t_directions']]

    def beams(a):
        return [mp.fdot(s,a,conjugate=True) for s in streams]

    direct=[beams(z) for z in links(bs,'b')]
    ground=links(ris,'r')
    br=vec(c['br_gain_re'],c['br_gain_im'])
    incident=[beams(bs(d)) for d in c['br_directions']]
    scattered=[ris(d) for d in c['rb_directions']]
    # The outgoing amplitude at each element is the sum of bridge paths.
    b=[[mp.fsum(mp.conj(br[j])*incident[j][u]*e[j] for j in range(p))
        for u in range(len(streams))] for e in zip(*scattered)]
    desired=list(map(mp.mpf,c['desired_pattern']))
    iota=mp.mpf(iota)
    noise=list(map(mp.mpf,c['noise']))
    norm=iota*iota*mp.fdot(desired,desired)

    def evaluate(theta):
        incoming=[[a*mp.conj(t) for a,t in zip(col,theta)] for col in zip(*b)]
        rate,mse=mp.zero,mp.zero
        for index,(d,g) in enumerate(zip(direct,ground)):
            samples=[abs(x+mp.fdot(col,g,conjugate=True))**2 for x,col in zip(d,incoming)]
            if index<k:
                signal=samples.pop(index)
                rate+=mp.log1p(signal/(mp.fsum(samples)+noise[index]))/mp.log(2)
            else:
                mse+=(mp.fsum(samples)-iota*desired[index-k])**2
        return rate-c['rho']*mse/norm
    return evaluate


def compute(c,packet,phase,digits):
    with mp.workdps(digits):
        st=packet['state']
        fn=base(c,st,st['rotation'],packet['iota'])
        t=vec(st['theta_re'],st['theta_im'])
        value=fn(t)
        increments=[]
        max_gap=mp.zero
        count=0
        for row in packet['trials']:
            if phase:
                trial=fn(vec(row['theta']['re'],row['theta']['im']))
                scalar=mp.mpf(packet['slope'])*row['alpha']
            else:
                trial=base(c,st,row['r'],packet['iota'])(t)
                scalar=mp.fdot([mp.mpf(a)-mp.mpf(b) for a,b in zip(row['r'],st['rotation'])],
                               list(map(mp.mpf,packet['gradient'])))
            delta=trial-value
            accepted=(delta>=mp.mpf(packet['control']['armijo'])*scalar)
            need(accepted==row['reference_accept'],('decision',row['index'],mp.nstr(delta,12)))
            count+=int(accepted)
            max_gap=max(max_gap,abs(delta-mp.mpf(row['mp'+str(digits)])))
            increments.append(mp.nstr(delta,digits))
        need(max_gap<mp.mpf(10)**(12-digits),('increments',mp.nstr(max_gap,12)))
        return dict(digits=digits,accepted=count,trials=len(increments),values=increments,
                    max_delta_error=mp.nstr(max_gap,10))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--digits',choices=[80,100],type=int,default=80)
    ap.add_argument('--case',choices=['014','045','both'],default='both')
    args=ap.parse_args()
    a,b=load('endpoints.json'),load('trials.json')
    for code,k in [('014','rotation'),('045','phase')]:
        if args.case in (code,'both'):
            info=compute(a['scenes'][code],b[k],k=='phase',args.digits)
            print(code,info['accepted'],'of',info['trials'],'accepted, maximum delta difference',info['max_delta_error'])
