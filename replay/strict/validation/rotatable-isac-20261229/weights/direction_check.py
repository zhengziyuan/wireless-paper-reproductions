"""Two independent decimal central differences for the worst probe per lane and weight."""
from decimal import Decimal as D,localcontext
from checks import inputs,decode,need,NAMES
from same_state import probe
from weight_inputs import WEIGHTS


def components(matrix):
    return [[(D.from_float(float(x.real)),D.from_float(float(x.imag))) for x in col]
            for col in matrix.T]


def dot(a,b):
    x=D(0);y=D(0)
    for (ar,ai),(br,bi) in zip(a,b,strict=True):
        x+=ar*br+ai*bi
        y+=ar*bi-ai*br
    return x,y


def directional(row,lane,rho,digits):
    h,s,t,_=inputs(row['index'])
    w=decode(row[lane])
    a,z=components(w),components(probe(w))
    with localcontext() as ctx:
        ctx.prec=digits
        step=D('1e-17') if digits==60 else D('1e-26')
        weight=D.from_float(float(rho))
        users=components(h);rays=components(s)
        def trial(e):
            beams=[[(x+e*dx,y+e*dy)for (x,y),(dx,dy)in zip(k,v,strict=True)]
                   for k,v in zip(a,z,strict=True)]
            def power(v,k):
                x,y=dot(v,k)
                return x*x+y*y
            rate=D(0)
            for j,f in enumerate(users):
                other=D('.001')+sum(power(f,k)for m,k in enumerate(beams)if j!=m)
                rate+=(1+power(f,beams[j])/other).ln()
            p=[sum(power(y,k)for k in beams)for y in rays]
            gain=sum(v for v,b in zip(p,t,strict=True) if b)
            cost=1-gain**2/(2*sum(v*v for v in p))
            return rate/D(2).ln()-weight*cost
        return (trial(step)-trial(-step))/(2*step)

def selected(rows,points):
    out=[]
    for j,rho in enumerate(WEIGHTS):
        for k,lane in enumerate(NAMES):
            c=points[j]['derivatives'][k]
            i=c['worst']
            row=rows[j][i]
            need(row['index']==700+i and c['values'][2]==c['max_error'],'extreme probe')
            u=directional(row,lane,rho,60)
            v=directional(row,lane,rho,90)
            ref=c['values'][0]
            with localcontext() as ctx:
                ctx.prec=90
                cross=float(abs(u-v)/max(1,abs(v)))
            error=abs(ref-float(v))/max(1.,abs(ref))
            need(cross<1.e-23 and error<1.e-7,'decimal directional derivatives')
            out.append(dict(weight=rho,channel=i,lane=lane,analytic=ref,
                            binary_error=c['max_error'],decimal60=float(u),decimal90=float(v),
                            decimal_gap=cross,error=error))
    return out

