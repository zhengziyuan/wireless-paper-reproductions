"""One-parameter contrast of phase conventions with common random starts."""
import csv
import io
from plots import Canvas,axis,curve,MUTED,INK,GREEN,PURPLE,ORANGE,BLUE,GREY,HERE
import math


def draw(states,effects):
    def parse(text):return list(csv.DictReader(io.StringIO(text)))
    t=parse(states);d=parse(effects)
    h=857
    c=Canvas(1152,h,'Figure 10    |    Which channel does each surface cell see?',
        'Fresh alternating solutions    /    50 matched starts per setting    /    The historical diagonal constraint is held fixed.')
    for j,(col,label)in enumerate([(PURPLE,'Single tap'),(GREEN,'Full column'),(INK,'Saved terminal'),(MUTED,'Paper reading')]):
        x=36+j*254
        if j<2:c.line(x,111,x+28,111,col,2.5)
        c.dot(x+14,111,col,5 if j==3 else 3.8,j==3)
        c.label(x+37,116,label,14,col,bold=True)
    vals=[float(v[k])for k in ('reading','best','saved')for v in t if v[k]]
    c.label(43,161,'Largest pre-update SIR score among the 50 starts    /    bit/s/Hz',15,INK,bold=True)
    c.label(43,488,'Paired difference in final noisy rate    /    Full column minus single tap    /    bit/s/Hz',15,INK,bold=True)
    want=[v for v in d if v['metric']=='noise_included']
    z=[0.]+[float(v[k])for v in want for k in ('lo','hi')]
    inc=next(q for q in (.005,.01,.025,.05,.1,.2,.5,1,2,3,4,6)if max(z)-min(z)<=6*q)
    ticks=[round(inc*i,8)for i in range(math.floor(min(z)/inc),math.ceil(max(z)/inc)+1)]
    for j,xdb in enumerate([0,10,20]):
        x=83+368*j
        y=axis(c,x,226,292,163,f'Satellite factor {xdb} dB',range(1,7),
                 range(0,2*math.ceil(max(vals)/2)+1,2),'Hotspot users',(.75,6.25))
        for t0,key,col,style in [('scalar','reading',MUTED,'paper'),('scalar','best',PURPLE,'points'),
                                 ('column','best',GREEN,'points')]:
            sub=[r for r in t if r['taps']==t0 and int(r['db'])==xdb]
            curve(c,y,[(int(r['U']),float(r[key]))for r in sub],col,style,5.5 if style=='paper'else 3.4)
        for v in sub:
            if v['saved']:c.dot(y[0](int(v['U'])),y[1](float(v['saved'])),INK,2.7)
        a,b=axis(c,x,551,292,164,f'Satellite factor {xdb} dB',range(1,7),ticks,'Hotspot users',(.75,6.25))
        c.line(x,b(0),x+292,b(0),MUTED,1.3)
        for r in want:
            if int(r['db'])!=xdb:continue
            i=a(int(r['U']));v=b(float(r['mean']))
            low,high=b(float(r['lo'])),b(float(r['hi']))
            color=GREEN if float(r['mean'])>=0. else ORANGE
            c.line(i,low,i,high,color,1.8)
            for p in [low,high]:c.line(i-5,p,i+5,p,color,1.5)
            c.dot(i,v,color,3.8)
    c.label(32,806,'Top panels use the historical scoring rule. The saved five-user terminal records are missing at all three factors.',15)
    c.label(32,831,'Bottom panels evaluate the accepted phases with noise. Intervals span ±1.96 paired standard errors across starts.',14,MUTED)
    return c.finish()


if __name__=='__main__':
    s=draw(*[(HERE/f'diagonal-{k}.csv').read_text('utf-8')for k in ('states','effects')])
    assert s==(HERE/'diagonal.svg').read_text('utf-8')
    print(len(s))
