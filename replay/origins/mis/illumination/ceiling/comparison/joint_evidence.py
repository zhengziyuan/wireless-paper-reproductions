"""Combine certified signal bounds for the 24 settings of Figures 15 and 16.

The comparison is between maxima for the same worst-target SINR. Inputs
contain outward bounds. No digitized points, graphics or fitted ordinates
are read. The numerator and denominator of every ratio are compared as
integers using the printed decimals exactly.
"""
from pathlib import Path
import argparse
import csv
from decimal import Decimal as D
from fractions import Fraction
from html import escape
from io import StringIO

HERE=Path(__file__).resolve().parent
MODELS=('planar','phase','spread')
GAINS=('declared','archived')
SOURCES=('../ceilings.csv','../nearby.csv','../opposite.csv','../priced/limits.csv','../priced/attained.csv')


def check(cond,label):
    if not cond:
        raise ValueError(label)


def unique(records,extract):
    out={}
    for r in records:
        key=extract(r)
        check(key not in out,key)
        out[key]=r
    return out


def charge(b,c):
    """Exact floor of a percentage improvement in 0.001 percentage points."""
    check(b>c>0,'strict order')
    rate=Fraction(b)/Fraction(c)-1
    q=(100000*rate.numerator)//rate.denominator
    check(q>0 and (q*Fraction(c)<=100000*(Fraction(b)-Fraction(c))<(q+1)*Fraction(c)),
          'conservative display')
    return f'{q//1000}.{q%1000:03d}'


def compare(data):
    def tag(r):
        f,n=int(r['figure']),int(r['point'])
        mode=r.get('mode',r.get('density','planar'))
        regime=r['coefficient']
        k,p=(4,15+3*n)if f==15 else(n+1,30)
        check(f in (15,16)and 0<=n<6 and regime in GAINS and mode in MODELS,'axes')
        check((int(r['targets']),int(r['dBm']))==(k,p),'same target count and power')
        return (f,n,mode,regime)

    first,near,back,priced,attained=data
    check(tuple(map(len,data))==(24,48,84,3,3),'coverage of input tables')
    check(all('density'not in t for t in first)and all(t['density']in MODELS[1:]for t in near),'distance')
    upper=unique(first+near,tag)
    lower=unique(back,lambda r:tag(r)+(int(r['bits']),))
    extra=unique(priced,lambda r:r['model'])
    actual=unique(attained,lambda r:r['model'])
    rows=[]
    for bits in (1,2):
        for g in GAINS:
            for m in MODELS:
                for f in (15,16):
                    for n in range(6):
                        key=(f,n,m,g)
                        a=upper[key]
                        b=lower.get(key+(bits,))
                        u,v=D(a['mis_upper']),D(a['ris2_lower'])
                        check(D(a['shared_upper'])<=u,'shared stops')
                        check(int(a['ris2_above_all_mis'])==int(v>u),'basic test')
                        if b is not None:
                            check(b['mis_above_all_ris']=='1'and(bits==1 or v<=u),'reverse order')
                            win,how='MIS','electronic ceiling'
                            left,right=D(b['mis_lower']),D(b['ris_upper'])
                            check(left<=u and(bits==1 or v<=right),'consistent intervals')
                        elif v>u:
                            check(bits==2,'two-bit only')
                            win,how='RIS','geometric ceiling'
                            left,right=v,u
                        else:
                            check((f,n,g,bits)==(16,5,'archived',2),'only final group')
                            r=extra[m]
                            hi=D(r['mis_upper'])
                            check(hi>=D(a['shared_upper'])and hi<=D(r['lift_upper'])<=D(r['first_upper'])<=u,
                                  'tighter upper')
                            check(v==D(r['ris2_floor'])and v-hi>=D(r['gap_floor'])>0 and
                                  r['ris2_above_all_mis']=='1','priced test')
                            win,how='RIS','interference prices'
                            pair=actual[m]
                            left,right=D(pair['ris2_lower']),hi
                            check(left>=v and hi==D(pair['mis_ceiling']) and D(pair['mis_lower'])<=hi and
                                  left-hi>=D(pair['linear_margin_floor'])>0 and
                                  D(pair['ris2_dB_lo'])>D(pair['mis_ceiling_dB'])>D(pair['mis_dB_hi']) and
                                  D(pair['guaranteed_dB_floor'])>0,'scored words')
                        rows.append(dict(figure=f,point=n,targets=a['targets'],dBm=a['dBm'],coefficient=g,
                            model=m,bits=bits,winner=win,feasible_lower=str(left),other_upper=str(right),
                            margin=str(left-right),advantage_pct_floor=charge(left,right),proof=how))
    for m in MODELS:
        group=[v for v in rows if v['model']==m]
        check(len(group)==48 and
              [sum(v['bits']==b and v['winner']=='MIS' for v in group)for b in (1,2)]==[24,4] and
              sum(v['proof']=='interference prices' for v in group)==1,'hardware results')
    return rows


def read_inputs(folder=HERE):
    data=[]
    for name in SOURCES:
        with (folder/name).open(encoding='utf8',newline='')as stream:
            data.append(list(csv.DictReader(stream)))
    return data


def tabulate(rows):
    buf=StringIO(newline='')
    w=csv.DictWriter(buf,list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


INK='#193345'
GREY='#445F6D'
GRID='#CEDCE1'
SEA='#00665C'
TOAST='#924025'
FOG='#DCF1EB'
ROSE='#FAE8DE'
BLUE='#244B81'
LILAC='#613F81'
NAMES=['Plane wave','10 m, phase','10 m, full']


def caption(v):
    # Drop positive decimal places without rounding upward.
    a,b=v.split('.')
    return a+'.'+b[:1 if int(a)>=10 else (2 if int(a) else 3)]


class Chart:
    def __init__(self,w,h,head,blurb):
        self.s=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" aria-labelledby="title description" role="img">',
                '<title id="title">'+escape(head)+'</title>',
                '<desc id="description">'+escape(blurb)+'</desc>',
                f'<rect x="0" y="0" width="{w}" height="{h}" fill="#FFFFFF"/>',
                '<g font-family="DejaVu Sans, Arial, sans-serif">']
        self.text(36,47,head,31,weight=700)

    def text(self,x,y,t,size=16,c=INK,side='start',weight=400):
        self.s.append(f'<text x="{x:g}" y="{y:g}" font-size="{size}" font-weight="{weight}" text-anchor="{side}" fill="{c}">{escape(str(t))}</text>')

    def box(self,x,y,w,h,ink):
        self.s.append(f'<rect x="{x:.4f}" y="{y:.4f}" width="{w:.4f}" height="{h:g}" fill="{ink}"/>')

    def finish(self):
        return '\n'.join(self.s+['</g></svg>',''])


def overview(rows):
    page=Chart(1470,1004,'Which hardware gives the stronger worst-target echo?',
        'Each cell identifies the winner and a guaranteed lower bound on its percentage advantage in linear SINR.')
    text,box=page.text,page.box
    text(36,84,'Figures 15–16   /   Each cell shows the winner and its minimum percentage advantage in linear SINR.',19,GREY)
    for pos,b,c,name in [(37,FOG,SEA,'M   Sliding MIS, two fixed phase maps and nine stops'),
                         (732,ROSE,TOAST,'E   Electronic RIS, a separate word per target')]:
        box(pos,103,651,38,b)
        text(pos+16,129,name,18,c,weight=700)
    def cx(i):
        return 336+92*i+int(i>=6)*25
    text(36,182,'Electronic control',18,weight=700)
    text(36,211,'Echo gain / propagation',16,GREY)
    for j,(title,grid)in enumerate([('Figure 15   /   Power (dBm), 4 targets',range(15,31,3)),
                                    ('Figure 16   /   Target count, 30 dBm',range(1,7))]):
        base=cx(6*j)
        text(base+230,180,title,18,INK,'middle',700)
        for i,t in enumerate(grid):
            text(base+92*i,212,t,17,GREY,'middle',700)
    check(len(rows)==144,'cell count')
    for pos,r in enumerate(rows):
        group,j=divmod(pos,36)
        mode,i=divmod(j,12)
        check((r['bits'],r['coefficient'],r['model'],r['figure'],r['point'])==
              (group//2+1,GAINS[group%2],MODELS[mode],15+i//6,i%6),'cell position')
        if j==0:
            y=237+166*group
            tag='Single PRI'if r['coefficient']=='declared'else'Archived'
            box(36,y-13,1384,1,GRID)
            text(36,y+10,str(r['bits'])+' bit   /   '+tag,17,BLUE,weight=700)
        x,y=cx(i),269+166*group+40*mode
        if i==0:
            text(51,y+6,NAMES[mode],17,GREY)
        mis=r['winner']=='MIS'
        box(x-44,y-18,88,36,FOG if mis else ROSE)
        label=('M'if mis else'E')+' '+caption(r['advantage_pct_floor'])
        text(x,y+6,label,16,SEA if mis else TOAST,'middle',600)
    box(36,883,1384,1,GRID)
    text(36,918,'Percentage floor = 100 × (winner’s feasible lower bound / other hardware’s upper bound − 1), rounded down.',18,weight=600)
    text(36,953,'The 10 m checks use exact path phases. The full model also includes spreading loss. The two gain conventions are separate.',17,GREY)
    text(36,982,'Each propagation model has 24 settings. The same setting can appear in both bit-depth tests.',17,GREY)
    return page.finish()



def gap(data):
    page=Chart(1360,864,'A 2.70 dB computed gap between feasible designs',
               'Six targets, archived gain. The gap guaranteed for all continuous phases is smaller than the observed difference.')
    text,box=page.text,page.box
    text(36,82,'Figure 16   /   Six targets   /   30 dBm   /   Archived coefficient   /   Compare the two-bit RIS with the sliding MIS',18,GREY)
    text(36,134,'A     Scores of the returned controls',21,weight=700)
    text(36,164,'Each pair uses the same propagation model. A better sliding design could narrow this gap.',17,GREY)
    cases=unique(data[-1],lambda r:r['model'])
    rows=[cases[m]for m in MODELS]

    def panel(top,lo,hi,step,field,legend,caption):
        left=268
        right=1038
        def project(x):
            return left+(right-left)*(float(x)-lo)/(hi-lo)
        text(36,top-30,legend,16,SEA,weight=700)
        text(790,top-30,'Electronic RIS, feasible',16,TOAST,'middle',700)
        text(1202,top-30,caption,16,BLUE,'middle',700)
        index=0
        while lo+index*step<hi+1e-8:
            tick=lo+index*step
            x=project(tick)
            box(x-.5,top,1,194,GRID)
            text(x,top+216,f'{tick:.2f}',15,GREY,'middle')
            index+=1
        for i,r in enumerate(rows):
            y=top+32+65*i
            text(36,y+6,NAMES[i],18,weight=600)
            x1,x2=(project(r[k])for k in (field,'ris2_dB_lo'))
            check(left<x1<x2<right,'within panel')
            box(x1,y-2.5,x2-x1,5,'#8CA6B4')
            box(x1-6,y-8,12,16,SEA)
            box(x2-6,y-8,12,16,TOAST)
            for x,k,d,c,anchor in [(x1,field,-14,SEA,'end'),(x2,'ris2_dB_lo',14,TOAST,'start')]:
                text(x+d,y-10,f'{D(r[k]):.5f}',16,c,anchor,600)
            if field=='mis_ceiling_dB':
                lower=min(D(r['guaranteed_dB_floor']),D(r['ris2_dB_lo'])-D(r[field]))
                msg='≥ '+str(lower.quantize(D('0.00001'),rounding='ROUND_FLOOR'))+' dB'
            else:
                msg=f"{D(r['attained_dB_lo']):.5f} dB"
            text(1202,y+6,msg,18,BLUE,'middle',700)

    panel(219,17.5,21.0,.5,'mis_dB_lo','Sliding MIS, feasible','Observed difference')
    text(36,487,'B     What remains even if the sliding MIS is optimized globally?',21,weight=700)
    text(36,517,'The left endpoint now bounds every sliding design from above. The scale is enlarged. Scores are in dB.',17,GREY)
    panel(570,20.60,20.76,.02,'mis_ceiling_dB','Sliding MIS, upper bound','Guaranteed difference')
    text(36,831,'The RIS may change its full word for each target. MIS phase maps stay fixed. Full propagation includes spreading loss.',16,GREY)
    return page.finish()


def products(folder=HERE):
    data=read_inputs(folder)
    rows=compare(data)
    return {'winners.csv':tabulate(rows),'hardware.svg':overview(rows),'guarantee.svg':gap(data)}


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out',type=Path,help='write new products into a fresh folder')
    folder=cli.parse_args().out
    fresh=products()
    if folder:
        folder.mkdir(parents=True)
    for name,s in fresh.items():
        if folder:
            (folder/name).write_bytes(s.encode('utf8'))
        else:
            check((HERE/name).read_bytes()==s.encode('utf8'),name)
    print('Checked 144 strict comparisons across 3 propagation models, 2 bit depths and 24 settings')

