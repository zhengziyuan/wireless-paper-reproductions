"""Supplemental panels from the physical controls and recorded solver traces."""
from pathlib import Path
import argparse
import csv
import json
import numpy as np
from channels import need
from drawing import Chart,nice,panel,STYLE,TEAL,SLATE,BLUE,ORANGE,PURPLE,GOLD,LIGHT,INK
from plan import layout,GROUPS,STANDARD
from figures import LABELS,METRIC
from records import tables
from comparison import summary,paired
from budget import CASES
from model import Scene

HERE=Path(__file__).resolve().parent


def read(s):
    return json.loads((HERE/s).read_bytes())


def combine(paths):
    rows=[]
    for p in sorted(paths):
        rows+=json.loads(p.read_bytes())
    return rows


def series(*lines):
    return [(j,x,y)for j,(x,y)in enumerate(lines)]


def row_range(values):
    return nice([y for j,x,z in values for y in z])


def historical(stats):
    _,keys=layout()
    col=read('historical.json')['array']['groups'][0]['means']
    d=Chart(1410,560,'Fixed arrays   /   What changes at b = 0?',
       '3 users   ·   Linear BS   ·   6 × 6 RIS   ·   30 dBm   ·   ρ = 10   ·   100 channels per point')
    d.legend(['Archived means, seeds 1–100','Corrected solver, two-sided gain','Corrected solver, visible side'])
    xx=list(range(4,9))
    for j in range(3):
        def current(label):
            return [stats['means']['joint'][keys[label,x,'Fix+Fix']][j]for x in xx]
        v=series((xx,col[j]),(xx,current('rear-array')),(xx,current('array')))
        panel(d,85+j*465,182,365,267,METRIC[j],xx,row_range(v),v,'Number of BS antennas')
    d.label(32,538,'Only the gain law changes between the two corrected runs. The archived solver and the corrected solver use different update rules.',15,SLATE)
    return d.end()


def controllers(stats):
    _,keys=layout()
    off=read('gates.json')
    score={(s['axis'],s['x'],s['baseline']):s['mixed_utility']for s in off}
    d=Chart(1240,929,'Removing the RIS or only the reflected user paths',
       'Weighted utility   ·   ρ = 10   ·   100 channels   ·   A sensing bridge is retained in the tap-off variants')
    d.legend(['Rot, full link','Rot, user taps off','Rot, absent','Fixed, full link','Fixed, user taps off','Fixed, absent'])
    for i,(axis,title,xlab)in enumerate([
        ('power0','2 × 2 BS, 2 users, b = 0','Power (dBm)'),
        ('power2','2 × 2 BS, 2 users, b = 2','Power (dBm)'),
        ('array','Linear BS, 3 users, b = 0','Number of BS antennas'),
        ('users','2 × 4 BS, 30 dBm, b = 2','Number of users')]):
        xx=list(GROUPS[axis][1])
        def curve(label):
            return [stats['means']['joint'][keys[axis,x,label]][0]for x in xx]
        v=[]
        for name,none in (('Rot+Rot','Rot+None'),('Fix+Fix','Fix+None')):
            v.extend([(xx,curve(name)),(xx,[score[axis,x,none]for x in xx]),(xx,curve(none))])
        v=series(*v)
        panel(d,80+610*(i%2),180+370*(i//2),500,240,title,xx,row_range(v),v,xlab)
    d.label(32,902,'Rot allows both existing poses to move. Fixed keeps both poses at zero. Absent physically removes the RIS.',15,SLATE)
    return d.end()


def shared():
    data=read('matched.json')
    rows={(z['axis'],z['scheme'],z['x']):z for z in data}
    d=Chart(1240,933,'Matching propagation when an array or a user is added',
       'Weighted utility   ·   30 dBm   ·   ρ = 10   ·   Independent optimization on 100 channels per point')
    d.legend(LABELS)
    for j,axis in enumerate(('array','users')):
        xx=list(GROUPS[axis][1])
        lines=[series(*[(xx,[rows[axis,s,x][mode]for x in xx])for s in STANDARD])
                        for mode in ('raw','matched')]
        yy=row_range(lines[0]+lines[1])
        for i,values in enumerate(lines):
            title=('Original draw order' if not i else 'Common propagation')+('   ·   b = 0'if not j else '   ·   b = 2')
            panel(d,80+i*610,177+j*370,500,240,title,xx,yy,values,
                  'Number of BS antennas'if not j else 'Number of users')
    d.label(32,906,'The right column keeps all existing rays across sizes. The initial communication subspace still uses its original dimensions.',15,SLATE)
    return d.end()


def common_limits(stats):
    data=read('equal.json')
    _,keys=layout()
    xx=[x['degrees']for x in data]
    d=Chart(1480,570,'Rotation experiment   /   A common range at both arrays',
       '2 × 2 BS   ·   6 × 6 RIS   ·   2 users   ·   30 dBm   ·   b = 2   ·   ρ = 10   ·   100 channels per point')
    d.legend(['BS and RIS','Both, user taps off','BS, surface absent','BS, RIS fixed','RIS, BS fixed'])
    for j in range(3):
        line=[(xx,[z['records'][i]['means'][j]for z in data])for i in range(3)]
        for axis in ('BS/0','RIS/0'):
            line.append((xx,[stats['means']['joint'][keys['range',r,axis]][j]for r in xx]))
        v=series(*line)
        panel(d,80+490*j,180,382,270,METRIC[j],xx,row_range(v),v,'Rotation limit (degrees)')
    d.label(32,540,'For a free array, r is the half-width on each Euler angle. The two equal-width paths complement the six legend paths from Figs. 14–16.',15,SLATE)
    return d.end()


def effects():
    rows=list(csv.DictReader((HERE/'paired.csv').read_text('utf8').splitlines()))
    items={(z['axis'],z['baseline']):[float(z[k])for k in ('utility_gain','utility_se')]
          for z in rows if z['x']=='30'and z['mode']=='joint'}
    d=Chart(1220,560,'Utility gain from joint rotation   /   30 dBm',
        'Jointly rotatable BS and RIS minus the comparison design   ·   100 paired channels   ·   ρ = 10')
    for j,group in enumerate(('power0','power2')):
        x0=188+j*598
        vals=[items[group,label]for label in list(STANDARD)[1:]]
        ticks=nice([0.]+[v+u*s for v,s in vals for u in (-2,2)])
        xx=lambda k:x0+322*(k-ticks[0])/(ticks[-1]-ticks[0])
        d.label(x0-145,134,['Visible half-space, b = 0','Directional gain, b = 2'][j],18,bold=True)
        for tick in ticks:
            x=xx(tick)
            d.path([(x,157),(x,444)],SLATE if tick==0 else LIGHT,1.5 if tick==0 else 1.)
            d.label(x,467,f'{tick:g}',13,SLATE,'middle')
        for i,(mu,se)in enumerate(vals):
            y=182+i*57
            d.label(x0-145,y+5,LABELS[i+1],15)
            shade=STYLE[i+1][0]
            d.path([(xx(mu-2*se),y),(xx(mu+2*se),y)],shade,3)
            for x in (xx(mu-2*se),xx(mu+2*se)):
                d.path([(x,y-6),(x,y+6)],shade,1.8)
            d.point(xx(mu),y,i+1,5.)
            d.label(x0+349,y+5,f'{mu:+.3f}',14,shade,bold=True)
        d.label(x0+161,497,'Mean utility difference',14,anchor='middle')
    d.label(32,537,'Bars span two paired standard errors on either side of the mean. They do not correct for multiple comparisons or algorithm choices.',14,SLATE)
    return d.end()


def trajectory():
    controls=[]
    for p in sorted((HERE/'controls').glob('control-*.json')):
        controls+=json.loads(p.read_bytes())['traces']
    traces={z['id']:z for z in controls}
    first=[]
    second=[]
    for k,n in enumerate((12,42)):
        h=traces[n]
        old=read(f'budgets/frozen-{n:03d}.json')['mean']
        early=[old[0][0]]+[z[-1]for z in old]
        first.append((k*2,list(range(len(early))),early))
        first.append((k*2+1,list(range(len(h['block']))),h['block']))
        extra=np.array(h['joint'])-h['block'][-1]
        xx=np.arange(len(extra))*10
        second.append((k*2+1,xx,extra))
    d=Chart(1210,560,'What the two stages contribute',
        'Jointly rotatable arrays   ·   2 × 2 BS   ·   6 × 6 RIS   ·   2 users   ·   30 dBm   ·   ρ = 10   ·   100 channels')
    d.legend(['b = 0, scale per cycle','b = 0, revised','b = 2, scale per cycle','b = 2, revised'])
    panel(d,82,181,480,260,'Mean utility through alternating updates',range(0,13,2),
          row_range(first),first,'Completed cycles')
    panel(d,677,181,480,260,'Mean gain after the revised cycles',range(0,361,60),
          nice([0.]+[v for _,x,z in second for v in z]),second,'Joint steps')
    d.label(32,536,'The initial candidates differ. Frozen paths end before power rescaling. On the right, the mean is sampled every ten steps, carrying retired states forward.',13,SLATE)
    return d.end()


def spot(id):
    items,_=layout()
    z=items[id]
    row=next(a for a in combine((HERE/'samples').glob('cases-*.json'))if a['id']==id)
    def cmpl(v):
        t=np.asarray(v)
        return t[0]+1j*t[1]
    w=cmpl(row['beam']).reshape(1,z.m,z.m+z.k)
    p=cmpl(row['phase'])[None]
    r=np.asarray(row['angle'])[None]
    x=z.active([1])
    q=x.evaluate(w,p,r)
    mask=x.desired.reshape(11,6).T[::-1]
    y=(q['pattern']*q['inv'][:,None]).reshape(11,6).T[::-1]
    need(abs(((y-mask)**2).sum()/2.-q['nmse'][0])<1.e-8,'beampattern mismatch')
    return y,mask,np.degrees(r[0]),q['rate'][0],q['nmse'][0]


def shade(value):
    t=np.sqrt(np.clip(value,0.,1.))
    rgb=np.rint((1.-t)*np.array([242,248,249])+t*np.array([0,96,100]))
    return '#' + ''.join(f'{round(z):02x}'for z in rgb)


def beampattern():
    d=Chart(1430,592,'Two target samples   /   The optimized beampattern',
       'First channel   ·   30 dBm   ·   b = 2   ·   ρ = 10   ·   Horizontal azimuth and vertical elevation in degrees')
    labels=['Rotatable BS and RIS','Fixed BS, rotatable RIS','Fixed BS and RIS']
    for j,i in enumerate((42,45,46)):
        img,mask,angles,rate,mse=spot(i)
        x0=73+465*j
        d.label(x0,132,labels[j],18,bold=True)
        d.label(x0,160,f'Rate {rate:.3f} bit/s/Hz     NMSE {mse:.4f}',15,SLATE)
        for r in range(6):
            y=184+33*r
            d.label(x0-9,y+21,str(45-18*r),12,SLATE,'end')
            for c in range(11):
                x=x0+c*34
                if mask[r,c]:
                    d.box(x,y,33,32,ORANGE)
                    d.box(x+2,y+2,29,28,'white')
                    d.box(x+3,y+3,27,26,shade(img[r,c]))
                else:
                    d.box(x,y,33,32,shade(img[r,c]))
                if not r and c%2==0:
                    d.label(x+16,406,str(-180+36*c),12,SLATE,'middle')
        display=lambda z:' ( '+', '.join(f'{a:.1f}°' if abs(a)>.049 else '0°'for a in z)+' )'
        d.label(x0,444,'BS  '+display(angles[:3]),14,bold=True)
        d.label(x0,470,'RIS '+display(angles[3:]),14,bold=True)
    for j in range(160):
        d.box(74+j*2,508,2.1,14,shade(j/159.))
    d.label(74,543,'0',13,SLATE,'middle')
    d.label(233,543,'0.5',13,SLATE,'middle')
    d.label(394,543,'≥1',13,SLATE,'middle')
    d.label(430,520,'Normalized power p / ι. A darker cell carries more power. Orange squares mark the desired samples.',15)
    d.label(74,572,'Each solution uses the same propagation realization. This graphic shows one realization, with both end azimuths retained in the objective.',14,SLATE)
    return d.end()


def proxy():
    from budget import load_table
    archival=read('historical.json')['array']['groups'][0]['means']
    table={k:load_table((HERE/f'checks/legacy-{k:03d}.csv').read_text('utf8'))
           for k in range(820,830)}
    doc=Chart(1430,572,'Reconstructed beam coefficients   /   A controlled comparison',
       'Earlier two-sided gain   ·   Fixed array poses   ·   3 users   ·   30 dBm   ·   100 matched channels')
    doc.legend(['Archived numerical means','Old coefficients, bounded simulation','Corrected pair, same budget'])
    xs=list(range(4,9))
    for j,key in enumerate(('before_rescaling','raw_rate','raw_nmse')):
        old=[float(table[k][key].mean())for k in range(820,825)]
        new=[float(table[k][key].mean())for k in range(825,830)]
        lines=series((xs,archival[j]),(xs,old),(xs,new))
        panel(doc,80+470*j,180,371,270,METRIC[j],xs,row_range(lines),lines,'Number of BS antennas')
    doc.label(32,542,'Both new variants use up to 32 cycles, 50 beam updates and 16 phase steps per cycle. The original phase-search history is unavailable.',15,SLATE)
    return doc.end()


def extensions():
    rows=read('effects.json')['extension']
    doc=Chart(1200,584,'Additional optimization   /   Every missed primary stop',
        'Same channels and objective test   ·   Up to 720 additional steps   ·   Extra trials kept separate from the main scores')
    doc.label(32,128,'Outcomes among the 2,149 original misses',18,bold=True)
    doc.label(682,128,'Mean utility at 30 dBm, b = 2',18,bold=True)
    groups=[('Power, b = 0',0,30),('Power, b = 2',30,60),('Antennas',60,90),
            ('Users',90,120),('Rotation',120,174),('Weights',174,390)]
    for i,(label,a,b)in enumerate(groups):
        included=[v for v in rows['updated']if a<=v['id']<b]
        found=sum(v['new_stops']for v in included)
        total=sum(v['n']for v in included)
        y=170+47*i
        doc.label(32,y+13,label,14)
        doc.box(164,y,267,16,LIGHT)
        if total:
            doc.box(164,y,267*found/total,16,TEAL)
        doc.label(444,y+13,f'{found} / {total}',14,INK,bold=True)
    doc.label(164,470,'Share meeting the objective stop on the additional pass',13,SLATE)
    base=read('statistics.json')['means']['joint']
    adjusted={z['id']:z['utility']for z in rows['updated']}
    x=list(range(42,48))
    pre=[base[i][0]for i in x]
    post=[adjusted.get(i,base[i][0])for i in x]
    limits=nice([0.]+pre+post)
    xx=lambda v:803+323*(v-limits[0])/(limits[-1]-limits[0])
    for v in limits:
        t=xx(v)
        doc.path([(t,151),(t,432)],SLATE if v==0. else LIGHT)
        doc.label(t,454,f'{v:g}',13,SLATE,'middle')
    for j,(start,end)in enumerate(zip(pre,post)):
        y=178+j*47
        doc.label(790,y+5,LABELS[j],14,INK,'end')
        doc.path([(xx(start),y),(xx(end),y)],SLATE,2.)
        doc.point(xx(start),y,4,4.)
        doc.point(xx(end),y,0,3.)
    doc.point(808,489,4,4.)
    doc.label(822,494,'Original',14,GOLD)
    doc.point(928,489,0,3.)
    doc.label(942,494,'With extended runs',14,TEAL)
    doc.label(32,554,'Left totals use unique settings and exclude duplicate axis points. Right means keep all 100 channels and replace only the previously missed returns.',14,SLATE)
    return doc.end()


def gallery():
    stats=read('statistics.json')
    yield 'archive.svg',historical(stats)
    yield 'user-taps.svg',controllers(stats)
    yield 'matched.svg',shared()
    yield 'common.svg',common_limits(stats)
    yield 'paired.svg',effects()
    yield 'progress.svg',trajectory()
    yield 'pattern.svg',beampattern()
    yield 'legacy.svg',proxy()
    yield 'extension.svg',extensions()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    if args.output:
        args.output.mkdir(parents=True,exist_ok=True)
    for file,svg in gallery():
        if args.output:
            with (args.output/file).open('x',encoding='utf8',newline='\n')as f:
                f.write(svg)
        else:
            need((HERE/'charts'/file).read_text('utf8')==svg,'supplement '+file)
        print(file)
