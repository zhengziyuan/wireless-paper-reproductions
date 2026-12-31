"""Render the supplementary figures from score summaries alone."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'isac'))
from drawing import Chart,panel,nice,INK,SLATE,LIGHT,TEAL,BLUE,ORANGE,PURPLE,GOLD,BRICK,STYLE

SCHEMES=('Rot+Rot','Rot+Fix','Rot+None','Fix+Rot','Fix+Fix','Fix+None')
LABELS=('Both rotate','BS rotates, RIS fixed','Rotating BS only',
        'BS fixed, RIS rotates','Both fixed','Fixed BS only')
ORDER=('BS/90','BS/45','BS/0','BS/no RIS','RIS/45','RIS/0')
SCAN=('BS, RIS ±90°','BS, RIS ±45°','BS, RIS fixed','BS, no RIS','RIS, BS ±45°','RIS, BS fixed')
FOUR=('Rot+Rot','Rot+Fix','Fix+Rot','Fix+Fix')
BLUEGREY='#eaf2f5'
PALE='#f5f9fb'
MINT='#e1f2ee'
DARKGREY='#425864'


def rows(text):
    return list(csv.DictReader(text.splitlines()))


def number(x):
    return f'{x:,.0f}'


def note(c,y,s):
    c.label(32,y,s,14,SLATE)


def selection(data,key,x):
    return {row['scheme']:row for row in data if row['axis']==key and float(row['coordinate'])==x}


def receive(data):
    c=Chart(1270,680,'One further search at 30 dBm',
       '2 × 2 base station, 2 users, ρ = 10. Each row averages the same 100 channels, including unchanged designs.')
    labels=('Original solve','Inherited choice','After target search')
    for i,(tag,label) in enumerate(zip((4,2,0),labels,strict=True)):
        x=42+225*i
        c.point(x,111,tag,5)
        c.label(x+14,116,label,15,STYLE[tag][0],bold=True)
    c.label(1238,116,'Extra budget of up to 360 steps per transfer',15,SLATE,'end')
    grids=[selection(data,k,30.) for k in ('power0','power2')]
    fields=('independent_utility','inherited_utility','refined_utility')
    ticks=nice([float(row[k]) for z in grids for row in z.values() for k in fields],6)
    top=220
    dy=58
    for i in range(6):
        y=top+i*dy
        if i%2==0:
            c.box(25,y-dy/2,1220,dy,PALE)
        c.label(34,y+5,LABELS[i],15,INK,bold=i==0)
    for j,z in enumerate(grids):
        left=234+j*515
        right=left+265
        c.label(left,153,'Front-facing elements, b = '+str(j*2),17,INK,bold=True)
        c.label(left,180,'Mean utility',14,SLATE)
        c.label(right+85,180,'Gain ± SE',14,SLATE,'middle')
        c.label(right+185,180,'Stops / n',14,SLATE,'middle')
        px=lambda u:left+(right-left)*(u-ticks[0])/(ticks[-1]-ticks[0])
        for tick in ticks:
            x=px(tick)
            c.path([(x,top-27),(x,top+dy*5+29)],SLATE if tick==0 else LIGHT)
            c.label(x,561,f'{tick:g}',13,SLATE,'middle')
        for i,key in enumerate(SCHEMES):
            row=z[key]
            y=top+i*dy
            pts=[(px(float(row[k])),y-11+11*h)for h,k in enumerate(fields)]
            c.path(pts,SLATE,1.6)
            for (x,v),tag in zip(pts,(4,2,0),strict=True):
                c.point(x,v,tag,4.3)
            gain=float(row['utility_gain'])
            se=float(row['utility_gain_se'])
            digits=4 if gain<.01 else 3
            c.label(right+85,y+5,f'{gain:.{digits}f} ± {se:.{digits}f}',14,TEAL,'middle',True)
            text=f"{row['stops']} / {row['transfers']}"
            c.label(right+185,y+5,text,14,DARKGREY,'middle')
    c.path([(722,143),(722,562)],LIGHT,1.4)
    c.box(32,584,1206,68,BLUEGREY)
    c.label(48,610,'Gain compares the last two markers. The standard error uses the 100 paired channel differences.',15,INK)
    c.label(48,635,'n counts transferred starts. A stop needs four small relative utility changes after at least eight steps.',15,INK)
    return c.end()


def derivative(q):
    z=q['all']
    c=Chart(1210,730,'Does a utility stop imply a small derivative?',
        'Three diagnostics on the same '+number(z['n'])+' transfers. Every start receives at most 360 additional joint steps.')
    c.label(34,119,'Median and upper quantiles of each residual',18,bold=True)
    c.label(881,119,'Inherited',15,BLUE,'end',True)
    c.point(897,114,2,4.5)
    c.label(1128,119,'After target search',15,TEAL,'end',True)
    c.point(1147,114,0,4.5)
    keys=('w_residual','phase_residual','rotation_residual')
    names=('Digital beam','Phase angles','Array rotations')
    ticks=nice([math.log10(max(v,1.e-12)) for k in keys
          for stage in z['residuals'][k]for v in stage]+[-3.,0.],7)
    lower=math.floor(ticks[0])
    upper=math.ceil(ticks[-1])
    left,right=280,835
    px=lambda v:left+(right-left)*(v-lower)/(upper-lower)
    for i,k in enumerate(keys):
        if i%2==0:
            c.box(29,146+111*i,1150,111,PALE)
        c.label(44,206+111*i,names[i],16,bold=True)
    for tick in range(lower,upper+1,max(1,math.ceil((upper-lower)/8))):
        t=px(tick)
        c.path([(t,143),(t,480)],LIGHT)
        c.label(t,500,'1e'+str(tick),12,SLATE,'middle')
    c.label(994,139,'Inherited   →   Refined',13,SLATE,'middle')
    for j,k in enumerate(keys):
        for i,label in enumerate(('Median','90th','99th','Max')):
            y=162+j*111+i*26
            c.label(245,y+4,label,13,SLATE,'end')
            a,b=(stage[i]for stage in z['residuals'][k])
            h,v=[px(math.log10(max(s,1.e-12)))for s in (a,b)]
            c.path([(h,y-2),(v,y+2)],SLATE,1.5)
            c.point(h,y-2,2,3.4)
            c.point(v,y+2,0,3.4)
            c.label(979,y+4,f'{a:.3g}',14,BLUE,'end')
            c.label(991,y+4,'→',14,SLATE,'middle')
            c.label(1009,y+4,f'{b:.3g}',14,TEAL)
    c.label(34,548,'Transfers meeting all three cutoffs',17,bold=True)
    for j,v in enumerate(z['thresholds']):
        left=34+292*j
        c.box(left,566,269,71,MINT)
        c.label(left+14,590,f'All three ≤ {v:g}',14,INK)
        a,b=[stage[j]for stage in z['all_components_small']]
        c.label(left+14,619,number(a)+'   →   '+number(b),19,TEAL,bold=True)
    note(c,670,'Beam and rotation use projected gradient norms. Phase uses the RMS derivative. The three scales differ.')
    note(c,695,'The maximum component fell on '+number(z['reduced'])+' transfers and rose on '+number(z['increased'])+
         '. Thresholds summarize residuals, without certifying an optimum.')
    return c.end()


def split(q):
    parts=[('All transfers',q['all'])]
    by_key={'power':'Power','weight':'Weight','range':'Angle limits'}
    for tag,v in q['changes'].items():
        parts.append((' + '.join(by_key[k]for k in tag.split('+')),v))
    sections=[('Changed inputs, mutually exclusive',parts),
       ('Target sensing weight',[(s,q['subsets'][k])for s,k in (
          ('ρ below 10','rho_below_10'),('ρ equal to 10','rho_equal_10'),('ρ above 10','rho_above_10'))]),
       ('Source stop, measured at the original setting',
           [(label,q['subsets'][k])for label,k in (
               ('Criterion met','source_met'),('Cap or stall','source_missed'))])]
    H=298+sum(38+36*len(z)for label,z in sections)
    c=Chart(1270,H,'Which transfers benefit from another search?',
        'One target-domain pass of at most 360 steps on transferred starts. Counts can repeat across sections.')
    for x,label in [(409,'Starts'),(538,'Stops'),(645,'Caps'),(752,'Stalls'),
                    (892,'Mean ΔU'),(1024,'Median ΔU'),(1153,'90th ΔU')]:
        c.label(x,123,label,15,SLATE,'middle',True)
    y=149
    for title,group in sections:
        c.box(29,y-7,1205,32,BLUEGREY)
        c.label(41,y+15,title,15,INK,bold=True)
        y+=38
        for j,(label,v) in enumerate(group):
            if j%2==1:
                c.box(29,y-8,1205,35,PALE)
            c.label(42,y+14,label,15,bold=label=='All transfers')
            for x,k in zip((409,538,645,752),('n','stops','caps','stalls'),strict=True):
                c.label(x,y+14,number(v.get(k,0)),15,SLATE if k in ('caps','stalls')else INK,'middle')
            if v['n']:
                for x,u in zip((892,1024,1153),(v['gain'],*v['quartiles'][:2]),strict=True):
                    c.label(x,y+14,f'{u:.4g}',15,TEAL,'middle',True)
            y+=36
    note(c,y+30,'ΔU is the final minus inherited utility on each changed channel. Utilities use the target ρ. Large weights amplify small NMSE changes.')
    note(c,y+56,'Caps exhaust 360 steps. A stall is an earlier exit after three consecutive failed searches. Stops only measure small utility changes.')
    note(c,y+82,'The first section groups jointly changed inputs. This conditional comparison does not identify separate causal effects.')
    return c.end()


def by_scheme(data,key,schemes,field):
    out=[]
    for j,name in enumerate(schemes):
        points=[(float(q['coordinate']),float(q[field]))for q in data
                if q['axis']==key and q['scheme']==name]
        out.append((j,*zip(*sorted(points),strict=True)))
    return out


def sweep(data,rescan=False):
    title='Utility after a second candidate comparison' if rescan else 'Additional gain from the target search'
    detail=('Test eligible designs again on each channel after up to 360 extra steps per transfer. This last comparison adds no solver steps.'if rescan else
            'Net mean utility over the inherited choice. Unchanged seeds contribute zero. Each transfer gets up to 360 extra steps.')
    c=Chart(1330,1280,title,detail)
    c.legend(LABELS,117)
    axis=[('power0','Power, b = 0','Power (dBm)'),('power2','Power, b = 2','Power (dBm)'),
          ('array','Linear array, b = 0','BS antenna count'),('users','2 × 4 array, b = 2','User count')]
    for j,(key,title,unit) in enumerate(axis):
        curves=by_scheme(data,key,SCHEMES,'utility' if rescan else 'utility_gain')
        values=[v for _,xx,yy in curves for v in yy]+[0.]
        tag='Mean utility' if rescan else 'Mean ΔU'
        panel(c,85+(j%2)*650,193+(j//2)*330,550,213,title+'   ·   '+tag,
              curves[0][1],nice(values,5),curves,unit)
    c.legend(SCAN,824)
    curves=by_scheme(data,'range',ORDER,'utility' if rescan else 'utility_gain')
    v=[v for _,xx,yy in curves for v in yy]+[0.]
    panel(c,85,900,1200,218,'Rotation range, b = 2   ·   '+tag,curves[0][1],
          nice(v,6),curves,'Maximum rotation (degrees)')
    note(c,1216,'Each point uses 100 paired channels at ρ = 10. A fixed RIS still optimizes its phases. The no-RIS control removes both reflected paths.')
    note(c,1243,'The first name in the lower legend is the rotating array under test. The other array keeps the stated limit. All panels include extra search.')
    return c.end()


def tradeoff(data,more):
    c=Chart(1240,946,'Three searches over 37 sensing weights',
        '30 dBm, b = 2, two users, 100 channels. Each point gives the mean rate and NMSE of the same chosen beams.')
    for j,(label,k) in enumerate([('Inherited choice',4),('One target search',2),('Second comparison',0)]):
        x=92+389*j
        color,dash,_=STYLE[k]
        c.path([(x,118),(x+42,118)],color,2.3,dash)
        c.point(x+21,118,k,3.8)
        c.label(x+57,123,label,15,color,bold=True)
    for j,scheme in enumerate(FOUR):
        lines=[]
        for raw,prefix,t in [(data,'inherited_',4),(data,'refined_',2),(more,'',0)]:
            sub=sorted((float(z['coordinate']),float(z[prefix+'nmse']),float(z[prefix+'rate']))
                        for z in raw if z['axis']=='weights'and z['scheme']==scheme)
            _,x,y=zip(*sub,strict=True)
            lines.append((t,x,y))
        xticks=nice([v for _,x,y in lines for v in x],5)
        yticks=nice([v for _,x,y in lines for v in y],5)
        title=LABELS[SCHEMES.index(scheme)]+'   ·   Mean rate (bit/s/Hz)'
        panel(c,83+(j%2)*599,193+(j//2)*330,510,220,title,xticks,yticks,
              list(reversed(lines)),'Mean beampattern NMSE',True)
    note(c,870,'Lines follow ρ from 0.1 to 1000. Each panel uses its own axes. The target search adds up to 360 steps per transfer.')
    note(c,897,'A second comparison tests eligible designs again, with no further solver calls. The finite sets give feasible tradeoffs.')
    return c.end()


def order(data):
    q=data['rescan.json']
    h=q['orders']
    c=Chart(1230,710,'When independently refined curves cross',
        'Check each ordered pair of compatible settings on 100 common channels. A violation exceeds the expected inequality by more than 1e−8.')
    c.label(34,124,'Failures by constraint',18,bold=True)
    fields=[(445,'Tests'),(574,'Inherited'),(714,'Refined'),(852,'Rescanned'),(1020,'Mean failures'),(1151,'Worst gap')]
    for x,title in fields:
        c.label(x,161,title,14,SLATE,'middle',True)
    items=[('Increase power','power'),('Extend angle limits','angle'),('Increase power and angle limits','both'),
           ('Increase ρ, rate cannot rise','weight_rate'),('Increase ρ, NMSE cannot rise','weight_nmse')]
    for j,(name,key) in enumerate(items):
        y=198+50*j
        if j%2==0:
            c.box(30,y-26,1170,49,PALE)
        c.label(42,y+5,name,15,bold=True)
        r=h['refined'][key]
        c.label(445,y+5,number(r['tests']),15,SLATE,'middle')
        for x,mode in [(574,'inherited'),(714,'refined'),(852,'rescanned')]:
            v=h[mode][key]
            count=v['failed']
            c.label(x,y+5,number(count),16,BRICK if count else TEAL,'middle',True)
        c.label(1020,y+5,f"{r['failed_means']} / {r['pairs']}",14,SLATE,'middle')
        c.label(1151,y+5,f"{r['worst']:.4g}",14,SLATE,'middle')
    note(c,459,'The last two columns describe the target search. Mean failures compare 100-channel averages. The first three rows test utility.')
    c.box(31,488,1168,113,MINT)
    c.label(48,519,'Does another comparison help?',17,TEAL,bold=True)
    c.label(48,550,'Testing '+number(q['comparisons'])+' additional candidate scores increases '+number(q['all']['strict'])+
            ' of '+number(q['all']['count'])+' target scores by over 1e−8.',16,INK)
    c.label(48,579,'Among the '+number(q['rho10']['count'])+' targets with ρ = 10, the mean gain over the direct target search is '+
            f"{q['rho10']['mean']:.4f}.",16,INK)
    note(c,639,'A target search uses up to 360 extra steps per transfer. It can improve a narrower feasible design more than a wider one.')
    note(c,668,'The rescan compares both banks without further optimization. Repeated comparisons on the same channels are dependent.')
    return c.end()


def gallery(main,extra):
    axis=rows(main['axes'])
    more=rows(extra['rescan-axes.csv'])
    return {'receiver.svg':receive(axis),'subsets.svg':split(main['summary']),
            'derivatives.svg':derivative(main['summary']),'gain.svg':sweep(axis),
            'weight.svg':tradeoff(axis,more),'order.svg':order(extra),
            'rescan.svg':sweep(more,True)}


def plots(source):
    main=dict(axes=(source/'axes.csv').read_text('utf8'),
              summary=json.loads((source/'summary.json').read_bytes()))
    extra={'rescan-axes.csv':(source/'rescan-axes.csv').read_text('utf8'),
           'rescan.json':json.loads((source/'rescan.json').read_bytes())}
    return gallery(main,extra)


def verify(source=HERE):
    images=plots(source)
    for filename,chart in images.items():
        if (source/'charts'/filename).read_bytes()!=chart.encode('utf8'):
            raise ValueError(filename+' differs from its data')
    return len(images)


def export(source,destination):
    folder=destination/'charts'
    folder.mkdir(exist_ok=False,parents=True)
    for name,chart in plots(source).items():
        with (folder/name).open('x',encoding='utf8',newline='\n')as fd:
            fd.write(chart)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=HERE)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if args.output:
        export(args.source,args.output)
    else:
        print(verify(args.source),'supplementary charts checked')
