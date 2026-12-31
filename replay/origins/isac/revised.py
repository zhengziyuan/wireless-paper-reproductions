"""Draw corrected ISAC panels directly from run.json and statistics.json.

The plotting path uses only the two named simulation outputs, the standard
library and drawing.py. Check the physics and candidate choices separately
with test_isac_origin.py --deep, native_review and verify_sharing.
"""
import argparse
import csv
import io
import json
import math
from pathlib import Path
from drawing import Chart, panel, nice, SLATE, TEAL, LIGHT

HERE=Path(__file__).resolve().parent
SIX=('Rot+Rot','Rot+Fix','Rot+None','Fix+Rot','Fix+Fix','Fix+None')
SCAN=('BS/90','BS/45','BS/0','BS/no RIS','RIS/45','RIS/0')
FOUR=('Rot+Rot','Rot+Fix','Fix+Rot','Fix+Fix')
LABELS={'Rot+Rot':'Both rotate','Rot+Fix':'BS rotates, RIS fixed',
        'Rot+None':'Rotating BS only','Fix+Rot':'BS fixed, RIS rotates',
        'Fix+Fix':'Both fixed','Fix+None':'Fixed BS only',
        'BS/90':'BS, RIS ±90°','BS/45':'BS, RIS ±45°','BS/0':'BS, RIS fixed',
        'BS/no RIS':'BS, no RIS','RIS/45':'RIS, BS ±45°','RIS/0':'RIS, BS fixed'}
PANELS={'power0':(2,4,6),'power2':(3,5,7),'array':(8,9,10),'users':(11,12,13),
        'range':(14,15,16),'weights':(17,)}
SWEEP={'power0':'transmit power','power2':'transmit power','array':'BS array size',
       'users':'user count','range':'rotation limit','weights':'sensing weight'}
X={'power0':'Transmit power (dBm)','power2':'Transmit power (dBm)',
   'array':'Number of BS antennas','users':'Number of users',
   'range':'Maximum angle from the reference pose (degrees)',
   'weights':'Beampattern NMSE    ·    Lower error to the right'}
FIXED={'power0':'2 × 2 BS   ·   2 users   ·   b = 0   ·   ρ = 10',
       'power2':'2 × 2 BS   ·   2 users   ·   b = 2   ·   ρ = 10',
       'array':'Linear BS   ·   3 users   ·   b = 0   ·   30 dBm   ·   ρ = 10',
       'users':'2 × 4 BS   ·   b = 2   ·   30 dBm   ·   ρ = 10',
       'range':'2 × 2 BS   ·   2 users   ·   b = 2   ·   30 dBm   ·   ρ = 10',
       'weights':'2 × 2 BS   ·   2 users   ·   b = 2   ·   30 dBm   ·   37 values of ρ'}
Y={'utility':'Weighted utility','rate':'Sum rate (bit/s/Hz)','nmse':'Beampattern NMSE'}
METRICS=('utility','rate','nmse')
HEADER=('figure','axis','coordinate','scheme','id','rho','quantity','x','y',
        'x_se','y_se','utility','rate','nmse','utility_se','rate_se','nmse_se',
        'channels','reselected','rescaled')


def require(ok,message):
    if not ok:
        raise ValueError(message)


def axes(run,stat):
    """Keep plotted abscissas, solver coordinates and assignment IDs distinct."""
    require(stat['keys']==list(METRICS),'summary order')
    require(len(run['settings'])==450 and stat['stops']['main']['n']==39000,'study extent')
    groups={}
    for axis,c,scheme,i in run['axes']:
        if axis not in PANELS:
            continue
        modes=SCAN if axis=='range' else SIX
        require(0<=i<390 and scheme in modes,'primary axis assignment')
        config=run['settings'][i]
        rho=config[5]
        require(config[8]==0 and rho==(c if axis=='weights' else 10),'gain and weight')
        require(config[3]==(0 if axis in ('power0','array')else 2),'gain exponent')
        require(config[4]==(c if axis in ('power0','power2')else 30),'power coordinate')
        slot=groups.setdefault(axis,{}).setdefault(scheme,{})
        require(c not in slot,'duplicate coordinate')
        slot[c]=i
    require(set(groups)==set(PANELS),'panel families')
    out={}
    for axis,figs in PANELS.items():
        trade=axis=='weights'
        schemes=SCAN if axis=='range' else FOUR if trade else SIX
        grid=sorted(groups[axis][schemes[0]])
        require(len(grid)==(37 if trade else 11 if axis=='range'else 5),'axis extent')
        for j,number in enumerate(figs):
            metric=1 if trade else j
            lines=[]
            for key in schemes:
                curve=[]
                require(sorted(groups[axis][key])==grid,'consistent coordinates')
                for coordinate in grid:
                    i=groups[axis][key][coordinate]
                    rho=run['settings'][i][5]
                    a=stat['means']['reuse'][i]
                    se=stat['se']['reuse'][i]
                    count=stat['replacements'][i]
                    scaled=stat['rescaled'][i]
                    require(all(math.isfinite(v)for v in (*a,*se)) and min(se)>=0.,
                            'finite mean and standard errors')
                    require(0<=scaled<=count<=100 and 0.<=a[2]<=1.+1.e-10 and a[1]>=0.,
                            'physical score range')
                    require(abs(a[0]-a[1]+rho*a[2])<1.e-8,'utility identity')
                    require(a[0]>=stat['means']['joint'][i][0]-1.e-8,'own solution available')
                    x=a[2]if trade else coordinate
                    curve.append(dict(zip(HEADER,(
                        number,axis,coordinate,key,i,rho,METRICS[metric],x,a[metric],
                        se[2]if trade else 0.,se[metric],*a,*se,100,count,scaled),strict=True)))
                if trade:
                    require(all(z['x']<=v['x']+1.e-9 and z['y']<=v['y']+1.e-9
                                for v,z in zip(curve,curve[1:])),'frontier direction')
                if metric==0 and axis in ('power0','power2','range'):
                    require(all(z['y']>=v['y']-1.e-9 for v,z in zip(curve,curve[1:])),
                            'nested bounds')
                lines.append(curve)
            out[number]=lines
    require(sorted(out)==list(range(2,18)),'all revised panels')
    return out


def plot(number,curves):
    a=curves[0][0]
    axis=a['axis']
    trade=axis=='weights'
    q=a['quantity']
    heading='Rate and sensing trade-off' if trade else Y[q].split(' (')[0]+' by '+SWEEP[axis]
    chart=Chart(1320,754,f'Fig. {number:02d}    /    {heading}',FIXED[axis]+'   ·   6 × 6 RIS when present')
    chart.box(931,21,356,59,'#e6f3f0')
    chart.label(1109,45,'Additional search budget',16,TEAL,'middle',True)
    chart.label(1109,66,'Same-channel feasible designs',14,TEAL,'middle')
    chart.legend([LABELS[c[0]['scheme']]for c in curves],122)
    xx=[v['x']for v in curves[0]]
    if trade:
        xx=nice([v['x']for c in curves for v in c],9)[::-1]
    yy=nice([v['y']for c in curves for v in c],7)
    data=[(j,[v['x']for v in c],[v['y']for v in c])for j,c in enumerate(curves)]
    panel(chart,100,201,1159,392,Y[q],xx,yy,data,X[axis],trade)
    chart.path([(32,675),(1288,675)],LIGHT,1.3)
    chart.label(36,704,'Each mean uses 100 channels. At each channel, select the feasible design with highest rate − ρ × NMSE after power and weight adjustments.',15)
    if trade:
        note='The weight increases along each path. Nonincreasing rate and NMSE follow from comparison over a common set of candidates.'
    elif axis=='range':
        note='The first array in the legend sweeps the angle. The second label gives the other limit. With no RIS, both reflected paths are absent.'
    else:
        note='BS only means the surface is absent. A fixed surface still optimizes the phases. The selected curve does not certify a global optimum.'
    chart.label(36,730,note,15,SLATE)
    return chart.end()


def artifacts(source=HERE):
    run=json.loads((source/'run.json').read_bytes())
    stats=json.loads((source/'statistics.json').read_bytes())
    results=axes(run,stats)
    buf=io.StringIO()
    csvout=csv.DictWriter(buf,fieldnames=HEADER,lineterminator='\n')
    csvout.writeheader()
    drawn={}
    n=0
    for number in sorted(results):
        curves=results[number]
        for curve in curves:
            csvout.writerows(curve)
            n+=len(curve)
        drawn[f'revised-{number:02d}.svg']=plot(number,curves)
    require(n==706,'558 ordinary points and 148 trade-off points')
    return buf.getvalue(),drawn


def verify(folder=HERE):
    table,charts=artifacts(folder)
    require((folder/'revised.csv').read_text('utf8')==table,'revised table')
    for file,svg in charts.items():
        require((folder/'charts'/file).read_text('utf8')==svg,'revised plot '+file)
    return len(charts)


def generate(source,dest):
    table,charts=artifacts(source)
    (dest/'charts').mkdir(parents=True,exist_ok=True)
    for name,value in [('revised.csv',table),*[('charts/'+k,v) for k,v in charts.items()]]:
        with (dest/name).open('x',encoding='utf8',newline='\n')as f:
            f.write(value)
    return len(charts)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=HERE,help='simulation summary directory')
    parser.add_argument('--output',type=Path,help='new plot and coordinate files')
    args=parser.parse_args()
    count=generate(args.source,args.output) if args.output else verify(args.source)
    print('Checked or exported',count,'revised ISAC figures, 706 plotted points')
