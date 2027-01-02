"""Data-only sensing gallery. Every plotted state is checked in main_sensing."""
import csv
import io
import numpy as np
from chartformat import (Canvas,axis,curve,key,line,need,ticks,GREEN,ORANGE,BLUE,
                    PURPLE,INK,MUTED,HERE,legend,read,chartfile)
from aperture import SENSE,unpack
from main_sensing import panels,table,describe,fields,grid,index
from sensing import Echo,chirp,targets,analytic_schedule,DECLARED,RECOVERED
from sense_grid import KINDS
from trace_twin import verify,DB,VARIABLES
from echo_maps import render,clutter,hemisphere,SCENE
from contrast import Lattice

COL=[GREEN,ORANGE,BLUE,PURPLE,INK]
REF={8:'Joint  /  side 6',10:'Joint  /  travel 4',14:'Joint  /  16, 3 polar'}
LAWS=[('single_PRI','Single PRI'),('archive','Recovered coefficient')]
NAMES={7:'Transmit power',9:'Aperture size at fixed travel',
       11:'First-layer width',13:'Target count',15:'Power sweep',16:'Target sweep'}
AXES={7:'Power (dBm)',9:'First-layer side (cells)',11:'First-layer side (cells)',
      13:'Azimuth count',15:'Power (dBm)',16:'Number of targets'}
NOTES={
 7:'First layer 10 × 10. Each line holds the second layer fixed. Four simultaneous targets.',
 9:'The difference between side lengths fixes the number of displacements at (difference + 1)². Four simultaneous targets.',
 11:'A cross denotes a fixed panel with no travel. The quadratic formula divides by the side difference and is undefined there.',
 13:'First layer 20 × 20. The label gives the second-layer side and number of polar angles. Total targets = azimuths × polar angles.',
 15:'Four simultaneous targets. Each RIS look has its own phases. The MIS pair is shared and the second layer moves.',
 16:'30 dBm, one polar angle. At one target it points to the sector midpoint. The two 10 × 10 apertures share the same illumination.'}


def finish(c,h,a,b):
    c.line(32,h-75,1126,h-75)
    c.label(32,h-47,a,14,INK)
    c.label(32,h-20,b,14,MUTED)
    return c.finish()


def xkey(r,g):
    if g==7:return r['power_dBm'],'Side %d'%r['n']
    if g==9:return r['m'],'Travel %d'%(r['m']-r['n'])
    if g==11:return r['m'],'Side %d'%r['n']
    if g==13:return r['azimuths'],'%d cells  /  %d polar'%(r['n'],r['polar'])
    if g==15:return r['power_dBm'],'MIS'
    if g==16:return r['targets'],'MIS'
    raise ValueError(g)


def cross(c,xy,a,b,col):
    x=xy[0](a);y=xy[1](b)
    c.line(x-4,y-4,x+4,y+4,col,2.5)
    c.line(x-4,y+4,x+4,y-4,col,2.5)


def limits(values,include_zero=False):
    data=[v for v in values if v is not None]
    if max(data)-min(data)<1.e-6:
        if max(abs(v)for v in data)<1.e-6:return [0.,.25,.50,.75,1.]
        data.extend([min(data)-.25,max(data)+.25])
    return ticks(data,start=0 if include_zero else min(data))


def sweep(f,data):
    compare=f>=15
    closed=f in REF
    g=f-1 if closed or f==12 else f
    head='MIS and programmable RIS'if compare else('Quadratic phases'if closed else 'Joint phase design')
    meta='First side 10, second side 8' if compare else ('Second side in cells'if g in (7,11)else
            ('Travel in cells along either axis'if g==9 else 'Second side and polar-angle count'))
    h=928
    c=Canvas(1160,h,f'{f:02d}    |    {NAMES[g]}    ·    {head}',
      f'{meta}     /     Worst SINR over actual target directions     /     One-third wavelength pitch')
    xs=sorted(set(xkey(r,g)[0]for r in data))
    names=list(dict.fromkeys(xkey(r,g)[1]for r in data))
    if compare:names+=['RIS continuous','RIS 2-bit','RIS 1-bit']
    if closed:
        need(len(names)==4,'all quadratic series')
        names+=[REF[f]]
        for i,title in enumerate(names):
            key(c,32+224*i,110,title,COL[i],'6 4' if i==4 else 'none')
    else:
        legend(c,names,x=35,step=265,colors=COL)
    tracks={}
    for r in data:
        x,label=xkey(r,g)
        if compare:
            vals=[r['value_dB']]+[r['ris_'+s+'_best_dB']for s in ('continuous','2bit','1bit')]
            for j,v in enumerate(vals):
                gap=None if j==0 else vals[0]-v
                tracks.setdefault((r['scale'],names[j]),{})[x]=(v,gap,False)
        else:
            gain=None if r['slots']==1 else (r['reassigned_dB'] if closed else r['optimized_dB'])-r['geometric_dB']
            tracks.setdefault((r['scale'],label),{})[x]=(r['value_dB'],gain,r['slots']==1)
            if closed and r['reference_dB'] is not None:
                tracks.setdefault((r['scale'],REF[f]),{})[x]=(r['reference_dB'],None,False)
    low='MIS minus RIS (dB)'if compare else ('Gain by reassigning slots (dB)' if closed else 'Gain over quadratic phases (dB)')
    for row in range(2):
        vals=[v[row]for d in tracks.values()for v in d.values()]
        yt=limits(vals,bool(row))
        for col,(k,label)in enumerate(LAWS):
            title=(low if row else 'Minimum SINR (dB)')+'    /    '+label
            xy=axis(c,82+572*col,184+350*row,466,218,title,xs,yt,AXES[g])
            if row and yt[0]<0<yt[-1]:
                c.line(xy[0](xs[0]),xy[1](0),xy[0](xs[-1]),xy[1](0),MUTED,1.3,'4 4')
            for j,name in enumerate(names):
                series=tracks[k,name]
                need(sorted(series)==xs,'abscissae')
                if row and ((compare and j==0) or (closed and j==4)):continue
                entries=[(x,y[row] if not y[2] else None)for x,y in sorted(series.items())]
                curve(c,xy,entries,COL[j],style='dashed' if j==4 else 'points',rad=3.25)
                if not row:
                    for x,v in sorted(series.items()):
                        if v[2]:cross(c,xy,x,v[0],COL[j])
    note=('Below zero the dedicated RIS achieves a larger minimum SINR. The CSV gives its separate upper bounds.'if compare else
          ('The dashed line shows the designated joint design. The bottom panels change only the geometric shifts.'if closed else
           'The joint solver tests the same phase bank at compatible powers. Each phase pair is evaluated once per target at the best slot.'))
    return finish(c,h,NOTES[g],note)


def paths(state):
    t=list(range(1,31));labels=[1,5,10,15,20,25,30]
    result={}
    for fig in (5,6):
        violation=fig==6
        head='Fairness residual' if violation else 'A fixed-budget optimization path'
        h=865
        c=Canvas(1160,h,f'{fig:02d}    |    {head}',
            '20 × 20 and 16 × 16 layers   /   Nine simultaneous targets   /   6,000 paired starts   /   30 outer sweeps with up to eight updates each')
        if violation:
            key(c,35,111,'Epigraph violation',GREEN,dot=False)
            key(c,300,111,'Scaled multiplier change',ORANGE,dot=False)
            key(c,598,111,'Phase gradient norm',BLUE,dot=False)
        else:
            key(c,35,111,'Current minimum',GREEN,dot=False)
            key(c,297,111,'Best feasible minimum',ORANGE,'7 5',False)
            key(c,586,111,'Current epigraph',BLUE,dot=False)
        values={}
        rows=[]
        for lab,title in LAWS:
            z=state['single'if lab=='single_PRI'else lab]
            for j,name in enumerate(('history','mean')):
                seq=z[name]
                ids=[2,5,6]if violation else [0,3,1]
                values[lab,j]=np.log10(np.maximum(seq[:,ids],1.e-12))if violation else DB*seq[:,ids]
                for i,a in enumerate(seq):
                    rows.append(dict(figure=fig,scale=lab,group=name,selected_trial=z['trial']if not j else None,
                               peak_step=z['step']if not j else None,outer=i+1,minimum_dB=DB*a[0],
                               best_dB=DB*a[3],epigraph_dB=DB*a[1],**dict(zip(VARIABLES,a,strict=True))))
        for j in range(2):
            y=limits([u for (_,r),a in values.items()if r==j for u in a.ravel()])
            for col,(k,title)in enumerate(LAWS):
                z=state['single'if k=='single_PRI'else k]
                who='6,000-start mean'if j else 'Trial %d'%z['trial']
                unit='log10' if violation else 'dB'
                xy=axis(c,83+574*col,185+318*j,462,190,f'{title}    /    {who}    /    {unit}',labels,y,'Outer sweep')
                for i,v in enumerate(values[k,j].T):line(c,xy,t,v,COL[i],2.4,violation or i!=1)
                if not j and not violation:c.dot(xy[0](z['outer']),xy[1](z['score']),ORANGE,4.2,True)
        text1='Top row follows the best screening trial under each normalization. Bottom row averages all starts, including inner limits and failed line searches.'
        text2=('Log10 is applied after averaging, with a display floor of 10⁻¹². The CSV keeps zeros and natural-log SINR residuals.'if violation else
               'The open ring marks the sweep containing the best feasible state. The epigraph can exceed the achieved minimum. Averages use dB.')
        result[f'echo-{fig:02d}.svg']=finish(c,h,text1,text2)
        result[f'echo-{fig:02d}.csv']=table(rows)
    return result

def maps(state,sector):
    files={};tab={2:[],3:[]}
    for tag,title in LAWS:
        z=state['single' if tag=='single_PRI'else tag]
        model=Echo(SCENE,KINDS[tag])
        for f in (2,3):
            if f==2:
                x=chirp(SCENE)
                take=analytic_schedule(SCENE)
                caption='Quadratic phases with geometric shifts'
                source='Physical shifts from the rounded direction cosines'
            else:
                x=np.asarray(z['record']['phases'])
                take=np.asarray(z['record']['best_certificate']['schedule'])
                caption='Best short-run phases from 6,000 starts'
                source=f'Trial {z["trial"]}    /    Sweep {z["outer"]}    /    Best update {z["step"]}'
            stats=model.metrics(x,take)
            actual=fields(model,x,take)[0]
            if f==3:need(abs(min(actual)-z['score'])<1.e-7 and
                         max(abs(actual-fields(model,x)[0]))<1.e-7,'history return')
            arrays=model.full(*model.angles(x))[take].T
            values,labels=hemisphere(arrays,model,model.eta)
            need(max(abs(labels-actual))<1.e-7,'map at targets')
            suffix=''if tag=='single_PRI'else '-recovered'
            files[f'echo-{f:02d}{suffix}.svg']=render((values,labels),f'{f:02d}    |    {caption}',
                  f'{title}    /    30 dBm    /    {source}    /    Lowest SINR {min(labels):.2f} dB')
            for j,(a,p)in enumerate(targets(SCENE)):
                tab[f].append(dict(figure=f,scale=tag,trial=z['trial']if f==3 else None,
                    step=z['step']if f==3 else None,target=j,azimuth=a,polar=p,slot=take[j],
                    row=take[j]//5,column=take[j]%5,snr_dB=stats['snr'][j],
                    interference_over_noise=stats['interference'][j],sinr_dB=actual[j]))
    for f,r in tab.items():files[f'echo-{f:02d}.csv']=table(r)
    if sector is not None: files.update(sector_maps(sector))
    return files


def sector_maps(sector):
    """Evaluate the nine fixed offsets independently of the SINR starts."""
    files={}
    p=sector['point'];t=sector['dense'];levels=sector['levels']
    result=clutter(sector)
    need(len(levels)==9 and p['grid']==60 and t['grid']==121,'sector checks')
    low=sector['lower'];high=sector['upper']
    need(0.<=high-low<.00101 and min(p['min_db'],t['min_db'])>=high-1.e-7,'continuous does not miss samples')
    rows=[]
    for j,(a,e)in enumerate(targets(SCENE)):
        u=levels[j];k=p['slots'][j]
        need(u['target']==j and u['slot']==k==t['slots'][j],'same sector')
        rows.append(dict(figure=4,target=j,azimuth=a,polar=e,slot=k,row=k//5,column=k%5,
             grid60_dB=result[1][j],grid121_dB=10.*np.log10(t['ratio'][j]),signal=p['desired'][j],
             grid60_interferer=p['off_axis'][j],outside_azimuth=u['sample'][0],outside_polar=u['sample'][1],
             sector_lower_dB=u['lower'],sector_upper_dB=u['upper'],boxes=u['boxes']))
    if 'replay'in sector:
        for row,data in zip(rows,sector['replay'],strict=True):
            row.update(design=sector['design'],power_floor=data['baseline_signal'],
                 log_surplus=data['floor_log_slack'],sinr_dB=data['sinr_db'],
                 recovered_sinr_dB=data['archive_sinr_db'])
    files['echo-04.csv']=table(rows)
    subtitle='Nine target powers protected'if 'replay'in sector else 'Without a target power floor'
    files['echo-04.svg']=render(result,'04    |    Sidelobe suppression    ·    '+subtitle,
                f'60 × 60 scan on the refined phases    /    Sampled minimum {min(result[1]):.2f} dB    /    '
                f'Continuous minimum between {np.floor(low*1000.)/1000:.3f} and {np.ceil(high*1000.)/1000:.3f} dB',True)
    return files


def guarded(folder):
    """Choose the continuous-sector control with all nine power floors."""
    with (folder/'targets.csv').open(encoding='utf8')as f:
        rows=[r for r in csv.DictReader(f) if r['schedule']=='sinr851'and int(r['selected'])==1 and
              r['floor_log_slack']!=''and r['design'].startswith('floor851_')]
    need([int(r['target'])for r in rows]==list(range(9)),'one power-preserving design')
    key=rows[0]['design']
    need(key.replace('_','').isalnum() and all(r['design']==key for r in rows),'single joint solution')
    name=key.replace('_','-')+'.json'
    q=read(folder/name)
    proof=read(folder/'enclosures.json')[key]
    levels=[]
    for j,r in enumerate(rows):
        w=proof['peaks'][j]
        need(int(r['slot'])==w['slot']==q['point']['slots'][j] and
             abs(float(r['signal'])-q['point']['desired'][j])<1.e-7 and
             float(r['floor_log_slack'])>=-1.e-8,'target power and offset')
        need(abs(w['lower_db']-float(r['lower_db']))<1.e-8 and
             abs(w['upper_db']-float(r['upper_db']))<1.e-8,'sector enclosure')
        levels.append(dict(target=j,slot=w['slot'],sample=w['angle'],lower=w['lower_db'],
             upper=w['upper_db'],boxes=w['boxes']))
    q.update(levels=levels,design=key,lower=proof['lower_db'],upper=proof['upper_db'],replay=rows)
    return q

def final_maps(best):
    rows=[];files={}
    for tag,title in LAWS:
        z=best['single' if tag=='single_PRI'else tag]
        model=Echo(SCENE,KINDS[tag])
        x=np.asarray(z['x'])
        take=np.asarray(z['slots'],int)
        stats=model.metrics(x,take)
        actual=fields(model,x,take)[0]
        need(abs(min(actual)-z['score']*DB)<1.e-7 and
             max(abs(actual-fields(model,x)[0]))<1.e-7,'final feasible schedule')
        arrays=model.full(*model.angles(x))[take].T
        values,labels=hemisphere(arrays,model,model.eta)
        need(max(abs(labels-actual))<1.e-7,'refined map')
        suffix=''if tag=='single_PRI'else '-recovered'
        files[f'echo-03{suffix}.svg']=render((values,labels),
              '03    |    Shared phase solution after refining all 6,000 starts',
              f'{title}    /    30 dBm    /    Trial {z["trial"]}    /    Lowest SINR {min(labels):.3f} dB')
        for j,(a,p)in enumerate(targets(SCENE)):
            rows.append(dict(figure=3,scale=tag,trial=z['trial'],target=j,azimuth=a,polar=p,slot=take[j],
                 row=take[j]//5,column=take[j]%5,snr_dB=stats['snr'][j],
                 interference_over_noise=stats['interference'][j],sinr_dB=actual[j]))
    files['echo-03.csv']=table(rows)
    return files


def make(part,root=SENSE,work=HERE):
    index(root)
    if part=='maps':
        state=verify(read(work/'paired-paths.json'),root,work)
        out={**paths(state),**maps(state,guarded(work/'peaks'))}
        for name,v in sector_maps(read(work/'sector.json')).items():
            if name.startswith('echo-04'):out[name.replace('echo-04','echo-04-nofloor')]=v
        for name in tuple(out):
            if name.startswith('echo-03'):
                out[name.replace('echo-03','echo-03-screen')]=out.pop(name)
        out.update(final_maps(read(work/'allstarts'/'champions.json')))
        return out,None,None
    need(part=='sweeps','plot group')
    data,values=panels(root,work)
    files={}
    for f,v in data.items():
        files[f'echo-{f:02d}.csv']=table(v)
        files[f'echo-{f:02d}.svg']=sweep(f,v)
    return files,table(values),describe(values)


if __name__=='__main__':
    from compare import tabular,same
    for group in ('maps','sweeps'):
        files,rows,report=make(group)
        for name,text in files.items():
            p=HERE/'figures'/name
            if p.suffix=='.csv':tabular(text,p)
            else:need(p.read_text(encoding='utf8')==text,name)
        if rows:
            tabular(rows,HERE/'power-summary.csv')
            same(report,read(HERE/'power-statistics.json'),'power results')
        print(group,len(files),'files checked')

