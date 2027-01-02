"""Choose the best of three completed physical 4b designs per channel.

The table is a separate extra-budget comparison. Every candidate's sum and
the six user rates are taken together from the same draw and method.
"""
import argparse
import math
from pathlib import Path
import numpy as np
from paired_qt import HERE,TOTAL,U,STEPS,DRAWS,need
from rounding_tables import REFERENCE,EPS,aligned,read,interval,csv_text,dump
from verify_qt import table,users,compare

USER_FILE=REFERENCE.with_name('users-11.json')
SOURCE=('domain100','Alternating','Joint')
LABELS=('QT100','Alternating100','Joint600')
BASE='BestOfAlternatingAndJoint'
PICK='Selected'
SILENT=1.e-7


def build(folder):
    ref=aligned(REFERENCE)
    given=read(USER_FILE)
    pairs=table(folder/'paired.csv')
    qt=table(folder/'domain.csv')
    need([q['draw']for q in pairs]==[q['draw']for q in qt]==list(range(TOTAL)),
         'paired row order')
    scores=np.array([[q[k]for k in SOURCE]for q in pairs],float)
    rates=np.stack([np.array([users(q,100)for q in qt])]+[
                   np.asarray(given[k])for k in SOURCE[1:]],axis=1)
    need(rates.shape==(TOTAL,len(LABELS),U) and np.isfinite(rates).all()
         and np.min(rates)>=0.,'all 18000 user values')
    need(np.array_equal(scores[:,0],[q['rate100']for q in qt]),'full precision QT sums')
    for i,k in enumerate(SOURCE[1:],1):
        need(np.array_equal(scores[:,i],ref['raw'][k]),'reference sum order')
        need(np.max(abs(rates[:,i].mean(axis=0)-ref['methods'][k]['user']))<=5.1e-10,
             'nine decimal user means')
        # .5 ulp ambiguity at the published user precision near the threshold.
        target=np.asarray(ref['methods'][k]['silent'])
        low=(rates[:,i]<SILENT-5.1e-10).mean(axis=0)
        high=(rates[:,i]<SILENT+5.1e-10).mean(axis=0)
        need(np.all(low<=target) and np.all(target<=high),'silent user alignment')
    error=np.max(abs(rates.sum(axis=2)-scores),axis=0)
    need(error[0]<1.e-10 and np.max(error[1:])<=3.51e-9,'display precision')
    return scores,rates,error,ref


def gain(values):
    return dict(**interval(values),positive=int(np.sum(values>EPS)),
                tied=int(np.sum(abs(values)<=EPS)),negative=int(np.sum(values< -EPS)))


def service(u):
    marked=u<SILENT
    fraction=marked.mean(axis=1)
    any_silent=marked.any(axis=1)
    stats=dict(per_user=marked.mean(axis=0).tolist(),
       total=int(marked.sum()),share=interval(fraction),any=int(any_silent.sum()),
       count_distribution=np.bincount(marked.sum(axis=1),minlength=U+1).tolist(),
       mean_user=u.mean(axis=0).tolist(),weakest=interval(u.min(axis=1)))
    return stats,fraction,any_silent.astype(float)


def budget(ref):
    work={LABELS[0]:dict(cycles=STEPS*TOTAL,gaussian_candidates=DRAWS*STEPS*TOTAL,
              active_subproblems=STEPS*TOTAL,passive_subproblems=STEPS*TOTAL)}
    for label,key in zip(LABELS[1:],SOURCE[1:],strict=True):
        q=ref['methods'][key]
        work[label]=dict(cap=len(q['mean_path'])-1,steps=int(round(q['steps']*TOTAL)),
              evaluations=int(round(q['evaluations']*TOTAL)),stops=q['stops'],
              limited=len(q['limited']),blocked=len(q['blocked']))
    need(work[LABELS[1]]['cap']==100 and work[LABELS[2]]['cap']==600,'reference budgets')
    return work


def compare_designs(folder=HERE):
    scores,rates,error,ref=build(folder)
    row=np.arange(TOTAL)
    # NumPy selects the first largest recorded total, including exact ties.
    best=np.argmax(scores,axis=1)
    pair=1+np.argmax(scores[:,1:],axis=1)
    selected=scores[row,best]
    u=rates[row,best]
    distances=selected[:,None]-scores
    need(np.min(distances)==0 and np.max(abs(distances[row,best]))==0,'maximal stored total')
    tied=distances==0.
    near=distances<=EPS
    tiebreak=np.sort(distances,axis=1)[:,1]
    silent=(rates<SILENT).sum(axis=2)
    lo=np.min(np.where(near,silent,U+1),axis=1)
    hi=np.max(np.where(near,silent,-1),axis=1)
    selection={k:int((best==i).sum())for i,k in enumerate(LABELS)}
    summary=dict(draws=TOTAL,users=U,priority=list(LABELS),threshold=SILENT,
        paired_tolerance=EPS,selected=selection,
        exact_top={k:int(tied[:,i].sum())for i,k in enumerate(LABELS)},
        near_top={k:int(near[:,i].sum())for i,k in enumerate(LABELS)},
        tied_draws=int(np.sum(tied.sum(axis=1)>1)),near_tied_draws=int(np.sum(near.sum(axis=1)>1)),
        service_range_among_near_ties=[int(lo.sum()),int(hi.sum())],
        uncertain_silence_by_rounding={k:int(np.sum(abs(rates[:,i]-SILENT)<5.1e-10))
            for i,k in enumerate(LABELS)if i>0},
        user_sum_error=error.tolist(),cost=budget(ref))
    methods={k:(scores[:,j],rates[:,j])for j,k in enumerate(LABELS)}
    methods[BASE]=(scores[row,pair],rates[row,pair])
    methods[PICK]=(selected,u)
    data={};contrasts={}
    _,sel_share,sel_any=service(u)
    for k,(v,w)in methods.items():
        info,share,any_silent=service(w)
        data[k]=dict(rate=interval(v),service=info)
        if k!=PICK:
            delta=selected-v
            need(np.min(delta)>=0.,'physical retention')
            contrasts[k]=dict(rate=gain(delta),silent_share=gain(sel_share-share),
                any_silent=gain(sel_any-any_silent))
    summary.update(methods=data,selected_minus=contrasts)
    rows=[]
    for j in row:
        rows.append(dict(draw=int(j),selected=LABELS[best[j]],rate=float(selected[j]),
            exact_top=int(tied[j].sum()),near_top=int(near[j].sum()),lead=float(tiebreak[j]),
            **{'gain_'+k:float(distances[j,i])for i,k in enumerate(LABELS)},
            gain_vs_two=float(selected[j]-methods[BASE][0][j]),
            **{f'user{i+1}':float(value)for i,value in enumerate(u[j])},
            silent=int(silent[j,best[j]]),silent_min_near=int(lo[j]),silent_max_near=int(hi[j]),
            **{'silent_'+k:int(silent[j,i])for i,k in enumerate(LABELS)}))
    audit(rows,summary,folder)
    return rows,summary


def audit(rows,summary,folder):
    """Scalar replay from the two independently decoded source arrays."""
    qt=table(folder/'domain.csv')
    a=read(REFERENCE)['raw'];b=read(USER_FILE)
    counts={k:0 for k in LABELS}
    levels=[];differences={k:[]for k in (*LABELS,BASE)}
    silenced=0
    for j,r in enumerate(rows):
        raw=[qt[j]['rate100'],a['Alternating'][j],a['Joint'][j]]
        vectors=[[qt[j][f'u{h}_100']for h in range(1,U+1)],b['Alternating'][j],b['Joint'][j]]
        top=max(raw)
        index=raw.index(top)
        need(r['draw']==j and r['rate']==top and r['selected']==LABELS[index],'scalar winner')
        need(r['near_top']==sum(top-v<=EPS for v in raw)
             and r['exact_top']==raw.count(top),'scalar ties')
        counts[r['selected']]+=1
        levels.append(top)
        values=[r[f'user{h}']for h in range(1,U+1)]
        need(values==vectors[index] and abs(math.fsum(values)-top)<3.51e-9,
             'intact user vector')
        need(r['silent']==sum(v<SILENT for v in values),'same-design silent count')
        silenced+=r['silent']
        for i,k in enumerate(LABELS):
            differences[k].append(top-raw[i])
            need(differences[k][-1]==r['gain_'+k],'paired difference')
        differences[BASE].append(top-max(raw[1:]))
        need(differences[BASE][-1]==r['gain_vs_two'],'increment of the QT candidate')
    need(len(levels)==TOTAL and counts==summary['selected'],'all draws selected')
    stats=summary['methods'][PICK]
    compare(math.fsum(levels)/TOTAL,stats['rate']['mean'])
    need(silenced==stats['service']['total'],'overall silent count')
    for k,v in differences.items():
        compare(math.fsum(v)/TOTAL,summary['selected_minus'][k]['rate']['mean'])


def artifacts(folder=HERE):
    rows,stats=compare_designs(folder)
    return {'portfolio.csv':csv_text(rows),'portfolio.json':dump(stats),
        'portfolio.svg':draw(stats)}

def draw(summary):
    from xml.sax.saxutils import escape
    ink='#182f42';muted='#476077';green='#006963';blue='#335b89';light='#d8e3e9'
    stats=summary['methods']
    names=(*LABELS,BASE)
    display=('Domain QT, 100 cycles','Alternating, cap 100','Joint, cap 600','Best of Alternating and Joint')
    lines=['<svg xmlns="http://www.w3.org/2000/svg" width="1180" height="610" viewBox="0 0 1180 610" role="img">',
        '<title>Additional search across three feasible 4b designs</title>',
        '<desc>Paired rate advantages over each candidate and over the best of the two share methods. The right column shows baseline silent user shares.</desc>',
        '<rect width="1180" height="610" fill="#ffffff"/>',
        '<g font-family="Segoe UI, Arial, sans-serif">']
    def text(x,y,label,size=15,color=ink,bold=400,anchor='start'):
        lines.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" '+
            f'font-weight="{bold}" text-anchor="{anchor}">{escape(str(label))}</text>')
    def line(x,y,x2,y2,color=light,width=1):
        lines.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{color}" stroke-width="{width}"/>')
    text(51,48,'Extra search across three physical 4b designs',28,ink,650)
    text(51,81,'All three candidates run on each of 1,000 matched channels. The selected beam and phase pair serves all six users.',16,muted)
    line(50,104,1128,104)
    level=stats[PICK]['rate']['mean']
    share=stats[PICK]['service']['share']['mean']
    text(51,144,f'Selected mean  {level:.4f} bit/s/Hz',22,green,650)
    text(612,144,f'Silent user share  {100*share:.2f}%',22,green,650)
    picked=summary['selected']
    count='     /     '.join(f'{k}  {picked[k]}'for k in LABELS)
    text(51,180,'Selections     '+count,15,muted)
    line(50,201,1128,201)
    text(51,235,'Comparison design',15,ink,600)
    text(324,235,'Paired gain in bit/s/Hz',15,ink,600)
    text(724,235,'Mean gain [95% interval]',15,ink,600)
    text(1124,235,'Baseline silent share',15,ink,600,'end')
    points=summary['selected_minus']
    high=max(points[k]['rate']['high']for k in names)
    maximum=max(.5,math.ceil(high*2.)/2.)
    start=315
    def axis(value):
        return start+352*value/maximum
    for tick in np.linspace(0.,maximum,5):
        x=axis(tick)
        line(x,255,x,489,muted if tick==0 else light)
        text(x,512,f'{tick:g}',14,muted,400,'middle')
    for j,k in enumerate(names):
        r=points[k]['rate']
        y=279+j*62
        color=green if k==BASE else blue
        text(51,y+6,display[j],16,ink,600 if k==BASE else 400)
        line(axis(0.),y,axis(r['mean']),y,light,7)
        line(axis(r['low']),y,axis(r['high']),y,color,2.5)
        for z in (r['low'],r['high']):
            line(axis(z),y-7,axis(z),y+7,color,2)
        lines.append(f'<circle cx="{axis(r["mean"]):.2f}" cy="{y}" r="5.5" fill="{color}"/>')
        text(724,y+6,f"{r['mean']:.3f}  [{r['low']:.3f}, {r['high']:.3f}]",16,color,600)
        text(1124,y+6,f"{100*stats[k]['service']['share']['mean']:.2f}%",16,ink,400,'end')
    line(50,531,1128,531)
    text(51,561,'Gain compares the selected sum with the indicated design on the same draw. Intervals use channel-level differences.',15,muted)
    text(51,587,'A user is counted as silent below 1e-7 bit/s/Hz. Selection uses the entire design with the largest recorded sum.',15,muted)
    lines.extend(['</g>','</svg>',''])
    return '\n'.join(lines)


if __name__=='__main__':
    from draw_qt import validate
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,default=HERE)
    parser.add_argument('--save',action='store_true')
    opt=parser.parse_args()
    outputs=artifacts(opt.folder)
    validate({'portfolio.svg':outputs['portfolio.svg']})
    for name,content in outputs.items():
        path=opt.folder/name
        if opt.save:
            with path.open('xb')as stream:
                stream.write(content.encode('utf8'))
        elif name.endswith('.json'):
            import json
            compare(json.loads(content),read(path))
        else:
            need(path.read_bytes()==content.encode(),'portfolio table or chart')
        print(name,len(content.encode('utf8')))
