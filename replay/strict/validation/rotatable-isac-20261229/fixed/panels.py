"""Common-mean checks, all repeated labels and standalone chart data."""
from checks import *
from same_state import records,prepare
from csv import writer
from io import StringIO


def comparisons(summaries,limits,ref):
    need([s['slot'] for s in summaries]==list(range(20)),'all settings')
    rows=[]
    for j,labels in enumerate(limits['fixed']):
        slot=7 if j==20 else j
        s=summaries[slot]
        if j==20:
            need(labels['tag']=='BS/no RIS'and labels['x']==0 and s['b']==2 and s['power']==1.
                 and s['shape']==[2,2]and s['users']==2,'repeated label')
        figs=TRIPLES[j//5]
        for f,metric in zip(figs,QUANT,strict=True):
            panel=ref['figures'][str(f)]
            val=panel['series'][labels['tag']]['y'][labels['index']]
            need(val==labels[metric] and labels['first']==figs[0],'reference')
            cushion=SCALE*panel_values(panel)
            row=dict(slot=slot,figure=f,x=labels['x'],metric=metric,
                     reading=val,allowance=cushion,reused=(j==20))
            for lane in NAMES:
                d=s[lane][metric]
                error=d['mean']-val
                row[lane]=dict(mean=d['mean'],spread=d['se'],error=error,within=abs(error)<=cushion,
                        full=s[lane]['full'],outer=s[lane]['outer_passes'])
            rows.append(row)
    return rows


def aggregate(summaries,exams,deltas,limits,ref):
    scores=comparisons(summaries,limits,ref)
    need(len(scores)==63 and sum(r['reused']for r in scores)==3,'panel coverage')
    q=dict(settings=summaries,scores=scores)
    for lane in NAMES:
        stats=[s[lane]for s in summaries]
        z={k:sum(s[k]for s in stats) for k in ('reused','full','outer_passes','new_blocks','new_inner','cap_exits')}
        z.update({k:max(s[k]for s in stats) for k in ('max_scaled_field_error','largest_residual','largest_scaled',
            'largest_complementarity','max_terminal_tangent','max_terminal_complementarity','longest','largest_ao','power_excess')})
        z['minimum_step']=min(s['min_increment']for s in stats)
        z['fully_stopped_groups']=sum(s['full']==100 for s in stats)
        z['within']=sum(r[lane]['within'] for r in scores)
        z['largest_differences']={k:max(abs(r[lane]['error'])for r in scores if r['metric']==k)for k in QUANT}
        z['smallest_differences']={k:min(abs(r[lane]['error'])for r in scores if r['metric']==k)for k in QUANT}
        need(z['reused']==(62 if lane=='python'else 1),'overlap')
        q[lane]=z
    comps=[s['comparison']for s in summaries]
    q['pairs']={k:dict(peak=max(t[k]['peak'] for t in comps),above=sum(t[k]['above']for t in comps),
                  max_mean= max(abs(t[k]['mean'])for t in comps)) for k in QUANT}
    q['pairs']['different_stops']=sum(t['different_stops']for t in comps)
    q['checks']=[]
    for j,(t,stats)in enumerate(zip(exams,deltas,strict=True)):
        a=np.array(t)
        need(a.shape==(500,9) and np.array_equal(a[:,0],np.arange(500)+j*500),'MATLAB indices')
        need(np.isfinite(a).all()and a[:,1:].min()>=0 and a[:,1:].max()<1e-7,'MATLAB physical')
        need(a[:,[1,5]].max()<1e-11 and len(stats)==2,'channel reconstruction')
        q['checks'].append(dict(block=j,derivatives=stats,native=a[:,1:].max(axis=0).tolist()))
    need(len(q['checks'])==4,'all fields')
    return q


def data_csv(rows):
    f=StringIO()
    out=writer(f,lineterminator='\n')
    out.writerow('slot figure x metric reused reading allowance language mean standard_error delta within full_stops outer_stops'.split())
    for a in rows:
        for lane in NAMES:
            v=a[lane]
            out.writerow([a['slot'],a['figure'],a['x'],a['metric'],int(a['reused']),a['reading'],
                     a['allowance'],lane,v['mean'],v['spread'],v['error'],int(v['within']),v['full'],v['outer']])
    return f.getvalue()
