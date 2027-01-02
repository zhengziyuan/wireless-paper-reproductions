"""Cross-check the echo designs and map every journal and v1 abscissa."""
from pathlib import Path
import math
import numpy as np
from aperture import SENSE,read,unpack,need,steering,rays,squared
from sensing import Echo,chirp,analytic_schedule,targets,level,RECOVERED,DECLARED,PITCH
from sense_grid import get,cases,COUNT,TOP,OUTER,INNER,REFINE,KINDS
from independent_ris import verify as verify_ris,LABELS
from comm_report import table


def ceiling(model):
    # At least ceil(K / slots) targets share a pattern. The weakest of
    # those has at least that many minus one echoes each at least as strong.
    population=math.ceil(model.k/model.offsets)
    coherent=model.eta*model.m**4
    return float(-10.*np.log10(population-1.+1./coherent))


def check_record(model,r):
    cert=r['certificate'];sol=r['solution']
    need(r['count']==COUNT and len(r['trials'])==1+TOP,'refined candidates')
    x=np.angle(np.r_[unpack(r['phi']),unpack(r['theta'])])
    val=model.metrics(x)
    need(abs(val['worst']-sol['worst'])<1.e-8 and
         max(abs(np.array(val['per_target'])-sol['per_target']))<1.e-8,'physical SINRs')
    w=np.asarray(cert['multipliers'])
    idx=np.asarray(cert['schedule'])
    f,J=model.gradient(x,idx)
    need(min(w)>-1.e-10 and abs(w.sum()-1.)<1.e-10,'multipliers')
    need(abs(np.linalg.norm(w@J)-cert['gradient'])<1.e-8 and
         abs(w@(f-min(f))-cert['slack'])<1.e-8,'residuals')
    need(cert['passed']==(cert['gradient']<=1.e-5 and cert['slack']<=1.e-6),'stationary')
    need(abs(min(f)-cert['last'])<1.e-8 and abs(min(f)*10/np.log(10.)-val['worst'])<1.e-8,
         'score at selected schedule')
    trial=max(r['trials'],key=lambda t:t['last'])
    need(trial['start']==r['selected'] and trial['last']==cert['last'],'best true value')
    need(all(t['outer']<=OUTER and t['steps']<=REFINE for t in r['trials']),'budget')
    need(len(r['selected_AL'])==trial['outer'] and
         all(t['steps']<=INNER for t in r['selected_AL']),'AL path')
    need(val['worst']<=ceiling(model)+1.e-8 and val['worst']+1.e-8>=r['initial_db'][-1],'coherent bound')
    z=r['controls']
    if model.offsets>1:
        a=chirp(model.scene)
        base=model.metrics(a,analytic_schedule(model.scene));opt=model.metrics(a)
        need(abs(z['analytic']['worst']-base['worst'])<1.e-8 and
             abs(z['assigned']['worst']-opt['worst'])<1.e-8 and
             val['worst']>=opt['worst']-1.e-8,'analytical comparator')
    else:need(z is None,'singular aperture')


def by_design(records,root=SENSE):
    points=cases(root)
    need(len(records)==len(points),'full setting inventory')
    rows=[]
    for i,(q,scene)in enumerate(zip(records,points,strict=True)):
        need(q['index']==i and q['scene']==scene,'setting')
        for key,scale in KINDS.items():
            model=Echo(scene,scale)
            z=q['designs'][key]
            need(max(q['checks'][key])<1.e-5,'derivatives')
            check_record(model,z)
            c=z['controls'];u=z['solution'];a=z['certificate']
            trio=z['trials']
            final=next(t for t in trio if t['start']==z['selected'])
            rows.append(dict(index=i,scale=key,m=scene['ms1'][0],n=scene['ms2'][0],azimuths=scene['Kphi'],
                polar=scene['Ktheta'],dBm=scene['power_dbm'],directions=model.k,
                offsets=model.offsets,screened=z['count'],median=z['initial_db'][2],peak=z['initial_db'][-1],
                closed=c['analytic']['worst']if c else None,reassigned=c['assigned']['worst']if c else None,
                optimized=u['worst'],other=z['other'],bound=ceiling(model),positions=u['offset_count'],
                active=z['selected'],refinements=len(trio),max_inner=sum(t['inner_caps']for t in trio),
                other_inner=sum(t['inner_other']for t in trio),all_outer_pass=sum(t['outer_pass']for t in trio),
                selected_outer_pass=final['outer_pass'],outer=final['outer'],tangent=a['return_reason'],
                norm=a['gradient'],gap=a['slack'],passed=a['passed']))
    return rows


def catalogue(rows,root=SENSE):
    points=read(root/'settings.json')
    sel={(d['index'],d['scale']):d for d in rows}
    output=[]
    for f,j,k in points['lookup']:
        if f in (4,5,6):continue
        for label in KINDS:
            raw=sel[k,label]
            # The two aperture-size panels 11 and 12 both use numerical phases.
            law='closed' if f in (2,8,10,14) else 'optimized'
            val=raw[law]
            method=law if val is not None else 'singular'
            output.append(dict(figure=f,point=j,index=k,scale=label,m=raw['m'],n=raw['n'],
                     azimuths=raw['azimuths'],polar=raw['polar'],power=raw['dBm'],method=method,
                     result=val,stationary_fallback=raw['optimized']if val is None else None))
    need(len(output)==2*(len(points['lookup'])-3),'panel count')
    return output


def compare_v1(rows,root=SENSE):
    z=read(root/'preprint/check.json')
    lookup={(v['index'],v['scale']):v for v in rows}
    extra={r['key']:92+i for i,r in enumerate(read(root/'preprint/additional.json'))}
    settings=cases(root)
    out=[]
    for r in z['rows']:
        idx=r['prior'] if r['prior'] is not None else extra[r['key']]
        need(settings[idx]==z['settings'][r['key']],'v1 model match')
        criterion='closed' if r['figure'] in (5,7,11) else 'optimized'
        rec=dict(v1=r['figure'],axis=r['x'],curve=r['label'],index=idx,method=criterion,readout=r['reading'])
        for tag in KINDS:
            a=lookup[idx,tag];v=a[criterion]
            rec[tag]=v
            rec[tag+'_diff']=None if v is None else v-r['reading']
            rec[tag+'_bound']=a['bound']
            rec[tag+'_fallback']=a['optimized']if v is None else None
        out.append(rec)
    need(len(out)==212 and sum(a['method']=='optimized' for a in out)==104
         and all(a['method']=='optimized' for a in out if a['v1']==9),'preprint rows')
    return out


def comparison_bc(rows,ris,root=SENSE):
    new=verify_ris(ris['records'],root)
    normal=verify_ris(ris['normal'],root)
    need(len(new)==len(normal)==36,'independent RIS configurations')
    old=read(root/'ris/summary.json')['rows']
    points=read(root/'figure15.json')['points']
    lookup={(v['index'],v['scale']):v for v in rows}
    output=[]
    for f,j,idx in read(root/'settings.json')['lookup']:
        if f not in (15,16):continue
        for tag in ['MIS',*LABELS.values()]:
            x=15+j*3 if f==15 else j+1
            target=next(p['y'][j]for p in points if p['label']==tag)if f==15 else None
            if tag=='MIS':
                a=lookup[idx,'single_PRI'];b=lookup[idx,'archive']
                low,high,orig=a['optimized'],b['optimized'],None
                interval=b['bound']
                flat=high;flat_bound=interval
            else:
                [a]=[v for v in old if v['label']==tag and v['figure']==f and v['x']==x]
                [b]=[v for v in new if v['label']==tag and v['figure']==f and v['index']==idx]
                low,high,orig=a['best'],b['best'],b['rounded']
                interval=b['upper']
                [c]=[v for v in normal if v['label']==tag and v['figure']==f and v['index']==idx]
                flat=c['best'];flat_bound=c['upper']
                if not b['bits']:need(abs(flat-high)<1.e-7,'continuous phase law')
            output.append(dict(figure=f,point=j,x=x,label=tag,index=idx,readout=target,
                single_PRI=low,archive=high,archive_upper=interval,rounded_archive=orig,
                normal=flat,normal_upper=flat_bound,normal_diff=None if target is None else flat-target,
                single_PRI_diff=None if target is None else low-target,archive_diff=None if target is None else high-target))
    need(len(output)==48,'controls')
    return output


def errors(rows):
    def stats(r,field):
        error=np.array([v[field+'_diff']for v in r if v[field+'_diff'] is not None])
        if not len(error):return dict(n=0)
        return dict(n=len(error),mae=float(np.mean(abs(error))),maximum=float(np.max(abs(error))),
                    median=float(np.median(error)),within_1dB=int(sum(abs(error)<=1.)))
    return {k:stats(rows,k)for k in KINDS}


def report(records,comparators,root=SENSE):
    data=by_design(records,root)
    cat=catalogue(data,root)
    old=compare_v1(data,root)
    ris=comparison_bc(data,comparators,root)
    summary={}
    for kind in KINDS:
        rows=[r for r in data if r['scale']==kind]
        valid=[r for r in rows if r['closed']is not None]
        summary[kind]=dict(settings=len(rows),phases=sum(t['screened']for t in rows),
          refinements=sum(t['refinements']for t in rows),outer_stops=sum(t['all_outer_pass'] for t in rows),
          selected_outer=sum(t['selected_outer_pass'] for t in rows),
          capped_inner=sum(t['max_inner']for t in rows),other_inner=sum(t['other_inner']for t in rows),
          selected_stops=sum(t['passed']for t in rows),max_gradient=max(t['norm']for t in rows),
          worst_slack=max(t['gap']for t in rows),additional_alignment=sum(t['reassigned']>t['closed']+1.e-6 for t in valid),
          closed=len(valid),gain=np.quantile([t['optimized']-t['closed']for t in valid],[0,.5,1]).tolist())
    summary['fig15']=errors(ris)
    summary['incidence']={str(key):max(abs(t['archive']-t['normal'])for t in ris if t['label']==label)for key,label in LABELS.items()}
    summary['preprint']=dict(all=errors(old),panels={str(f):errors([x for x in old if x['v1']==f])for f in range(4,12)})
    return dict(values=data,catalogue=cat,v1=old,ris=ris,summary=summary)


def tables(data):
    return {k:table(data[k])for k in ('values','catalogue','v1','ris')}


if __name__=='__main__':
    from aperture import HERE
    from compare import same,tabular
    q=report(get(),{k:read(HERE/('ris-'+k+'.json'))for k in ('records','normal')})
    same(q['summary'],read(HERE/'echo-summary.json'),'sensing')
    for tag,txt in tables(q).items():
        tabular(txt,HERE/('echo-'+tag+'.csv'))
    print(q['summary'])
