"""Run selected 100-channel sweeps or the complete independent study.

Keep the target directory separate from the published records. Each output
is created exclusively. For one seed use experiments.py instead.
"""
import argparse
import json
from pathlib import Path

from comparison import summary,panels,deltas_csv,weights,REFERENCE
from experiments import export,solve,KEYS,profile
from figures import gallery
from matched import means as paired_means,trial,ORIGINALS
from plan import layout,GROUPS
from records import STEP,render_table,inputs_row,load_table,validate,reuse,assert_nested


def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    if not isinstance(value,str):
        value = json.dumps(value,ensure_ascii=False,allow_nan=False,separators=(',',':'))+'\n'
    with path.open('x',encoding='utf8',newline='\n')as fh:
        fh.write(value)


def selection(a):
    items,names = layout()
    if a=='all':
        return list(range(len(items)))
    return sorted({i for key,i in names.items()if key[0]==a})


def metadata():
    items,names = layout()
    return dict(columns=KEYS,profile=profile(),configuration_columns=[
         'BS_x','BS_y','users','b','dBm','rho','BS_deg','RIS_deg_minus_one_if_absent','historical_rear'],
         settings=[p.vector()for p in items],axes=[list(k)+[v]for k,v in names.items()])


def report(data,dest,reference=None):
    validate(data)
    chosen = reuse(data)
    assert_nested(data,chosen)
    agg,pairs = summary(data,chosen)
    refs = json.loads((reference or REFERENCE).read_bytes())
    xy,match = panels(agg,refs)
    write(dest/'statistics.json',agg)
    write(dest/'panels.csv',xy)
    write(dest/'weights.csv',weights(agg))
    write(dest/'paired.csv',deltas_csv(pairs))
    write(dest/'agreement.json',match)
    for name,chart in gallery(agg,refs):
        write(dest/'charts'/name,chart)


def partial_report(axis,data,dest):
    """Render the independent result for an axis without cross-axis sharing."""
    from comparison import scores, rows_csv, METRICS
    from figures import plot
    items,_ = layout()
    avg = {i:scores(row,items[i].rho,'joint').mean(1).tolist() for i,row in data.items()}
    write(dest/'averages.csv',rows_csv(['id',*METRICS],([i,*avg[i]]for i in sorted(avg))))
    reference = json.loads(REFERENCE.read_bytes())
    info = dict(means=dict(joint=avg))
    for j,number in enumerate(GROUPS[axis][0]):
        chart = plot(axis,number,j,info,reference)
        write(dest/'charts'/f'paper-{number:02d}.svg',chart)


def selected_sources(data,dest):
    chosen = reuse(data)
    for first in range(0,len(data),STEP):
        table = ['id,'+','.join(f's{x}'for x in range(1,101))]
        for i in range(first,min(first+STEP,len(data))):
            table.append(str(i)+','+','.join(map(str,chosen[i]['source'])))
        write(dest/'selection'/f'source-{first:03d}.csv','\n'.join(table)+'\n')


def supplement(data,dest,save):
    import link_control
    import equal_bounds
    gates = {}
    for folder,ids,run,measure in [
        ('matched',ORIGINALS,trial,paired_means),
        ('gates',list(range(len(link_control.KEYS))),link_control.trial,link_control.compare),
        ('equal',list(range(len(equal_bounds.ADDED))),equal_bounds.trial,
             lambda main,added:equal_bounds.compare(main,gates,added))]:
        extra={}
        for cursor in range(0,len(ids),STEP):
            entries=[]
            for j in range(cursor,min(cursor+STEP,len(ids))):
                i=ids[j]
                item=run(j)
                entries.append(item)
                extra[i]=dict(zip(KEYS,item['records'].T,strict=True))
                print(folder,i,flush=True)
            text=render_table(ids[cursor:cursor+STEP],extra)
            write(dest/folder/f'batch-{cursor:03d}.csv',text)
            extra.update(load_table(text))
            if save:
                export(dest/f'{folder}-{cursor:03d}.mat',entries)
        write(dest/(folder+'.json'),measure(data,extra))
        if folder=='gates':
            gates = extra


def snapshot(point,info,state):
    """Archive one fixed seed before considering any transfers."""
    import numpy as np
    from experiments import fields
    i = state['id']
    w,p,r = (state[k] for k in ('w','phase','angle'))
    row = state['records']
    v = fields(row)
    def wire(z):
        return [z.real.ravel().tolist(),z.imag.ravel().tolist()]
    first = dict(id=i,config=point.vector(),beam=wire(w[0]),phase=wire(p[0]),
                 angle=r[0].tolist(),record=row[0].tolist())
    x = point.active(v['seed'].astype(int))
    box = x.channels(r)
    check = x.metrics(w,x.field(box,p))
    error = max(float(np.max(abs(check[n]-v[n]))) for n in ('rate','nmse','utility'))
    if x.enabled:
        end = abs(box[1]).max((1,2))>1.e-14
        start = abs(x.channels(np.zeros_like(r))[1]).max((1,2))>1.e-14
    else:
        end = start = np.zeros(len(w),bool)
    visible = dict(id=i,rest=int(start.sum()),bridge=int(end.sum()),
           opened=int((end&~start).sum()),closed=int((~end&start).sum()),
           positive=int((check['signal']>1.e-12).sum()),zero=int((check['rate']==0).sum()),
           error=error,min_signal=float(np.min(check['signal'])),
           min_margin=float(min(np.min(abs(z[2])) for z in box[3][2:] if z is not None)))
    if info.get('scale_checks'):
        visible['scale_checks']=info['scale_checks']
    history = []
    if i in (0,12,30,42,60,72,90,102,114,120,137,150,173,174,200,280,330,384,390,402,420,432):
        history.append(dict(id=i,block=info['ao']['mean'],joint=info['joint']['mean'],
            final=info['joint']['final'],stages=[info['means'][k] for k in (
            'initial','seeded','w_gain','phase_gain','angle_gain','block_utility','utility')]))
    return first,visible,history


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('axis',choices=(*GROUPS,'all'))
    parser.add_argument('output',type=Path)
    parser.add_argument('--mat',action='store_true',help='also write full terminal-state exchange files')
    args=parser.parse_args()
    dest=args.output
    dest.mkdir(exist_ok=False,parents=True)
    items,_=layout()
    work=selection(args.axis)
    data={}
    firsts,checks,traces=[],[],[]
    write(dest/'run.json',metadata())
    for cursor in range(0,len(work),STEP):
        entries=[]
        group=work[cursor:cursor+STEP]
        for i in group:
            info,payload=solve(i)
            entries.append(payload)
            data[i]=inputs_row(items[i],payload)
            if args.axis=='all':
                s,z,h=snapshot(items[i],info,payload)
                firsts.append(s)
                checks.append(z)
                traces.extend(h)
                if (i+1)%120==0 or i+1==len(work):
                    start=i+1-len(checks)
                    write(dest/'samples'/f'cases-{start:03d}.json',firsts)
                    write(dest/'controls'/f'control-{start:03d}.json',dict(visibility=checks,traces=traces))
                    firsts,checks,traces=[],[],[]
            print(i,info['means']['utility'],flush=True)
        text=render_table(group,data)
        write(dest/'scores'/f'batch-{group[0]:03d}.csv',text)
        data.update(load_table(text))
        if args.mat:
            export(dest/f'states-{group[0]:03d}.mat',entries)
    if args.axis!='all':
        partial_report(args.axis,data,dest)
        return
    report(data,dest)
    from revised import generate
    generate(dest,dest)
    selected_sources(data,dest)
    supplement(data,dest,args.mat)


if __name__=='__main__':
    main()
