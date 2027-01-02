"""Numerical follow-up to the phase comparisons. Run with --all for all 72."""
import argparse
import csv
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE if (HERE/'solve45.py').is_file() else HERE.parent/'start'))
import solve45 as primary
sys.path.insert(0,str(HERE))


def solve(args):
    states,rows,meta=primary.compute(args)
    primary.ACTIVE=True
    try:
        import search
        import block_finish
        import curvature
        configs={tag:cfg for f,tag,cfg in search.grid()}
        out=[]
        for source,row in zip(states,rows,strict=True):
            case=source['case']
            method=source['method']
            s=source['paths'][source['selected']]['end']
            ch=search.channels(configs[case],'sphere')[0][0]
            p=search.recover(ch,method,s)
            if p.ap:
                check=block_finish.solve_blocks(source['figure'],case,p)
                q=search.recover(ch,method,check['final'])
            else:
                q,check=curvature.polish(p)
            z=q.record()
            important=search.probes(q)
            final=dict(figure=source['figure'],case=case,method=method,settings=source['settings'],
                       paths=dict(follow_up={'start':s,'end':z}),selected='follow_up',
                       probes=dict(selected=important),selected_gradient=q.grad.tolist(),checks=check)
            out.append(final)
            for key in ['interference','power_max_W',*('user_'+str(i) for i in range(1,7))]:
                row['prior_'+key]=row.pop(key)
            row.update(follow_up=z['value'],follow_pass=int(z['balanced']),
                       gradient_before=s['gradient_inf'],gradient_after=z['gradient_inf'],
                       block_before=s['ap_max_block'],block_after=z['ap_max_block'],
                       gap=z['gap'],change=z['value']-s['value'],gt_after=z['gt'],
                       max_W_after=max(z['power']),
                       **{'after_user_'+str(j+1):v for j,v in enumerate(z['sinr'])})
            last=check.get('final_check',{})
            row.update(largest_MR_eigenvalue=last.get('largest_eigenvalue'),
                       difference_check=last.get('hv_error'))
            print(case,method,row['follow_pass'],row['change'],row['gradient_after'],flush=True)
        primary.require(not primary.READS,'unlisted model input')
    finally:
        primary.ACTIVE=False
    return out,rows,meta


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--figure',type=int,choices=(4,5))
    p.add_argument('--limit',type=float)
    p.add_argument('--curve',action='store_true')
    p.add_argument('--all',action='store_true')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if (a.all and (a.figure or a.limit is not None or a.curve)) or (a.curve and a.limit is not None):
        p.error('choose a point, --curve or --all')
    root=a.out.resolve()
    if root.exists() or a.out.is_symlink() or root.is_relative_to(primary.COOP):
        p.error('new output folder required')
    records,rows,meta=solve(a)
    import chart45
    import wave_inputs
    geometry=wave_inputs.inputs()
    root.mkdir(parents=True)
    (root/'records').mkdir()
    import search
    for item in records:
        search.save(root/'records',item)
    with (root/'scores.csv').open('x',encoding='utf8',newline='') as f:
        table=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        table.writeheader()
        table.writerows(rows)
    if a.curve or a.all:
        chart45.save(root,rows)
    with (root/'geometry.json').open('x',encoding='utf8',newline='') as f:
        json.dump(geometry,f,separators=(',',':'),allow_nan=False)
        f.write('\n')
    meta['follow_pass']=sum(r['follow_pass']for r in rows)
    print('Angle checks:',meta['follow_pass'],'/',len(rows))
    print('New results in',root)
    with (root/'run.json').open('x',encoding='utf8',newline='') as f:
        json.dump(meta,f,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
