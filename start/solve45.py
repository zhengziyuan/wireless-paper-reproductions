"""Compute cooperative Figures 4 and 5 from geometry. All outputs are new."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
COOP = HERE/'origins'/'coop'
if not COOP.is_dir():
    COOP = HERE.parent/'replay'/'origins'/'coop'
POLISH = COOP/'polish'
NAMES = {'AP-AO':'AP','MR-S-TS':'MR-S','MR-TTS-TS':'MR-TTS'}
ACTIVE = False
READS = []
FORBIDDEN = ('.svg','.svgz','.eps','.pdf','.ps','.png','.jpg','.jpeg','.fig',
             '.mat','.csv','.json','.tsv','.npy','.npz','.html','.parquet','.h5')


def watch(event,args):
    if event=='wireless.fig45.check':
        args[0].append(True)
    if event=='open' and ACTIVE and isinstance(args[0],(bytes,str)):
        name = os.fsdecode(args[0])
        if name.lower().endswith(FORBIDDEN):
            READS.append(Path(name).name)
            raise PermissionError('No old data, plots or solver states during solves')


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def result(row):
    """Select entire feasible solutions and check all six users before plotting."""
    require(row['seeds']=='fresh','not regenerated from geometry')
    f = row['figure']
    paths = row['paths']
    cap = row['settings']['limit']
    require(row['settings']==dict(limit=cap,power=50.,signed=True,single=0.,
                                   cells=25,leo_db=20 if f==4 else 0,ground_db=10.),
            'Figure 4/5 settings')
    require(row['selected']==max(paths,key=lambda k:paths[k]['end']['value']),'choice')
    for path in paths.values():
        for p in (path['start'],path['end']):
            require(len(p['power'])==3 and min(p['power'])>=0 and max(p['power'])<=50+1e-7,
                    'satellite power')
            require(0<=p['gt']<=cap+1e-9,'protected station')
            require(len(p['sinr'])==6 and min(p['sinr'])>0
                    and abs(min(p['sinr'])-p['value'])<=1e-8,'six user minimum')
            require(len(p['angles'])==6 and all(len(a)==25 for a in p['angles']),
                    'panel dimensions')
        require(path['end']['value']>=path['start']['value']-1e-8,'retained point')
    best_path = paths[row['selected']]
    best = best_path['end']
    return dict(figure=f,case=row['case'],cap=cap,method=NAMES[row['method']],
                original=paths['own']['start']['value'],same_start=paths['own']['end']['value'],
                refined=best['value'],chosen_start=row['selected'],angle_pass=int(best['balanced']),
                stop=best_path['stop'],paths=len(paths),
                attempts=sum(len(p['trace']) for p in paths.values()),
                interference=best['gt'],power_max_W=max(best['power']),
                **{'user_'+str(i):s for i,s in enumerate(best['sinr'],1)})


def compute(args):
    global ACTIVE
    for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS',
              'VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[k]='1'
    sys.path.insert(0,str(POLISH))
    # Finish importing SciPy (and its installer metadata) before monitoring
    # the model. No study module has been imported at this point.
    import numpy,scipy
    import scipy.optimize,scipy.special
    sys.addaudithook(watch)
    test=[]
    sys.audit('wireless.fig45.check',test)
    require(test and __debug__,'use CPython without -O')
    ACTIVE = True
    try:
        import search
        require(Path(search.__file__).resolve()==POLISH/'search.py','implementation')
        which = [tag for f,tag,cfg in search.grid() if
                 args.all or ((args.figure or 4)==f and
                 (args.curve or abs((args.limit if args.limit is not None else .08)-cfg.limit)<1e-12))]
        require(len(which)==(24 if args.all else 12 if args.curve else 1),
                'select 0.01, 0.02, ..., 0.12')
        states,rows = [],[]
        for s in search.study(which,source=None):
            z = result(s)
            print('Fig',z['figure'],z['cap'],z['method'],
                  '%.7f -> %.7f'%(z['original'],z['refined']),z['stop'],flush=True)
            rows.append(z)
            states.append(s)
        require(not READS,'forbidden input attempts: '+repr(READS[:5]))
        require(len(rows)==len(which)*3,'incomplete solver coverage')
    finally:
        ACTIVE=False
    meta = dict(python=sys.version.split()[0],numpy=numpy.__version__,scipy=scipy.__version__,
                cases=which,source='geometry',forbidden_opens=READS,
                paths=sum(z['paths'] for z in rows),attempts=sum(z['attempts'] for z in rows),
                angle_checks=sum(z['angle_pass'] for z in rows),rows=len(rows))
    return states,rows,meta


def plot(data):
    # Two series share this method's scale. No interpolation in the solver.
    import html
    if len(data)==1:
        return ''
    left,width,height,base=62,636,190,227
    top=max(1,math.ceil(max(q['refined'] for q in data)))
    color='#005d68'
    p=['<svg viewBox="0 0 740 276" role="img" aria-label="最低 SINR 随干扰限额的变化">']
    x=lambda i:left+width*i/(len(data)-1)
    y=lambda v:base-v*height/top
    for i in range(5):
        v=top*i/4
        p.append(f'<path d="M{left} {y(v):.5f}h{width}" stroke="#d5e0e5"/><text x="49" y="{y(v)+5:.4f}" text-anchor="end">{v:g}</text>')
    for key,stroke,fill,dash in [('original','#9f4b25','white','5 4'),('refined',color,color,'none')]:
        pts=' '.join(f'{x(i):.4f},{y(row[key]):.5f}' for i,row in enumerate(data))
        p.append(f'<polyline points="{pts}" fill="none" stroke="{stroke}" stroke-width="2.4" stroke-dasharray="{dash}"/>')
        for i,row in enumerate(data):
            p.append(f'<circle cx="{x(i):.4f}" cy="{y(row[key]):.5f}" r="{4.9 if key=="original" else 3.2}" fill="{fill}" stroke="{stroke}" stroke-width="1.7"><title>{html.escape(key)} {row[key]:.7f}</title></circle>')
    for i,row in enumerate(data):
        p.append(f'<text x="{x(i):.4f}" y="251" text-anchor="middle">{row["cap"]:.2f}</text>')
    return ''.join(p)+'</svg>'


def report(rows,meta):
    parts=['''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>多星多 RIS · 实际计算结果</title>
<style>body{font:17px/1.7 system-ui,sans-serif;color:#172f43;max-width:840px;margin:40px auto;padding:0 20px}
h1,h2,h3{line-height:1.35}h2{margin-top:48px}h3{margin:34px 0 0;color:#005d68}
small{color:#496174}strong{color:#005d68}svg{width:100%;font:14px system-ui;fill:#29445b}
section{overflow:auto}table{font-variant-numeric:tabular-nums;border-collapse:collapse;min-width:620px;width:100%;font-size:15px}
td,th{padding:7px 12px;text-align:right;border-bottom:1px solid #d8e3e7}
td:first-child,th:first-child{text-align:left}th{background:#ebf4f5}
a{color:#005d68}summary{cursor:pointer}@media print{h2,h3{break-after:avoid}section,svg{break-inside:avoid}}</style>
<small>多星多 RIS　 /　 图 4 和图 5 的计算结果</small><h1>六位用户中，信号最差的那个人改善了多少？</h1>
<p>每颗卫星的平均功率上限是 50 W。先按几何位置和信道统计量算出每个人的信干噪比（SINR），再找出最低值。MR-TTS 按当前信道发射，也按统计量计分。</p>
<p><b style="color:#9f4b25">Original</b> 是第一轮复算。<strong>Refined</strong> 是继续调相位、重新分配功率后留下的最好可行方案。表里还列出只从原方案继续算的结果。</p>
<p>干扰限额等于受保护站允许的干扰除以噪声。三列比较都用最低 SINR 的线性值，越高越好。</p>''']
    if len(rows)>3:
        parts.append('<p>横轴是干扰限额，纵轴是最低 SINR。空心点是第一轮复算，实心点是追加搜索后。各图纵轴刻度可能不同。点很近时请看数字。每个点都经过计算，连线只帮助阅读。</p>')
    role={'AP':'自由调整发射波束','MR-S':'按平均信道选发射方向','MR-TTS':'按当前信道选发射方向'}
    name={'own':'原方案','neighbor':'更紧的限额','ap':'同档 AP'}
    for f in (4,5):
        group=[r for r in rows if r['figure']==f]
        if not group:
            continue
        parts.append(f'<h2>图 {f} · 低轨链路莱斯因子 {20 if f==4 else 0} dB</h2>')
        for key in role:
            data=sorted((q for q in group if q['method']==key),key=lambda q:q['cap'])
            parts.append('<h3>'+key+' · '+role[key]+'</h3>'+plot(data))
            parts.append('<section><table><thead><tr><th>干扰限额</th><th>第一轮</th><th>沿用原起点</th><th>追加搜索后</th><th>入选起点</th><th>角度检查</th></tr></thead><tbody>')
            for q in data:
                parts.append('<tr><td>%.2f</td><td>%.6f</td><td>%.6f</td><td><strong>%.6f</strong></td><td>%s</td><td>%s</td></tr>'%(
                  q['cap'],q['original'],q['same_start'],q['refined'],name[q['chosen_start']],
                  '通过' if q['angle_pass'] else '未通过'))
            parts.append('</tbody></table></section>')
    parts.append(f'<p>共 {len(rows)} 项，{meta["angle_checks"]} 项通过角度检查。未通过时仍保留可行结果。通过检查也不能保证全局最优。不同方法的计算量不同。</p>')
    parts.append('<p><a href="scores.csv">每位用户的数值</a> · <a href="run.json">运行记录</a> · <a href="states/">相位、发射系数和搜索过程</a></p></html>')
    return '\n'.join(parts)+"\n"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--figure',type=int,choices=(4,5))
    p.add_argument('--limit',type=float,help='0.01 through 0.12 in 0.01 steps')
    p.add_argument('--curve',action='store_true',help='all 12 points of one figure')
    p.add_argument('--all',action='store_true',help='solve both figures')
    p.add_argument('--out',type=Path,required=True,help='new output folder')
    args=p.parse_args()
    if (args.all and (args.curve or args.figure or args.limit is not None)) or (args.curve and args.limit is not None):
        p.error('choose one point, one curve or --all')
    out=args.out.resolve()
    if out.exists() or args.out.is_symlink() or out.is_relative_to(COOP):
        p.error('use a new folder outside the solver source')
    states,rows,meta=compute(args)
    out.mkdir(parents=True)
    (out/'states').mkdir()
    for row in states:
        path=out/'states'/(row['case']+'-'+row['method']+'.json')
        with path.open('x',encoding='utf8',newline='') as f:
            json.dump(row,f,allow_nan=False,separators=(',',':'))
            f.write('\n')
    with (out/'scores.csv').open('x',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    meta['scores_sha256']=hashlib.sha256((out/'scores.csv').read_bytes()).hexdigest()
    with (out/'run.json').open('x',encoding='utf8',newline='') as f:
        json.dump(meta,f,allow_nan=False,indent=2)
        f.write('\n')
    with (out/'report.html').open('x',encoding='utf8',newline='') as f:
        f.write(report(rows,meta))
    print('Open',out/'report.html')


if __name__=='__main__':
    main()
