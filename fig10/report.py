"""Assemble publication tables AFTER solving and freezing both numerical studies."""
import argparse, csv, json, math, statistics as st
from pathlib import Path
import os
HERE=Path(__file__).resolve().parent
DB=(0,10,20)
KEYS=('NoRIS','TwoStage','AO')
HOT=Path(os.environ.get('RELEASE_STAGE',HERE.parent/'replay'))/'origins/hotspot'
REF=HOT.parents[1]/'strict/validation/hotspot-fig10-grid-20261229/ieee-fig10-readings.json'

def read(f):return json.loads(f.read_bytes())
def rows(f):return list(csv.DictReader(f.read_text(encoding='utf8').splitlines()))
def write(out,table):
    with out.open('w',encoding='utf8',newline='') as f:
        a=csv.DictWriter(f,fieldnames=table[0],lineterminator='\n')
        a.writeheader()
        a.writerows(table)

def paired(x,y):
    delta=[a-b for a,b in zip(x,y,strict=True)]
    return st.mean(delta),st.stdev(delta)/math.sqrt(len(delta))

def compare(folder,legacy):
    # These reference observations are used only for differences and readout uncertainty.
    ref={(a['satellite_db'],a['U'],a['scheme']):a for a in read(REF)['rows']}
    archive={(int(a['db']),int(a['U']),a['scheme']):a for a in rows(legacy/'legacy.csv')}
    fresh={a['db']:a for a in read(legacy/'fresh.json')['rows']}
    bridge={(int(a['db']),int(a['U']),a['method']):a for a in rows(HOT/'physical.csv')
            if a['profile']=='historical' and a['method'] in KEYS}
    if len(archive)!=54 or ref.keys()!=archive.keys() or len(bridge)!=42:raise ValueError('inputs')
    table=[];scores=[];limits=[]
    for i in range(1,19):
        db=DB[(i-1)//6];u=(i-1)%6+1
        cases={m:read(folder/f'{m}{i:02}.json') for m in 'BA'}
        for m,q in cases.items():
            if (q['model'],q['case'],q['db'],q['U'])!=(m,i,db,u):raise ValueError('identity')
            g=q['gate'];b=q['bound']
            limits.append(dict(model=m,case=i,satellite_dB=db,U=u,K=16-u,lower=b['lower'],upper=b['upper'],
                ceiling_dB=10*math.log10(b['upper']),required=g['target'],admitted=g['feasible'],
                protected_only_W=g.get('required'),excluded_lower_W=g.get('lower')))
        for key in KEYS:
            idx=(db,u,key)
            r=ref[idx]['reference_rate']
            old=archive[idx]['returned']
            a=float(old) if old else None
            if (a is None)!=(u==5 and key=='AO'):raise ValueError('history coverage')
            row=dict(case=i,satellite_dB=db,U=u,scheme=key,paper=r,reading_allowance=ref[idx]['reading_allowance'],
                     archive=a,archive_minus_paper=None if a is None else a-r,
                     independent_old_AO=fresh[db]['best'] if a is None else None,
                     old_inputs_full_constraints=bridge.get(idx,{}).get('mc_mean'))
            for m,q in cases.items():
                y=q['designs'].get(key)
                rate=y['mc']['mean'] if y else None
                row[m]=rate
                row[m+'_minus_paper']=rate-r if y else None
                row[m+'_pct_vs_paper']=100*(rate-r)/r if y else None
                row[m+'_se']=y['mc']['se'] if y else None
                if not y: continue
                t=y['trials'];j=y['index'];d=y['mc']
                def pair(k):return paired(d['samples'],q['designs'][k]['mc']['samples'])
                gain,sd=pair('NoRIS')
                gap,sg=pair('TwoStage')
                scores.append(dict(model=m,case=i,satellite_dB=db,U=u,scheme=key,
                    moment=y['score'],mean=rate,se=d['se'],delta_from_direct=gain,paired_se_direct=sd,
                    delta_from_TwoStage=gap,paired_se_TwoStage=sg,
                    minimum_protected=min(y['sinr'][:16-u]),max_user_outage=max(d['outage']),
                    active_HUs=sum(z>1.e-7 for z in d['users'][-u:]),
                    min_HU_rate=min(d['users'][-u:]),starts=len(t),stopped=sum(b['stopped'] for b in t),
                    selected=j,selected_stopped=t[j]['stopped'],samples=q['draws']))
            table.append(row)
    return table,scores,limits

def summarise(table,scores,limits):
    summary={}
    for name in ['archive','B','A']:
        group=[r for r in table if r[name] is not None]
        s=[r for r in scores if r['model']==name]
        d={}
        for method in ('all',)+KEYS:
            sub=[r for r in group if method=='all' or r['scheme']==method]
            if not sub:raise ValueError('empty group')
            x=[r[name]-r['paper'] for r in sub]
            worst=max(sub,key=lambda r:abs(r[name]-r['paper']))
            d[method]=dict(n=len(x),bias=st.mean(x),mae=st.mean(map(abs,x)),rmse=math.sqrt(st.mean(t*t for t in x)),
                min=min(x),max=max(x),worst_case=worst['case'],worst_scheme=worst['scheme'],
                within_reading_interval=sum(abs(t)<=r['reading_allowance'] for t,r in zip(x,sub)))
            su=[r for r in s if r['scheme']==method]
            if su:
                gain=[r['delta_from_direct'] for r in su]
                d[method].update(min_gain=min(gain),max_gain=max(gain),mean_gain=st.mean(gain),
                    positive=sum(g>0 for g in gain),positive_2se=sum(r['delta_from_direct']>2*r['paired_se_direct'] for r in su),
                    stopped=sum(r['stopped'] for r in su),starts=sum(r['starts'] for r in su),
                    winners_stopped=sum(r['selected_stopped'] for r in su),min_rate=min(r['mean'] for r in su),
                    max_rate=max(r['mean'] for r in su))
        summary[name]=d
    return summary

def extra_table(folder,extra):
    out=[]
    for r in read(extra)['rows']:
        m,i=r['model'],r['case']
        q=read(folder/f'{m}{i:02}.json')
        v=r['design'];d=v['mc'];w=q['designs']
        row=dict(model=m,case=i,satellite_dB=q['db'],U=q['U'],selected=r['selected'],
                 extra_active_blocks=len(r['active']),phase_steps=r['phase_log']['steps'],
                 moment=v['score'],mean=d['mean'],se=d['se'],min_HU_rate=min(d['users'][-q['U']:]),
                 active_HUs=sum(x>1.e-7 for x in d['users'][-q['U']:]))
        for key in KEYS:
            gain,se=paired(d['samples'],w[key]['mc']['samples'])
            row['mean_'+key]=w[key]['mc']['mean']
            row['delta_'+key]=gain
            row['paired_se_'+key]=se
        out.append(row)
    return out

def markdown(table):
    d=['# 图 10 逐点比较','',
       '[三版结果](README.md) · [可下载表格](comparison.csv) · [逐次配对统计](scores.csv) · [普通用户准入](limits.csv)','',
       '单位为 bit/s/Hz。括号里是该列减去论文读数。档案是旧计分，B、A 是新求得的波束在 1,000 次衰落下的均值。**同一列内比较有无 RIS**，才能看出这一版中 RIS 的贡献。原图逐点读取范围见表格。','',
       '“缺档”指当年的最后一列数据没有保存下来。三个点的独立重算放在[历史版](legacy/README.md)。“未通过”指只给普通用户发信号也不能同时达到 −3 dB。','']
    def cell(r,key):
        x=r[key]
        if x is None:return '缺档' if key=='archive' else '未通过'
        return f"{x:.3f} ({x-r['paper']:+.3f})"
    names=dict(NoRIS='无 RIS',TwoStage='两阶段',AO='交替优化')
    for db in DB:
        d.extend([f'## 星地莱斯因子 {db} dB','',
            '| 热点数 | 方法 | 论文 | 历史 | 阵列 B | 分开指向 A |',
            '|---:|---|---:|---:|---:|---:|'])
        for r in table:
            if r['satellite_dB']!=db:continue
            d.append(f"| {r['U']} | {names[r['scheme']]} | {r['paper']:.3f} | "+' | '.join(cell(r,k) for k in ('archive','B','A'))+' |')
        d.append('')
    return '\n'.join(d)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results',type=Path,default=HERE/'results')
    ap.add_argument('--legacy',type=Path,default=HERE/'legacy')
    ap.add_argument('--extra',type=Path,default=HERE/'extra.json')
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    t,s,l=compare(a.results,a.legacy)
    x=extra_table(a.results,a.extra)
    report=summarise(t,s,l)
    a.out.mkdir(parents=True,exist_ok=True)
    for name,data in (('comparison',t),('scores',s),('limits',l),('extra',x)):
        write(a.out/(name+'.csv'),data)
    (a.out/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf8',newline='\n')
    (a.out/'POINTS.md').write_text(markdown(t),encoding='utf8',newline='\n')
    from plot import charts
    charts(a.out,t,s,x)
