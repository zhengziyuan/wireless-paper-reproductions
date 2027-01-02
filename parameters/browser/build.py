"""Build an offline parameter browser from the six checked CSVs and the plot index."""
from pathlib import Path
from hashlib import sha256
import argparse
import base64
import csv
import json
import re
import runpy

HERE=Path(__file__).resolve().parent
DATA=HERE.parent
ROOT=DATA.parent
BASE='https://github.com/zhengziyuan/wireless-paper-reproductions/'
CONFIG={
    'hotspot':('卫星热点',10,'panel=requested users=1 satellite_K_dB=20',
        'panel method x satellite_K_dB threshold_linear',
        'method panel x satellite_K_dB users protected admitted',
        '功率以瓦为单位。图 10 先查 admitted 再读速率。未通过保护要求的配置保留在表中，不能按零速率计。'),
    'coop':('多星多 RIS',4,'method=AP-AO x=0.06',
        'case method x x_unit leo_K_dB',
        'method x leo_K_dB ris_user_K_dB tx_rows leo_count cells_per_RIS phase_trials',
        '每颗低轨卫星的上限和总功率分列。干扰预算以噪声为 1。总干扰上限与每颗卫星的功率上限是不同约束。'),
    'ma':('可移动天线',20,'N=6',
        'setting_key panel N M kappa_linear',
        'panel N M kappa_linear power_W ma_beams fixed_beams',
        '先按几何和统计分数选位置，再在快衰落下计分。每行的 x_values 可覆盖一整段扫描。位置和间距用波长作单位。'),
    'isac':('旋转阵列通感',17,'scheme=Rot+Rot coordinate=0.1',
        'id scheme coordinate coordinate_unit row_kind',
        'scheme row_kind coordinate b M K rho BS_deg RIS_deg',
        '效用、速率和方向图误差来自同一状态。图 17 输入的是权重，横坐标是优化后的误差。读数时保留各版本对应的横坐标。'),
    'communication':('滑动阵面通信',11,'first_rows=1 users=2',
        'point users case variant',
        'users variant first_rows first_cols second_rows second_cols split selected_source',
        '通信以线性信噪比计分。交换阵轴时要同时变换两层尺寸和位移方向。图 10 的等单元数基准独立列出。'),
    'sensing':('滑动阵面感知',16,'variant=main scale=archived targets=6',
        'point scale design variant incidence',
        'variant scale incidence design power_dBm first_side second_side targets',
        '按两种回波系数分别优化。图 11、12 在等尺寸点仍有数值解。图 15、16 的主比较用路径展开的入射，旧预算和入射对照分别保留。'),
}
LABELS={
    'figure':'图号','point':'图内点号','panel':'子图或策略','method':'计算方法','case':'设置编号',
    'x':'输入档位','x_unit':'横轴单位','x_field':'输入类型','x_values':'扫描取值','x_count':'扫描数量',
    'layout_index':'用户布局编号','users':'服务用户数','protected':'受保护用户数','threshold_linear':'保护门限，线性',
    'satellite_K_dB':'卫星莱斯因子','ground_K_dB':'地面莱斯因子','admitted':'通过保护检查','draws':'信道样本数',
    'feeds':'馈源数','cells':'子面数','elements_per_cell':'单个子面的单元数','power_W':'功率，瓦',
    'start_recipes':'起点方案数','cap':'最大工作量','stops':'达到停止条件','source':'依据','table':'数据表',
    'metric':'计分量','leo_count':'低轨卫星数','per_leo_W':'单星上限，瓦','total_cap_W':'合计上限，瓦',
    'limit_over_noise':'干扰预算 / 噪声','gt_cap_W':'允许干扰，瓦','leo_K_dB':'低轨莱斯因子',
    'ris_user_K_dB':'表面到用户的莱斯因子','phase_trials':'相位起点数','active_RIS':'启用的表面数',
    'price_rounds':'价格更新轮数','winner0':'入选起点，从零计','setting_key':'档位','kappa_linear':'莱斯因子，线性',
    'A_lambda':'移动范围 / 波长','dmin_lambda':'最小间距 / 波长','slow_policy':'慢时标规则',
    'stored_draws_per_layout':'每布局存档样本','fresh_draws_per_layout':'每布局新样本',
    'scheme':'方案','coordinate':'输入档位','coordinate_unit':'输入单位','row_kind':'记录类别',
    'id':'设置编号','streams':'数据流数','total_W':'功率，瓦','pattern_samples':'方向图采样数',
    'wavelength_m':'波长，米','spacing_m':'间距，米','variant':'版本','first_rows':'第一层行数',
    'first_cols':'第一层列数','second_rows':'第二层行数','second_cols':'第二层列数',
    'allowed_positions':'可用停点','scheduled_entries':'调度变量数','stationary':'静止基准',
    'alternate_axis':'阵轴对照','initial_starts_per_solver':'每个求解器的初值数',
    'scale':'回波标度','design':'设计规则','first_side':'第一层边长','second_side':'第二层边长',
    'power_dBm':'发射功率，dBm','tx_W':'发射功率，瓦','targets':'目标数','available_slots':'可用停点',
    'used_slots':'实际停点数','geometric_defined':'解析相位有定义','incidence':'入射方向模型',
    'coefficient':'归一化系数','mis_seed':'相位种子','trial':'起点编号','trial_base':'编号起始值',
    'route_classes':'停点分配对称类','screened_starts':'初筛数量','pitch_wavelengths':'间距 / 波长',
    'table_rows':'对应数据行数'
}


def need(ok,*detail):
    if not ok:
        raise ValueError(detail)


def compact(lines):
    columns={}
    for name in lines[0]:
        values=[row[name] for row in lines]
        indices={s:i for i,s in enumerate(dict.fromkeys(values))}
        need(all(isinstance(s,str) for s in indices) and isinstance(name,str),'valid cells')
        column=[list(indices)]
        if 1<len(indices)<len(values):
            column.append([indices[s] for s in values])
        columns[name]=column
    return columns


def tag(s):
    return base64.b64encode(sha256(s.encode('utf8')).digest()).decode('ascii')


def text(name):
    return (HERE/name).read_text(encoding='utf8')


def source(replay,standalone,revision):
    checks=runpy.run_path(str(DATA/'check.py'))
    checks['check'](replay)
    panels=iter(checks['gallery'](replay))
    need(revision=='main' or re.fullmatch('[0-9a-f]{40}',revision),'full revision')
    bundle=dict(base=BASE,revision=revision,labels=LABELS,papers={})
    for key,(paper,first,last,count) in checks['PAPERS'].items():
        with (DATA/key/'settings.csv').open(encoding='utf8',newline='') as stream:
            rows=list(csv.DictReader(stream))
        label,opening,demo,show,filters,summary=CONFIG[key]
        need(set((show+' '+filters).split())<=rows[0].keys(),'fields',key)
        need(any(int(r['figure'])==opening and all(r[a]==b for a,b in
                 (s.split('=',1) for s in demo.split())) for r in rows),'example',key)
        figures={}
        for n in range(first,last+1):
            number,caption,plot,csvfile=next(panels)
            need(number==n and re.fullmatch(r'origins/[\w./-]+\.svg',plot)
                 and re.fullmatch(r'origins/[\w./-]+\.csv',csvfile),'chart',key)
            raw=(replay/plot).read_bytes()
            need(b'<svg' in raw[:250] and not re.search(
                rb'<(script|foreignObject|image|use)\b|\bon[a-zA-Z]+\s*=|\bhref\s*=',raw,re.I),plot)
            path='../../replay/'+plot
            if standalone:
                path='data:image/svg+xml;base64,'+base64.b64encode(raw).decode('ascii')
            figures[n]=dict(label=caption,image=path,table=csvfile)
        bundle['papers'][key]=dict(title=label,n=count,start=opening,scope=summary,figures=figures,
            demo=demo,show=show.split(),filter=filters.split(),columns=compact(rows))
    return bundle


def render(replay=ROOT/'replay',standalone=False,revision='main'):
    payload=source(replay,standalone,revision)
    safe=json.dumps(payload,ensure_ascii=False,separators=(',',':')).replace('<',r'\u003c')
    css,js=text('theme.css'),text('view.js')
    markup=text('layout.html')
    for k,v in [('C',tag(css)),('J',tag(js)),('CSS',css),('SCRIPT',js),('DATA',safe)]:
        slot='{{'+k+'}}'
        need(markup.count(slot)==1,'template slot',slot)
        markup=markup.replace(slot,v)
    need(markup.count('<script')==2 and 'innerHTML' not in markup,'script scope')
    return markup


def check(replay=ROOT/'replay'):
    normal=render(replay)
    need(normal==text('view.html'),'review copy differs')
    print('Offline viewer checked, 75 plot links, 4,160 settings.')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--replay',type=Path,default=ROOT/'replay')
    cli.add_argument('--output',type=Path,help='new self-contained HTML, includes all 75 plots')
    cli.add_argument('--revision',default='main',help='full Git revision for outgoing links')
    args=cli.parse_args()
    if args.output:
        result=render(args.replay,standalone=True,revision=args.revision)
        with args.output.open('x',encoding='utf8',newline='') as fp:
            fp.write(result)
    else:
        if args.revision!='main':
            cli.error('--revision requires --output')
        check(args.replay)
