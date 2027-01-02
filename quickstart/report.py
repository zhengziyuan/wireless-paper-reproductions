"""Read just a new solve folder and write a local, script-free calculation notebook.

Usage: python -B report.py six-solves results.html
A one-paper output folder works as well. No NumPy or plotting package needed.
"""
import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
import hashlib
from html import escape
import json
from math import isclose, isfinite
from pathlib import Path
import re

SOURCE = 'https://github.com/zhengziyuan/wireless-paper-reproductions/blob/main/replay/'
GUIDE = SOURCE + 'EXAMPLES.md'


def check(ok, message):
    if not ok:
        raise ValueError(message)


def numeric(value):
    check(type(value) in (int, float) and isfinite(value), 'expected a finite number')
    return value


def equal(a, b, label):
    check(isclose(numeric(a), numeric(b), rel_tol=1e-7, abs_tol=1e-8), label)


def percentage(a):
    check(0 <= numeric(a) <= 1, 'fraction')
    return f'{100*a:g}%'


def outcome(b):
    check(type(b) is bool, 'expected a boolean')
    return '通过' if b else '未通过'


def finite_tree(obj):
    if isinstance(obj, dict):
        for k in obj:
            finite_tree(obj[k])
    elif isinstance(obj, list):
        for t in obj:
            finite_tree(t)
    elif type(obj) in (float, int):
        numeric(obj)


def grid(headers, rows):
    head = ''.join(f'<th scope="col">{escape(str(s))}</th>' for s in headers)
    body = []
    for values in rows:
        check(len(values) == len(headers), 'table length')
        cells = ''.join('<td>'+escape(str(s))+'</td>' for s in values)
        body.append('<tr>'+cells+'</tr>')
    return '<div class="grid"><table><thead><tr>'+head+'</tr></thead><tbody>'+''.join(body)+'</tbody></table></div>'


def bars(title, pairs, digits=5):
    # For positive quantities only. All bars start at zero.
    top = max(numeric(x) for _, x, _ in pairs)
    check(top > 0, 'bar scale')
    output = ['<h3>'+escape(title)+'</h3>']
    for name, x, accent in pairs:
        check(x >= 0, 'negative bar')
        kind = ' new' if accent else ''
        output.append(f'<div class="bar{kind}"><span>{escape(name)}</span>'
                      f'<div aria-hidden="true"><i style="width:{100*x/top:.8f}%"></i></div>'
                      f'<b>{x:.{digits}f}</b></div>')
    return ''.join(output)


def highlight(value, unit, label):
    return (f'<div class="focus"><strong>{escape(str(value))}</strong> <em>{escape(unit)}</em>'
            f'<span>{escape(label)}</span></div>')


def note(s):
    return '<p>'+escape(s)+'</p>'


def detail(s, body):
    return f'<details><summary>{escape(s)}</summary>{body}</details>'


def hot(e):
    x = e['statistical_case13']
    l, u = map(numeric, x['protected_only_100W_dB'])
    goal = numeric(x['requested_dB'])
    check(l <= u < goal and x['simultaneous'] is False, 'admission interval')
    h, f = e['instantaneous_six_hotspots'], e['minimum_service']
    check(h['figure'] == '4b' and h['draws'] == f['draws'] == 8, 'hotspot example')
    check(numeric(f['lowest']) >= numeric(f['target'])-1e-8, 'service floor')
    lower = Decimal.from_float(l).quantize(Decimal('1e-10'),rounding=ROUND_FLOOR)
    upper = Decimal.from_float(u).quantize(Decimal('1e-10'),rounding=ROUND_CEILING)
    label = Decimal.from_float(u).quantize(Decimal('1e-6'),rounding=ROUND_CEILING)
    out = highlight(str(label), 'dB', f'仅服务 15 位保护用户时的上界，要求 {goal:g} dB')
    out += note(f'统计场景 13。最大化最弱用户 SINR 所得的数值区间为 [{lower}, {upper}] dB，显示时向外取整。'
                '即使将 100 W 全部给受保护用户，上界也达不到要求。这个阵列配置无法同时服务，不能填入零速率充当有效点。')
    keys = ('Direct','Random','Trust','AO20','Alternating','Joint')
    out += bars('另一实验 · 图 4b 的平均和速率 (bit/s/Hz)',
                [(k, h['sum_rate'][k], k == 'Joint') for k in keys])
    out += note(f"瞬时六热点共 {h['draws']} 次信道。AO20 是中间步。交替更新与联合更新分别有 "
                f"{h['stopped']['Alternating']} 和 {h['stopped']['Joint']} 次满足本例停止判据。")
    out += note(f"另加每人 {f['target']:g} bit/s/Hz 的服务下限时，最低为 {f['lowest']:.6f} bit/s/Hz，"
                f"平均和速率 {f['sum_rate']:.5f} bit/s/Hz。三个实验各有自己的约束。")
    return out


def coop(e):
    cfg = e['settings']
    check(e['figure'] == 4 and cfg['single'] == 0 and e['starts'] == 3, 'constellation')
    keys = ('AP-NoRIS','AP-AO','MR-S-NoRIS','MR-S-PA','MR-S-TS',
            'MR-TTS-NoRIS','MR-TTS-PA','MR-TTS-TS')
    low = e['weakest']
    check(set(low) == set(e['per_user']) == set(keys), 'methods')
    for key in keys:
        seq = e['per_user'][key]
        check(len(seq) == 6 and min(map(numeric,seq)) >= 0, 'users')
        equal(min(seq), low[key], 'weakest receiver '+key)
    out = highlight(f"{low['AP-AO']:.6f}", '线性 SINR', 'AP-AO 的最弱用户')
    out += note(f"图 4 的一个点。三颗低轨卫星，每星 {numeric(cfg['power']):g} W，"
                f"低轨莱斯因子 {numeric(cfg['leo_db']):g} dB，保护门限 {numeric(cfg['limit']):g}。"
                '从几何计算复信道，在同一组控制下逐用户计算 SINR，然后取六人中的最小值。')
    out += bars('最低 SINR · 线性值',[(k, low[k], k=='AP-AO')for k in keys],6)
    delta = low['AP-AO'] - low['AP-NoRIS']
    out += note(f'AP-AO 相对 AP-NoRIS 的差为 {delta:+.6f}。这是当前设置的比较，'
                '改变星座、干扰限额或面板配置后应重新优化。')
    tab = grid(['方法']+[f'U{i+1}' for i in range(6)],
               [[k]+[f'{v:.10f}' for v in e['per_user'][k]] for k in keys])
    return out+detail('查看八组逐用户结果',tab)


def ma(e):
    old, new = e['initial_fast'], e['refined']
    check(e['figure'] == 5 and e['apertures'] == 2 and e['scattering_draws_per_layout'] == 10,
          'MA layouts')
    out = highlight(f"{numeric(new['ZF']['mean_fast'])-numeric(old['ZF']):+.5f}",
                    'bit/s/Hz', 'ZF 的快时标速率差')
    out += note('图 5。先根据几何决定慢时标位置，再根据每次散射实现求快时标波束。'
                '初值来自逐坐标移动。位置精修使用联合搜索。每个布局的前后评价共用 10 次散射。')
    pairs, rows = [], []
    for k in ('MRT','ZF'):
        v = new[k]
        check(numeric(v['mean_slow_gain'])>=-1e-8, 'slow objective')
        pairs += [(k+' · 初值',old[k],False),(k+' · 精修',v['mean_fast'],True)]
        rows.append([k,f"{v['mean_slow_gain']:+.6f}",f"{v['power_error']:.2e}",
                     f"{v['leakage']:.2e}" if k=='ZF' else '—',f"{v['stopped']}/2"])
    out += bars('两个布局的快时标平均和速率 (bit/s/Hz)',pairs)
    out += grid(['波束','慢目标差','功率误差','泄漏','停止'],rows)
    return out+note('慢时标代理目标与快时标实际速率使用不同的评价式。两份布局不能代表全部用户几何。')


def isac(e):
    check(e['figure'] == 3 and e['id'] == 42 and e['channels'] == len(e['second_order']) == 2,
          'ISAC experiment')
    equal(e['utility'],e['rate']-10*e['nmse'],'utility')
    out = highlight(f"{e['utility']:.6f}", 'U', '初次联合优化的平均效用')
    out += note(f"图 3，设置 42，b = {e['b']}，{e['power_dBm']} dBm。每个状态都用同一波束、相位和旋转角"
                f"计算 U = R − 10 NMSE。精修前的平均 R = {e['rate']:.6f} bit/s/Hz，平均 NMSE = {e['nmse']:.6f}。")
    rows = []
    for j, r in enumerate(e['second_order'], 1):
        equal(r['utility'],r['rate']-10*r['nmse'],'refined utility')
        rows.append([j,f"{r['rate']:.6f}",f"{r['nmse']:.6f}",f"{r['utility']:.6f}",
                     f"{r['gain']:+.8f}",f"{r['residual']:.2e}"])
    equal(sum(t['utility']-t['gain']for t in e['second_order'])/2,e['utility'],'gain accounting')
    out += '<h3>二阶精修后 · 逐信道</h3>'
    out += grid(['信道','R','NMSE','U','效用差','残差'],rows)
    out += note(f"初次联合更新中有 {percentage(e['joint_stop_fraction'])} 的样本达到连续小增量条件。"
                '这项判据只描述目标变化。上表另列二阶精修后的残差，仍需区分可见性边界与平滑驻点。')
    return out+detail('查看精修前的最大残差',grid(['字段','值'],[[k,f'{v:.6g}']for k,v in e['residuals'].items()]))


def comm(e):
    check(e['figure'] == 8 and e['users'] == len(e['schedule']) == len(e['per_user']) == 4,
          'communication setup')
    equal(min(map(numeric,e['per_user'])),e['sliding'],'minimum SNR')
    out = highlight(f"{e['sliding']:.6f}", '线性 SNR', '四人共用相位时的最低值')
    out += note(f"图 8。固定层为 2 × 2，滑动层为 1 × 1。对每个方案筛选 {e['initial_starts']:,} 个起点。"
                '所有用户共用相位，每人可选停点。固定层对照只含四个单元，不能用这组数声称等硬件优势。')
    out += bars('最低 SNR · 线性值',[('固定层',e['fixed'],False),('加滑动层',e['sliding'],True)],6)
    rows = [[i+1,k,f'{v:.10f}']for i,(k,v)in enumerate(zip(e['schedule'],e['per_user'],strict=True))]
    out += grid(['用户','停点编号','SNR'],rows)
    return out+note(f"差值 {e['sliding']-e['fixed']:+.6f}。固定停点后的局部检查{outcome(e['passed'])}。"
                    '上表没有计入逐用户切换所需的移动时间。')


def sense(e):
    s = e['scene']
    k = s['Kphi']*s['Ktheta']
    check(k == 9 and s['ms1'] == [20,20] and s['ms2'] == [16,16], 'sensing example')
    levels = e['worst_dB']
    poses = e['offsets']
    keys = ('single_PRI','archive')
    pairs = []
    for key in keys:
        check(len(poses[key]) == k and all(type(v) is int and 0 <= v < 25 for v in poses[key]), 'offsets')
        tag = '单 PRI' if key=='single_PRI' else '存档系数'
        pairs.append([tag,f'{numeric(levels[key]):.6f} dB',outcome(e['passed'][key])])
    out = highlight(k, '个目标', f"20 × 20 和 16 × 16 两层，{numeric(s['power_dbm']):g} dBm")
    out += note('从同一组初始相位开始，分别按两种信号与噪声归一化计算回波、干扰和噪声。'
                '每一行都重新选相位及停点，取九个目标中最小的 SINR。')
    out += grid(['归一化','最低 SINR','局部检查'],pairs)
    out += '<h3>逐目标的停点编号</h3>'
    rows = [[i+1,a,b]for i,(a,b)in enumerate(zip(poses[keys[0]],poses[keys[1]],strict=True))]
    out += grid(['目标','单 PRI','存档系数'],rows)
    return out+note('两行的标度不同，不能相减当作优化增益。编号相同也不意味着相位相同。')


PAPERS = {
    'cooperative-satcom':('多星与多 RIS','Cooperative satellites',coop,'coop/propagation/MODEL.md'),
    'hotspot-satcom':('卫星热点','Hotspot service',hot,'hotspot/INSTANT.md'),
    'two-timescale-ma':('双时间尺度可移动天线','Movable antennas',ma,'ma/MATH.md'),
    'rotatable-isac':('可旋转阵列通感','Rotatable arrays',isac,'isac-kkt/README.md'),
    'mis-communications':('滑动阵面通信','Movable surface · links',comm,'mis/LINKS.md'),
    'mis-sensing':('滑动阵面感知','Movable surface · echoes',sense,'mis/ECHO.md'),
}


def read_json(path):
    check(path.is_file() and not path.is_symlink() and path.stat().st_size < 512*1024, 'input file')
    raw = path.read_bytes()
    obj = json.loads(raw)
    finite_tree(obj)
    return obj, hashlib.sha256(raw).hexdigest()


def inspect_paper(root, meta):
    paper = meta['paper']
    folder = root/paper
    check(folder.resolve() == folder, 'paper directory')
    obj, stamp = read_json(folder/'result.json')
    check(paper == obj['paper'], 'paper')
    deps = obj['dependencies']
    check(deps['python_graphics_opens'] == deps['unlisted_release_inputs'] == 0,'dependency boundary')
    rows = []
    for name, field, label in [('python_sources','sources','代码'),('numerical_inputs','data','初始数据')]:
        group = deps[name]
        check(type(meta[field]) is int and len(group)==meta[field],name)
        for rel, expected in sorted(group.items()):
            check(re.fullmatch(r'[0-9a-zA-Z_./-]+',rel) and '..' not in rel.split('/'), 'relative path')
            f = folder/rel
            check(f.resolve().is_relative_to(folder) and f.is_file() and f.stat().st_size < 4*1024**2, 'work inputs')
            check(hashlib.sha256(f.read_bytes()).hexdigest()==expected,'changed file '+rel)
            rows.append([label,rel,expected[:12]])
    check('solve_one.py' in deps['python_sources'] and 1 <= len(rows) <= 80, 'recipe')
    title, en, fn, page = PAPERS[paper]
    content = fn(obj['example'])
    notes = note(f"结果文件 SHA-256 · {stamp}")
    notes += grid(['类型','本次工作目录中的相对路径','SHA-256 前 12 位'],rows)
    notes += note('逐文件与本次结果中的摘要核对。此页不重做优化，也不能鉴别被整套替换的记录。')
    sec = numeric(meta['seconds'])
    check(sec >= 0, 'elapsed time')
    versions = ' · '.join(str(meta[k])for k in ('python','numpy','scipy'))
    return (f'<article id="{paper}"><header><div class="en">{en}</div><h2>{title}</h2>'
            f'<a href="{SOURCE}origins/{page}">模型与推导 ↗</a></header>{content}'
            f'<footer>{meta["sources"]} 份代码 · {meta["data"]} 份数据 · {sec:.2f} s'
            f'<small>Python · NumPy · SciPy　{escape(versions)}</small></footer>'
            +detail('核查输入和输出摘要',notes)+'</article>')


STYLE = """
*{box-sizing:border-box}
:root{--ink:#14344b;--sea:#086752;--sky:#427398;--line:#d8e1e4;--pale:#edf3f6}
body{margin:0;background:#f2f5f4;color:var(--ink);font:16px/1.7 system-ui,'Microsoft YaHei',sans-serif}
main{margin:auto;padding:36px 22px 56px;max-width:1140px}
h1,h2,h3,p{margin:0}h1{font-size:clamp(26px,4vw,38px);letter-spacing:.02em}
.intro{display:flex;gap:12px;justify-content:space-between;align-items:center}
.intro b{font:600 12px/1.2 system-ui;color:var(--sea);letter-spacing:.15em}
p{font-size:.95em;color:#314d62;margin:14px 0;overflow-wrap:anywhere}
.en{font:650 12px/1.6 system-ui;letter-spacing:.12em;text-transform:uppercase;color:var(--sea)}
a{color:#006456;text-underline-offset:4px;text-decoration-thickness:1px}
nav{display:flex;flex-wrap:wrap;gap:7px 22px;margin:20px 0 24px}nav a{font-size:14px}
#list{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(460px,100%),1fr));align-items:start;gap:24px}
article{background:white;padding:25px 28px;border-top:4px solid var(--sea);min-width:0;scroll-margin-top:12px}
header{position:relative;border-bottom:1px solid var(--line);padding-bottom:14px}
header a{font-size:13px;position:absolute;bottom:18px;right:0}h2{font-size:23px}
h3{font-size:15px;margin:16px 0 10px}
.focus{margin-top:15px;line-height:1.5;font-weight:550}
.focus strong{font-size:36px;letter-spacing:-.02em;color:var(--sea);font-variant-numeric:tabular-nums}
.focus em{font-size:14px;font-style:normal;color:var(--sea)}.focus span{display:block;font-size:14px}
.bar{display:grid;grid-template-columns:116px 1fr 86px;gap:9px;align-items:center;font-size:13px;
       margin:7px 0;font-variant-numeric:tabular-nums}
.bar div{background:var(--pale)}i{height:12px;display:block;background:var(--sky)}
.bar b{text-align:right}.new b{color:var(--sea)}.new i{background:var(--sea)}
.grid{max-width:100%;overflow:auto}
table{font-size:13px;white-space:nowrap;border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}
th,td{padding:6px 8px;text-align:right;border-bottom:1px solid var(--line)}
th:first-child,td:first-child,details td{text-align:left}th{font-weight:600;background:var(--pale)}
footer{border-top:1px solid var(--line);padding-top:12px;margin-top:18px;color:#466677;font-size:13px}
small{display:block;font-size:12px}details{margin-top:10px;font-size:14px}
summary{color:var(--sea);font-weight:620;cursor:pointer}summary:hover{text-decoration:underline}
summary:focus,a:focus{outline:2px solid #ca6e2c;outline-offset:3px}
main>footer{margin-top:30px}
@media(max-width:550px){main{padding:22px 12px}article{padding:18px 15px}header a{position:static}
 .bar{grid-template-columns:107px 1fr 73px;font-size:12px;gap:5px}
 .intro{display:block}.focus strong{font-size:30px}th,td{padding:6px;font-size:12px}}
@media print{body{background:white;font-size:14px}main{padding:0}.intro,nav,details,header a,main>p,main>footer{display:none}
 #list{display:block}article{padding:12px 0;break-before:page}article:first-child{break-before:auto}
 i,th,.bar div{print-color-adjust:exact;-webkit-print-color-adjust:exact}}
"""


def build(root):
    root = root.resolve(strict=True)
    summary, _ = read_json(root/'summary.json')
    records = {m['paper']:m for m in summary}
    check(1<=len(records)==len(summary) and records.keys()<=PAPERS.keys(), 'paper list')
    keys = [k for k in PAPERS if k in records]
    sections = ''.join(inspect_paper(root,records[k])for k in keys)
    menu = ''.join(f'<a href="#{k}">{PAPERS[k][0]}</a>'for k in keys)
    return f"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>独立算例 · 本次求解结果</title><style>{STYLE}</style></head>
<body><main><div class="intro"><h1>本次求解 · {len(keys)} 个算例</h1>
<b>WIRELESS REPRODUCTIONS</b></div>
<p>图表来自这次计算目录里的结果。查看「核查输入和输出摘要」可追溯文件。小算例用于理解算法，
完整仿真的样本量和搜索预算见<a href="{GUIDE}">项目说明</a>。</p>
<nav>{menu}</nav><div id="list">{sections}</div>
<footer>Fresh numerical examples · Created locally from summary.json and each result.json.
The links point to the corresponding public studies. No external resources are loaded.</footer>
</main></body></html>
"""


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path,help='fresh output from independent_examples.py')
    cli.add_argument('destination',type=Path,help='new HTML file outside the solver output')
    args = cli.parse_args()
    dest = args.destination.resolve()
    if (dest.suffix.lower()!='.html' or args.destination.is_symlink() or dest.exists()
        or dest.is_relative_to(args.folder.resolve())):
        cli.error('choose a new HTML file outside the solve folder')
    page = build(args.folder)
    with dest.open('x',encoding='utf8',newline='\n')as fp:
        fp.write(page)
    print(dest.name)


if __name__=='__main__':
    main()
