"""Create a self-contained Chinese reading copy from newly solved parameter trials."""
import argparse
from html import escape as esc
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from run import check

TITLES = {
    'hotspot': ('卫星热点','15 位受保护用户能否同时达到要求？'),
    'coop': ('多星多 RIS','隔壁档位的相位值得试吗？'),
    'ma': ('可移动天线','选位置时分数更高，实际传输也会更快吗？'),
    'isac': ('旋转阵列通感','提高综合得分要付出多少速率？'),
    'comm': ('滑动面通信','四个人分到哪些停点？'),
    'sense': ('滑动面感知','发射功率改变，能否共用一套相位和停点？')
}
HEAD='''<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>无线通信与感知 · 参数试验</title>
<style>
:root{color:#143249;background:#fff;font:16px/1.75 "Segoe UI","Microsoft YaHei",system-ui,sans-serif;}
body{max-width:1030px;padding:34px 20px 70px;margin:auto}
header{padding:16px 0;border-bottom:3px solid #064e59}nav,small{color:#47627c}
nav a{display:inline-block;color:#005d65;margin:3px 22px 3px 0}small{font-size:14px}
h1{font-size:2.2rem;line-height:1.3;margin:.4em 0}h2{line-height:1.4;font-size:1.5rem;margin:.4em 0}
section{margin-top:3.2rem;break-inside:avoid}p{max-width:52em}
label,strong{font-weight:700;color:#005e5a}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}
td,th{text-align:right;white-space:nowrap;padding:.65em 1em;border-bottom:1px solid #d6e1e6}
td:first-child,th:first-child{text-align:left}tr:nth-child(even){background:#f7fafb}
th{color:#174758;background:#eaf3f5;font-weight:600}
div{overflow:auto}footer{border-top:1px solid #d5dfe4;padding-top:1em;margin-top:3em}
@media print{body{font-size:11px}div{overflow:visible}td,th{padding:6px 4px}nav{display:none}}
</style></head><body><header><small>无线通信与感知　/　独立参数试验</small>
<h1>改了参数，结果怎么变？</h1>
<p>每档先单独求解，再试其他候选。两次评分都在本档条件下进行。保留完整的一套可行解，不把不同人的最好值拼在一起。</p>'''


def grid(header,items):
    def row(values,k='td'):
        if len(values)!=len(header):
            raise ValueError('column count')
        return '<tr>'+''.join(f'<{k}>'+esc(str(v))+f'</{k}>' for v in values)+'</tr>'
    return ('<div><table><thead>'+row(header,'th')+'</thead><tbody>'+
            ''.join(row(v) for v in items)+'</tbody></table></div>')


def f(v,n=5):
    return f'{v:.{n}f}'.replace('-','−')


def pair(a,b):
    return f(a,4)+' → '+f(b,4)


def report(key,q):
    e=q['payload']['evidence']
    rows=q['payload']['rows']
    body=[]
    add=body.append
    add('<section id="'+key+'"><strong>'+TITLES[key][0]+'</strong><h2>'+TITLES[key][1]+'</h2>')
    if key=='hotspot':
        add('<p>只服务 15 位受保护用户，馈源间距 200 mm。比较每个人至少能达到的 SINR，下界和上界都是 dB。</p>')
        add(grid(['卫星总功率 W','本档方案','候选择优','下界','上界'],
             [(r['x'],f(r['direct'],8),f(r['best'],8),f(r['details']['lower'],8),f(r['details']['upper'],8)) for r in rows]))
        w=e['inverse'][0]
        add('<p>要达到 1 dB，所需最低功率约在 '+f(w['lower_W'],8)+' 至 '+f(w['upper_W'],8)+
            ' W 之间。即使删掉噪声，上界也只有 '+f(10*math.log10(e['noiseless']['upper']),4)+
            ' dB，低于 3 dB。该结论只适用于这套几何和统计指标。</p>')
    if key=='coop':
        add('<p>三颗卫星，每颗平均功率上限 50 W。六人最低 SINR 采用线性值。干扰限额和实际干扰都除以受保护站噪声。</p>')
        what={'held':'同比缩小','fresh':'本档求解','retuned':'重新分配'}
        items=[]
        for r in rows:
            d=r['details']
            p=next(c for c in d['choices'] if c['kind']==d['selected'] and c['source']==r['origins'][0])
            items.append([r['x'],f(r['direct']),f(r['best']),p['source'],what[p['kind']],f(p['gt'],7),f(max(p['power']),4)])
        add(grid(['干扰限额','本档最低值','择优最低值','相位来源','发射端','实际干扰','最高功率 W'],items))
        add('<p>同一组反射相位在另一个干扰限额下也可以用。采用它时，必须在当前限额下重新核算波束、功率和干扰。</p>')
    if key=='ma':
        add('<p>先看长期统计分数，再用相同的短期信道给选好的位置打分。每格从本档方案指向候选择优。单位均为 bit/s/Hz。</p>')
        add(grid(['功率 dBm','发射方法','长期分数','短期样本平均速率','两组布局的来源 dBm'],
             [(r['x'],r['method'],pair(r['direct'],r['best']),pair(r['details']['direct_fast'],r['details']['best_fast']),
               ' / '.join(map(str,r['origins']))) for r in rows]))
        add('<p>只用长期分数选位置。两组布局各十个时隙的短期平均速率可能下降。</p>')
    if key=='isac':
        add('<p>同一套波束、反射相位和机械角度，同时算出通信速率与感知误差。得分等于和速率减去权重乘归一化误差。</p>')
        add(grid(['感知权重','平均综合得分','平均速率 bit/s/Hz','平均误差','两条信道的来源权重'],
             [(r['x'],pair(r['direct'],r['best']),pair(r['details']['direct_rate'],r['details']['best_rate']),
               pair(r['details']['direct_nmse'],r['details']['best_nmse']),' / '.join(map(str,r['origins']))) for r in rows]))
        add('<p>从本档方案到择优结果，综合得分提高时，通信速率仍可能下降。表中只用了两个信道。</p>')
    if key=='comm':
        add('<p>四名用户的方位角从负半宽到正半宽等间隔排列。SNR 用线性值，越高越好。表中停点从 1 起算，原始文件从 0 起算。</p>')
        items=[]
        for r in rows:
            d=r['details']
            w=next(c for c in d['candidates'] if c['id']==d['winner'])
            fixed=r['method']=='Stationary'
            items.append([r['x'],'静止' if fixed else '滑动',f(r['direct'],7),f(r['best'],7),
                          f(d['pair_upper'],7),'固定' if fixed else ' / '.join(str(j+1) for j in w['stops'])])
        add(grid(['半宽 °','方式','本档最低值','择优最低值','两人约束上界','入选停点'],items))
        add('<p>同时检查额外的对称构造。两人的上界可以高于四人真正能取得的值。这里不扣除滑动时间。</p>')
    if key=='sense':
        labels={'single_PRI':'单脉冲间隔','archive':'旧程序设置'}
        add('<p>九个目标都要被照顾到。各行报告最弱目标的 SINR，单位为 dB。两种噪声解释分别比较，单个脉冲重复间隔仍是暂用解释。</p>')
        add(grid(['发射功率 dBm','评分设置','本档方案','候选择优','相位来源 dBm','来源设置'],
             [(r['x'],labels[r['method']],f(r['direct']),f(r['best']),r['origins'][0],labels[r['details']['winner_law']]) for r in rows]))
        d=e['robust']
        first=d['fixed_reference'][d['reference_index']]['worst_db']
        gain=d['final']['proof']['worst_db']
        add('<p>现在把一套相位和九个停点固定，用于 15 到 35 dBm 及两种噪声解释。相对于能随功率切换的有限候选集，原候选中最好固定方案的最坏差距是 <strong>'+
             f(first)+' dB</strong>。专门优化固定方案后是 <strong>'+f(gain)+' dB</strong>。差距越小越好。</p>')
        add('<p>每档若能重新选择相位和位置，任务会更宽松。固定方案和可切换方案的指标请分开解读。</p>')
    add('</section>')
    return ''.join(body)


def render(data):
    nav='<nav>'+''.join('<a href="#'+k+'">'+TITLES[k][0]+'</a>'for k in data)+'</nav></header>'
    total=sum(len(v['payload']['rows'])for v in data.values())
    return (HEAD+nav+''.join(report(k,d) for k,d in data.items())+
            f'<footer>共 {total} 行。生成这页前核对了原始数表和解的记录。小算例用于检查算法行为，完整论文图表另有各自的样本设置。</footer></body></html>\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('html',type=Path,help='new HTML file')
    a=p.parse_args()
    if not __debug__:
        p.error('enable Python assertions')
    result=render(check(a.folder.resolve()))
    with a.html.open('x',encoding='utf8',newline='')as f:
        f.write(result)
    print('Wrote',a.html)
