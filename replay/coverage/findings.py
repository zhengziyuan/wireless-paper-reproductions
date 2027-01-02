"""Check the public issue register, or print selected findings."""
from collections import Counter
from pathlib import Path
import argparse
import csv
import io
import re
from gallery import ORDER,SETS
from scope import need

HERE=Path(__file__).resolve().parent
INDEX=HERE.parent/'ISSUES.zh.md'
TYPES=('原程序错误','算法与停止条件','参数或版本','复现核查与勘误','改进与扩展','解释限制','公式与推导')
COLUMNS=('id','paper','category','scope','title','observation','action','check','evidence','related_plot','plot_caption','related_tables')
IDS=dict(zip(ORDER,'HCMRLS',strict=True))


def parse(s,root=HERE.parent):
    data=csv.DictReader(io.StringIO(s))
    need(tuple(data.fieldnames)==COLUMNS,'register schema')
    rows=list(data)
    counter=Counter()
    for v in rows:
        need(set(v)==set(COLUMNS) and all(v[j] and v[j]==v[j].strip() and
             not any(t in v[j] for t in ('\n','\r','|')) for j in COLUMNS),'incomplete register row')
        code=v['paper']
        need(code in ORDER and v['category'] in TYPES,'unknown category')
        counter[code]+=1
        need(v['id']==f'{IDS[code]}-{counter[code]:02d}','finding ID')
        f=v['evidence']
        need(re.fullmatch(r'origins/[a-zA-Z0-9._/-]+',f) and '..' not in f and (root/f).is_file(),f)
        g=v['related_plot']
        if g=='none':
            need(v['scope']=='实测部分'and v['related_tables']==v['plot_caption']=='none','missing related simulation')
        else:
            need(re.fullmatch(r'origins/[a-zA-Z0-9._/-]+[.]svg',g) and '..'not in g and (root/g).is_file(),g)
            family=g.split('/')[1]
            need(family==SETS[code][0] or (IDS[code]=='R' and family=='isac-polish'),g)
            need(v['plot_caption']!='none'and v['related_tables']!='none','chart metadata')
            for t in v['related_tables'].split():
                need(t.startswith('origins/'+family+'/') and re.fullmatch(r'[a-zA-Z0-9._/-]+',t) and
                     '..'not in t and (root/t).exists(),t)
            if family=='mis':
                comm=g.startswith(('origins/mis/travel/','origins/mis/figures/comm-'))
                need(comm==(IDS[code]=='L'),g)
    need(set(counter)==set(ORDER),'all papers')
    return rows


def interactive(rows):
    from finding_cards import page
    return page(rows,{k:SETS[k][1] for k in ORDER},TYPES)


def render(rows):
    total=Counter(r['category'] for r in rows)
    lines=['# 逐项核对原程序、仿真设置与复现修正','',
        '[算法和主要结果](CORRECTIONS.zh.md) · [各图及数值表](coverage/GALLERY.md) · [下载 CSV](coverage/findings.csv) · [公式与推导](THEORY.zh.md) · [复算命令](RUN.md)','',
        f"共 {len(rows)} 项。其中 **{total[TYPES[0]]} 项原程序错误** 能定位到具体分支。"
        f"另有 **{total[TYPES[3]]} 项复现核查与勘误**，记录重建、移植和重跑时发现的差异与验证结果。"
        f"两类分开统计。公式与推导中的 {total[TYPES[6]]} 项包括记号约定、适用条件和可用反例核实的勘误。其余条目说明参数选择、算法局限、验证边界与新增方案。"
        "表内图号说明相关范围，现有记录未必足以确认该分支当年用于哪些图。",'',
        '在本地打开 [交互清单](coverage/changes.html) 可按论文、类别和图号筛选并查看相关仿真与数表。在地址末尾加 `#C-01` 可打开多星的第一项。','',
        '从仓库根目录运行 `python -B replay/coverage/findings.py --search 保护` 可搜索问题、修正与核查结果。'
        '加 `--category 原程序错误` 只列原实现问题。各标题链接到证据或计算程序。另附的仿真图供理解现象，具体数值和依据请以对应条目为准。','',
        '| 研究 | '+' | '.join(TYPES)+' | 合计 |','|---|'+'---:|'*(len(TYPES)+1)]
    for code in ORDER:
        z=Counter(v['category']for v in rows if v['paper']==code)
        name=SETS[code][1]
        anchor=name.lower().replace(' ','-')
        lines.append(f'| [{name}](#{anchor}) | '+' | '.join(str(z[t])for t in TYPES)+f' | {sum(z.values())} |')
    lines.extend(['| 六篇合计 | '+' | '.join(str(total[t])for t in TYPES)+f' | {len(rows)} |',''])
    for code in ORDER:
        lines.extend(['## '+SETS[code][1],''])
        for cat in TYPES:
            part=[r for r in rows if r['paper']==code and r['category']==cat]
            if not part:continue
            lines.extend(['### '+cat,'',
                 '| 编号与相关范围 | 发现 | 处理方式 | 核查结果与限制 |','|---|---|---|---|'])
            for v in part:
                plot='' if v['related_plot']=='none' else ' · [相关图]('+v['related_plot']+')'
                lines.append('| {id} · {scope}{plot} | **[{title}]({evidence})**。{observation} | {action} | {check} |'.format(plot=plot,**v))
            lines.append('')
    return '\n'.join(lines).rstrip()+'\n'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--paper',choices=ORDER)
    p.add_argument('--category',choices=TYPES)
    p.add_argument('--search')
    a=p.parse_args()
    rows=parse((HERE/'findings.csv').read_text(encoding='utf8'))
    need(render(rows)==INDEX.read_text(encoding='utf8'),'issue register and readable version disagree')
    need(interactive(rows).encode('utf8')==(HERE/'changes.html').read_bytes(),'interactive issue register')
    if not(a.paper or a.category or a.search):
        print(len(rows),'findings with local references')
        return
    n=0
    for r in rows:
        if a.paper and r['paper']!=a.paper:continue
        if a.category and r['category']!=a.category:continue
        if a.search and a.search.casefold() not in ' '.join(r.values()).casefold():continue
        print('{id}  {paper}  {category}  {scope}\n{title}\n{observation}\n{action}\n{check}\nreplay/{evidence}\n'.format(**r))
        if r['related_plot']!='none':
            print('replay/'+r['related_plot'])
        n+=1
    print(n,'matches')


if __name__=='__main__':
    main()
