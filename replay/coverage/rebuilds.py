"""Connect each numbered simulation to a reoptimization or timing record.

Standard library only. This verifies the distributed evidence for the
calculations, not the external history of a study or an optimizer trajectory.
Use the linked reconstruction instructions to do the computations again.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from gallery import CN, SETS, ORDER, HOT, COOP, MA, ISAC, COMM, SENSE, links

HERE=Path(__file__).resolve().parent
ORIGINS=HERE.parent/'origins'
INDEX=HERE/'RECOMPUTED.zh.md'
FIRST={HOT:2,COOP:2,MA:3,ISAC:2,COMM:7,SENSE:2}


def check(ok,note):
    if not ok:
        raise ValueError(note)


def read(f):
    return json.loads(f.read_bytes())


def hash_of(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def load_table(f):
    with f.open(encoding='utf8',newline='') as stream:
        return list(csv.DictReader(stream))


def validate_files(base,hashes):
    for path,want in hashes.items():
        check(hash_of(base/path)==want,path)


def evaluate(p,n,root,guide,receipt,caption):
    picture,table=links(p,n)[:2]
    dest=root/SETS[p][0]
    for path in (picture,table,guide,receipt):
        check((dest/path).is_file(),(p,n,path))
    return (p,n,picture,table,guide,receipt,caption)


def hotspot(root):
    home=root/'hotspot'
    part='replicate/independent/'
    d=home/part
    t=read(d/'summary.json')
    out=t['outcome']
    setup=t['generated']
    check(setup['complete_budget'] and setup['instantaneous_settings']==35 and
          setup['draws']==setup['evaluation']==1000 and setup['starts']==50,'hotspot budget')
    check(out['checked_stages']==62 and out['matched']==86 and out['timed']==2
          and not out['changed'] and out['exact_except_clocks'],'hotspot products')
    validate_files(d,t['evidence'])
    comp={r['item']:r for r in load_table(d/'comparison.csv')}
    for n in range(2,11):
        timed=n==3
        for x in links(HOT,n)[:2]:
            r=comp[x]
            chart=home/x
            if n==10 and x=='figures/fig10.svg':
                # The compared runs used the first label. Validate the amendment separately.
                from runpy import run_path
                audit=run_path(str(home/'captions.py'))
                audit['check_caption'](x,chart.read_bytes(),home)
                chart=home/'caption-history/fig10.svg'
                check(hash_of(chart)=='ccc7832f776e799a6f70276c5ad02d8d46f9609b66ab4e069547f534f1cbd5b8',x)
            check(hash_of(chart)==r['archived_sha256'] and
                  r['status']==('timed' if timed else 'same') and
                  (r['archived_sha256']==r['recomputed_sha256'])!=timed,x)
            if timed:
                check(hash_of(d/Path(x).name)==r['recomputed_sha256'],x)
        note=('重新计时，保留两次实测' if timed else
              '分布选一次，另评 1,000 个信道' if n==10 else '逐信道重新求解')
        yield evaluate(HOT,n,root,part+'README.md',part+'comparison.csv',note)


def cooperative(root):
    d=root/'coop'
    part='spherical/regenerate/'
    t=read(d/part/'summary.json')
    check(t['compared']==len(t['hashes'])==98 and t['plots']==51 and not t['differences']
          and t['plotted_rows']==sum(t['rows'].values())==6208,'satellite comparisons')
    validate_files(d,t['hashes'])
    prior=read(d/part/'summary-ap.json')
    check(prior['compared']==len(prior['hashes'])==80 and not prior['differences']
          and prior['hashes'].items()<=t['hashes'].items(),'earlier AP checks retained')
    stages=t['stages']
    check(len(stages)==23 and stages.keys()==t['stage_sources'].keys()==t['versions'].keys(),
          'full calculation stages')
    check(stages['ap']['integer']['rows']==96 and stages['prices']['commands']==49260
          and stages['prices']['price_comparisons']==329736,'AP study and repeated pricing')
    mr=stages['mr-ratios']
    check((mr['roles'],mr['pairs'],mr['inequalities'],mr['multi_wins'],mr['skipped'])
          ==(120,96,29952,60,0) and mr['highest_floor']['ratio_lower']=='19.4531568872'
          and mr['largest_ratio']['ratio_upper']=='22.1256550676','matched beam ratios')
    validate_files(d,t['ratio_sources'])
    for n in range(2,13):
        for name in links(COOP,n)[:2]:
            check(name in t['hashes'],(name,'phase study'))
        yield evaluate(COOP,n,root,part+'README.md',part+'summary.json',
                       '几何生成信道，再求功率与相位')
    z=read(d/'clock9/clocks.json')['batches']
    calls=groups=0
    for experiment in z.values():
        for row in experiment['layouts']:
            settings=row['settings']
            check(settings['leo_db']==10 and settings['ground_db']==9,'Figure 13 factors')
            for method in row['methods'].values():
                for g in method['groups']:
                    check(g['calls']>0 and g['wall_s']>0 and g['cpu_s']>0,'timing')
                    calls+=g['calls']
                    groups+=1
    check(groups==360 and calls==92391,'timing coverage')
    yield evaluate(COOP,13,root,'clock9/README.md','clock9/clocks.json',
                   '10/9 dB，逐组实测墙钟与 CPU 时间')


def antennas(root):
    home=root/'ma'
    part='regeneration/'
    t=read(home/part/'verification.json')
    z=t['validation']
    check(z['stages']==19 and z['layouts_per_setting']==50 and z['grids']==26,'antenna budget')
    validate_files(home/'inputs',t['inputs']['inputs'])
    validate_files(root.parent,z['source_sha256'])
    nums=0
    used=set()
    for n in range(3,21):
        pic,tab=links(MA,n)[:2]
        used.add(pic)
        report=t['tables'][tab]
        nums+=report['numeric']
        check(t['charts'][pic]['exact_bytes'] and report['max_abs']<2e-14 and
              report['exact_bytes']==(n!=17),tab)
        note=('重算，表格末位有差异' if n==17 else
              '穷举网格，另用新样本评分' if n>=19 else '慢几何选位，配对衰落评分')
        yield evaluate(MA,n,root,part+'GUIDE.zh.md',part+'verification.json',note)
    check(len(used)==9 and nums==55756,'main array panels')


def rotating(root):
    d=root/'isac-kkt'
    part='regeneration/independent/'
    t=read(d/part/'validation.json')
    results=t['results']
    # A title correction was applied after the solver run. Match the exact
    # program used in the run by reversing only that registered change.
    for path,want in t['model'].items():
        b=(root/path).read_bytes()
        if path=='isac/revised.py':
            b=b.replace(b'Absolute limit per Euler angle (degrees)',
                        b'Maximum angle from the reference pose (degrees)')
        check(hashlib.sha256(b).hexdigest()==want,path)
    z=results['compare']
    check(len(t['steps'])==32 and results['final']['physical_selections']==39000
          and z['compared']==4088140 and z['plots']==39 and z['changed']==z['different_plots']==0,
          'rotating arrays')
    merged=read(d/'regeneration/combined/validation.json')
    m=merged['plots']
    check(m['points']==706 and m['checked_cells']==4236 and m['max_physical_delta']<=1.15e-13,
          'combined arrays')
    check(merged['decisions']['draws']==39000,'merged population')
    for n in range(2,18):
        yield evaluate(ISAC,n,root,part+'README.md',part+'validation.json',
                       '从信道联合求解，按同一状态评三项指标')


def communication(root):
    d=root/'mis'
    t=read(d/'regenerate/link-checks.json')
    check(t['layouts_per_solver']==859 and t['starts_per_layout']==6000 and
          len(t['comparisons'])==15 and all(a['identical']for a in t['comparisons'].values()),
          'independent solvers')
    validate_files(d/'figures',t['identical_bytes'])
    for n in range(7,12):
        for path in links(COMM,n)[:2]:
            check(Path(path).name in t['identical_bytes'],path)
        yield evaluate(COMM,n,root,'regenerate/README.md','regenerate/link-checks.json',
                       '两种语言分别搜索，逐项对照各自记录')


def sensing(root):
    d=root/'mis'
    old='regenerate/'
    steps=old+'independent-echo/'
    t=read(d/steps/'summary.json')
    check(t['fresh']['uniform_vectors']==12000 and t['matched_plots']==23 and
          t['matching_blocks']['curvature']==187,'nine targets')
    hashes={}
    for line in load_table(d/steps/'plots.csv'):
        check(line['new_sha256']==line['reference_sha256'],line['file'])
        hashes[line['file']]=line['reference_sha256']
    validate_files(d/'figures',hashes)
    z=read(d/old/'scope.json')
    check(z['comparison']['start']['fresh_verified'] and
          z['comparison']['start']['strict_history_matches'],'sector')
    for k,v in z['chart_bytes'].items():
        check((d/'figures'/k).stat().st_size==v,k)
    for n in range(2,7):
        if n==4:
            note='指定第 851 个初值，重算连续角域'
            path=old+'SECTOR.md'
            rec=old+'scope.json'
        else:
            note='同一批初相，两种增益分别重算'
            path=steps+'README.md'
            rec=steps+'summary.json'
        for name in links(SENSE,n)[:2]:
            check(Path(name).name in (hashes if n!=4 else z['chart_bytes']),name)
        yield evaluate(SENSE,n,root,path,rec,note)
    a=read(d/old/'sweep-checks.json')
    check(sum(g['records']for g in a['groups'].values())==644,'dual sweep')
    validate_files(d,a['matched_products'])
    for n in range(7,15):
        for name in links(SENSE,n)[:2]:
            check(name in a['matched_products'],name)
        yield evaluate(SENSE,n,root,old+'README.md',old+'sweep-checks.json',
                       '按设置复算两个增益，合并同几何的功率点')
    inc='illumination/'
    q=read(d/inc/'regeneration.json')
    check(q['run']['external_study_files']==0 and q['run']['result_files']==155 and
          q['n']==154 and len(q['paired_products'])==12,'two legs')
    validate_files(d,q['solver'])
    check(q['run']['solver_files']==len(q['solver'])==16,'solver count')
    digest=hashlib.sha256(json.dumps(q['solver'],sort_keys=True,separators=(',',':')).encode()).hexdigest()
    check(digest==q['run']['solver_sha256'],'source aggregate')
    validate_files(d/inc,q['paired_products'])
    for n in (15,16):
        for path in links(SENSE,n)[:2]:
            check(Path(path).name in q['paired_products'],path)
        yield evaluate(SENSE,n,root,inc+'README.md',inc+'regeneration.json',
                       '两段距离、量化搜索和两层滑动，求解后再配对')


def records(root=ORIGINS):
    data=[]
    for section in (hotspot,cooperative,antennas,rotating,communication,sensing):
        data.extend(section(root))
    expected=[(p,n)for p in ORDER for n in range(FIRST[p],FIRST[p]+len(CN[p]))]
    check(len(expected)==75 and [r[:2]for r in data]==expected,'all 75 figure numbers')
    return data


INTRO="""# 75 个图号是怎样重新算出来的

[看图及数据](GALLERY.md) · [复算命令](../RUN.md) · [版本差别](../VERSIONS.zh.md) · [逐项问题](../ISSUES.zh.md) · [代码](rebuilds.py)

每行提供主图、数表、从输入求解的操作说明和本次计算记录。多个图号可能在同一张图里。表里只按图号计数。这里对照的两端是**仓库中的数值实验和从头重算的实验**。历史论文图、作者留存的图像或描线坐标均未用于确定新曲线的纵坐标。原文图上的读数在其他表里单独比较。

**自己检查多星图 11。** 在本地仓库根目录运行下列命令。第一条在六份记录之间核对图号、可用的文件摘要和检查结果，再列出该图的计算入口。它不重新优化。第二条从几何开始求解图 4 的一个六用户设置。图 11 还要比较不同星座。要算完图 11，请跟随[完整求解流程](../origins/coop/spherical/regenerate/README.md)，保留每个阶段的结果，最后才用发行表核对。单独运行 [redraw.py](../redraw.py) 则只重建图表。

~~~sh
python -B replay/coverage/rebuilds.py --paper cooperative-satcom --figure 11
python -B replay/solve_one.py cooperative-satcom
~~~

## 核对时容易混淆的几处

- **热点。** 35 个瞬时设置每组 1,000 次信道。图 10 先按统计信道检验准入。对可行的设置，每种方法从 50 个起点选择，再用 1,000 个样本复评。62 个计算阶段中，86 项非计时对照一致。其中图 10 按[修订前的文字](../origins/hotspot/caption-history/README.md)核对，另验新旧坐标相同。图 3 的[新计时](../origins/hotspot/replicate/independent/fig03.svg)保留在旁边。
- **多星。** 图 2–12 的主线和逐单元距离版都从几何计算。候选共享、匹配波束的符号精修和[架构上下界](../origins/coop/spherical/pool/finish/matching-bound/interval/README.md)另计。图 13 的 360 组计时包括 92,391 次调用，取图注的 10/9 dB。测试机速度不作为别处的参考答案。
- **可移动天线。** 只提供三份数值输入，50 个慢布局各有 10 次配对散射。主图 18 个图号共用 9 张图，55,756 个数值中，图 17 表的最大差小于 $1.43\\times10^{-14}$，9 张图完全一致。另有独立的顺序实验。图 19、20 穷举的是给定的网格和统计目标，另用新样本评分。
- **可旋转阵列。** 第一阶段从给定信道重算，4,088,140 个数值与 39 幅图一致。后续[合并版](../origins/isac-kkt/regeneration/combined/GUIDE.zh.md)从新求出的状态继续，按 39,000 个终态独立复评 706 个图点的均值和标准误。早期绘图源码有一处角度轴文字改动，核对历史摘要时只恢复该标签。
- **滑动通信。** 每种语言各对 859 个布局独立求解，每个布局 6,000 个起点。两者分别和各自的记录比。图 7 的阵轴对照使 5 个图号共有 6 对图表。
- **滑动感知。** 图 2、3、5、6 按 188 块扩展两套增益的全部起点。一个块的分贝换算有一个浮点间隔的差别。图 4 从指定的第 851 个起点复算，不重选起点。图 7–16 的[程序约定](../origins/mis/regenerate/sweep-checks.json)单列，644 条记录中，MATLAB 的 32 行需恢复单元素维度，15 项曲率得分只差分贝换算。24 个结果文件一致。图 15、16 还从几何单独求解两段传播模型，再接入旧程序对照。

**结论范围。** 文件一致只描述指定环境和规定输入下的复现。换硬件、数学库、随机样本或预算时，应比较约束、逐样本成绩和统计波动。[图形坐标核对](proof_geometry.py)独立检查图与数表的对应关系。[完整证据](README.md)区分可行性、局部停止、双语言和发表图读数。
"""


def document(data):
    lines=[INTRO.rstrip()]
    for p in ORDER:
        area,title=SETS[p][:2]
        lines.extend(['','## '+title,'',
                      '| 图 | 数表 | 从什么算起 | 计算记录 |',
                      '|---|---|---|---|'])
        for key,n,pic,table,guide,rec,note in data:
            if key==p:
                base='../origins/'+area+'/'
                lines.append(f'| [{n}　{CN[p][n-FIRST[p]]}]({base}{pic}) | [数据]({base}{table}) | [{note}]({base}{guide}) | [核对]({base}{rec}) |')
    return '\n'.join(lines)+'\n'


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--paper',choices=ORDER)
    cli.add_argument('--figure',type=int)
    args=cli.parse_args()
    if args.figure is not None and not args.paper:
        cli.error('--figure requires --paper')
    data=records()
    check(document(data)==INDEX.read_text(encoding='utf8'),'recomputation index')
    print('Checked records and links for',len(data),'simulation figure numbers.')
    if args.paper:
        selected=[r for r in data if r[0]==args.paper and args.figure in (None,r[1])]
        if not selected:
            cli.error('figure outside this study')
        for p,n,*paths,_ in selected:
            print(p,n)
            for k,file in zip(('chart','data','rerun','record'),paths):
                print(' ',k,'replay/origins/'+SETS[p][0]+'/'+file)


if __name__=='__main__':
    main()
