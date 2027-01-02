"""Compare the numerical release to live calculations and its reading copy."""
import argparse
import csv
import io
from math import isclose, isfinite
from pathlib import Path
from compare_versions import results, require

BASE=Path(__file__).resolve().parent
HEADER="""# 六篇论文的数值对照

[版本与方法](VERSIONS.zh.md) · [计算代码](compare_versions.py) · [核对表格](value_table.py) · [完整精度 CSV](values.csv) · [逐项问题](ISSUES.zh.md) · [图与数据](coverage/GALLERY.md)

**左右两列改了哪些条件？** 各节先列出实验设置，再对照 A 和 B。输入与筛选条件见[复算脚本](compare_versions.py)。A 和 B 可以是算法、控制策略、物理模型或不同的计算预算。A 不一定代表论文读数，B 也不一定更好。

- **差值**按 B 减 A 计算。线性信噪比没有单位。标 dB 的差值表示分贝变化。误差、残差或上界变小的含义与速率增大不同。
- **配对**列给出配对样本数，**标准误**来自同一输入下的配对差值。空白处没有提供相应的数值。各档设置、信号处理方案和相同几何下的六位用户不能当成独立样本。
- **精度**按未舍入的两端计算差值，再将三列各自保留七位有效数字。相减后的末位可能与表中差值不同，详见 CSV。数值很接近时还应检查可行性余量和跨语言复算误差。

在仓库根目录运行 `python -B replay/value_table.py` 可从数表重新计算比较项，核对 CSV 和本文。给出 `--output fresh-values` 则把新表另存到新目录。两条命令都只需要 Python 3.12 标准库。
"""
SECTIONS={
    'hotspot-satcom':("""卫星热点覆盖""", 8, """
[图 4b 的四项配对](origins/hotspot/qrcontrast/README.md)使用相同的 1,000 组信道。前两行对照相位候选的筛选条件，第三行另含数值尺度的差别。联合更新和交替优化的预算也不同。图 10 的 +3 dB 对照把[和速率策略与最低服务策略](origins/hotspot/fairness/README.md)放在一起，最差均值指先按用户求平均，再取六人中的最小值。
"""),
    'cooperative-satcom':("多星多 RIS",15,"""
图 4、5 的百分数取每种方法在 12 个门限下相对增益的中位数，基准增益为零。[精修](origins/coop/polish/README.md)只要优于原解就可以保留。超过起点上界的计数另需严格的差额。图 11 比较三星 M045 与单星 S088 的最低线性 SINR，指双方各自求解后相除。前后两条 MR 比值对应[平衡搜索](origins/coop/spherical/pool/matched/README.md)和[追加精修](origins/coop/spherical/pool/matched/finish/README.md)。这些是已找到的值，双方最优值之比另有[全相位区间](origins/coop/spherical/pool/finish/matching-bound/interval/README.md)。最后一行是按相对收益选出的单星案例。
"""),
    'two-timescale-ma':("双时间尺度可移动阵列",11,"""
图 11、12 采用 [p-6-30 的四组功率匹配方式](origins/ma/LOADING.md)。若左、右使用不同功率算法，移动带来的作用不能单独分离。图 7 中 [L0 和 Lstar](origins/ma/inverse/README.md)是统计下界，比较 Lstar 与实际速率时，还包含由取期望顺序带来的差。相同布局下的多起点和[共享孔径](origins/ma/inverse/aperture/README.md)分别报告。布局 51 是单个例子。
"""),
    'rotatable-isac':("可旋转阵列通感",17,"""
先看[设置 42](origins/isac-kkt/README.md)的同一组 100 个信道。前七行从前次筛选起，比较本档二阶调整、复用及[合并版](origins/isac-kkt/receiving/final/README.md)。同时报告速率和 NMSE，误差越小越好。可见性行是诊断次数。额外起点和多轴更新使用独立预算。最后六行是[桥径约定](origins/isac-kkt/bridge/README.md)的独立对照，用相同指令、只补偿相位、两边各自求解，分别检验三种问题。
"""),
    'mis-communications':("滑动超表面通信",8,"""
图 8 先固定[指定分组](origins/mis/communication-theory/FOUR_CELLS.md)，再允许自由分配。图 10 的 72 项行程对照中，一个计数相对于已求得的静止对照，另一个相对于静止上界。[固定相位与联合设计](origins/mis/travel/joint/interval/README.md)的数字统计严格超过对照上界的设置个数。最后一行只看 12 步预算的一个点。
"""),
    'mis-sensing':("滑动超表面感知",13,"""
先按各自信号标度比较[公共相移](origins/mis/sensing-theory/README.md)。图 4 用同一方法分别在稀网格、密网格和连续角域评价两个相位设计。表内 lower 和 upper 行各自相减，给出端点的变化。要估计连续目标的差值区间，须用 B 的下界减 A 的上界、B 的上界减 A 的下界，保守取 [−4.131881, −4.131026] dB，见[角域核对](origins/mis/peaks/mesh-contrast.csv)。全量精修的两行各用 6,000 个起点。图 16 六目标的三行是[全域上界收紧](origins/mis/illumination/ceiling/priced/README.md)，数值下降表示排除了更高的假想成绩。最后两行分别检验入射相位、滑动层公共相移。
""")
}


def stored(data):
    stream=io.StringIO()
    w=csv.DictWriter(stream,fieldnames=list(data[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(data)
    return stream.getvalue()


def fmt(x,signed=False):
    if x=='':
        return ''
    v=float(x)
    require(isfinite(v),'nonfinite')
    if v==0:
        return '0'
    return format(v,'+.7g' if signed else '.7g').replace('-','−')


def document(data):
    lines=[HEADER.strip()]
    require(list(dict.fromkeys(r['paper'] for r in data))==list(SECTIONS),'studies')
    for paper,(header,size,description) in SECTIONS.items():
        block=[r for r in data if r['paper']==paper]
        require(len(block)==size,header,len(block))
        lines.extend(['','## '+header,'',description.strip(),'',
                      '| 图 | 指标 | A → B | A | B | 差值 | 配对 | 标准误 |',
                      '|---|---|---|---:|---:|---:|---:|---:|'])
        for r in block:
            columns=[r['figure'],r['metric'],r['baseline']+' → '+r['comparison'],
                     fmt(r['old_value']),fmt(r['new_value']),fmt(r['difference'],True),
                     str(r['paired_n']),fmt(r['difference_se'])]
            require(not any('|' in s or '\n'in s for s in columns),'unsafe table cell')
            lines.append('| '+' | '.join(columns)+' |')
    return '\n'.join(lines)+'\n'


def verify(actual,encoded,guide):
    rows=list(csv.DictReader(io.StringIO(encoded)))
    require(len(rows)==len(actual) and list(rows[0])==list(actual[0]),'table shape')
    for j,(left,right) in enumerate(zip(actual,rows,strict=True),1):
        for key,want in left.items():
            x=right[key]
            if key in ('old_value','new_value','difference','difference_se') and want!='':
                require(isfinite(float(x)) and isclose(float(x),float(want),rel_tol=1.e-12,abs_tol=2.e-11),
                        'value mismatch',j,key,want,x)
            else:
                require(x==str(want),'comparison identity',j,key)
        require(float(right['new_value'])-float(right['old_value'])==float(right['difference']),
                'subtraction before rounding',j)
        n,se=right['paired_n'],right['difference_se']
        require((not n and not se) or (int(n)>1 and float(se)>=0),'paired uncertainty',j)
    require(document(rows)==guide,'reading copy')
    return len(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,help='write to a new directory outside replay/')
    args=parser.parse_args()
    records=list(results())
    if args.output:
        folder=args.output.resolve()
        if folder.is_relative_to(BASE) or folder.exists():
            parser.error('choose a new directory outside replay/')
        encoded=stored(records)
        guide=document(records)
        verify(records,encoded,guide)
        online='https://github.com/zhengziyuan/wireless-paper-reproductions/blob/main/replay/'
        guide=guide.replace('](',']('+online).replace(']('+online+'values.csv)','](values.csv)')
        folder.mkdir(parents=True)
        for name,s in [('values.csv',encoded),('NUMBERS.zh.md',guide)]:
            with (folder/name).open('xb') as stream:
                stream.write(s.encode('utf8'))
        print('Exported',len(records),'comparisons. Links to methods use the public main branch.')
    else:
        n=verify(records,(BASE/'values.csv').read_text('utf8'),(BASE/'NUMBERS.zh.md').read_text('utf8'))
        print(n,'paired and deterministic comparisons verified')


if __name__=='__main__':
    main()
