"""Assemble one direct plot and numerical-data link per numbered simulation.

Paths refer to the release tree. Diagram panels with identical inputs use a
common file. No curve is computed from a digitized ordinate in this index.
"""
from pathlib import Path
import json
from labels import COMM,SENSE,MA,ISAC,COOP,HOT,title as source_title
from scope import need

def title(p,kind,n):
    """Describe the released curve. Keep the earlier control catalogue separate."""
    if p==SENSE and kind=='figure' and n in (11,12):
        span='8–10' if n==11 else '5–7'
        return f'First-layer width, optimized (second-layer side {span})'
    return source_title(p,kind,n)

HERE=Path(__file__).resolve().parent
ORDER=(HOT,COOP,MA,ISAC,COMM,SENSE)
SETS={
    HOT:('hotspot','卫星热点覆盖','Satellite hotspot coverage','README.md',
         '主图采用 100 W 与 10 米半径热点的重建模型。图 3 的计时对应本次机器。图 10 下表保留 +3 dB 和统一门限。请先看[表 I 的 LoS 参数（−3 dB、地面 20 dB）与三版对照](../../fig10/README.md)。'),
    COOP:('coop','多星多 RIS','Cooperative satellite links','propagation/REPORT.zh.md',
         '统一直达和反射路径的相位，RIS 到用户的末段采用球面波。图 4、5 使用已确认的六用户，其他图保留该布局作为重建假设。图 13 采用图注的 10/9 dB，另保留 10/10 dB 对照。'),
    MA:('ma','可移动天线','Two-timescale placement','GUIDE.zh.md',
        '图 19、20 按统计目标穷举全部合法网格集合，再用原十次与新千次衰落分别计算速率。另列按有限样本选择阵元顺序的效果。'),
    ISAC:('isac-kkt','可旋转阵列通感','Rotatable-array ISAC','README.md',
          '图号打开第一次联合选择。合并方案还做了转入后再优化、八轮交换和角域复核。三项指标始终来自同一组波束、反射相位和机械转角。'),
    COMM:('mis','滑动超表面通信','Sliding aperture for communications','LINKS.md',
          '图中使用线性信噪比。比较两种角度约定时，同时转置两层阵面与可移动位置。'),
    SENSE:('mis','滑动超表面感知','Sliding aperture for sensing','ECHO.md',
           '图 15、16 先看两段距离展开的结果，再看原程序入射对照。图 2、3 先展示原程序链路系数，再并列单脉冲重复间隔假设。每套系数单独优化。图 4 同时保护九个目标的照射功率。图 11、12 每种系数各有 18 个数值优化点，含等尺寸点。早期闭式对照在等尺寸处无定义。未用仿真代替实测。')
}
CN={
    HOT:['交替优化的迭代轨迹','运行时间','用户数与和速率','和速率的分布','各用户平均速率','各用户速率分布',
         '莱斯因子','每个子表面的阵元数','统计信道与和速率'],
    COOP:['发射功率，20 dB','发射功率，0 dB','干扰门限，20 dB','干扰门限，0 dB','反射单元数，20 dB',
          '反射单元数，0 dB','地面链路，0 dB','地面链路，10 dB','地面链路，20 dB','单星与协作的信干噪比',
          '单星与协作的速率','墙钟与 CPU 时间，10/9 dB'],
    MA:['MRT 收敛','ZF 收敛','功率，强视距','功率，中等视距','莱斯因子，六天线','莱斯因子，四天线',
        '移动范围，六天线','移动范围，四天线','用户数，强视距','用户数，中等视距','空间相关，八天线 MRT',
        '空间相关，八天线 ZF','空间相关，六天线 MRT','空间相关，六天线 ZF','用户位置误差','阵元定位误差',
        '网格搜索，四天线','网格搜索，六天线'],
    ISAC:[f'{x}，{y}'for x in ('效用','速率','方向图误差')for y in ('b = 0','b = 2')]+
         [f'{x}与{y}'for x in ('基站天线数','用户数','旋转范围')for y in ('效用','速率','方向图误差')]+['速率与方向图误差'],
    COMM:['双单元方向图','四单元方向图','矩形阵面热图','两层单元的分配','用户数与最差信噪比'],
    SENSE:['闭式方向图','优化方向图','峰值旁瓣比','迭代与信干噪比','公平约束违反量','功率与优化结果',
           '功率与闭式解','固定位置数下的阵面尺寸','固定位置数下的闭式解','第一层宽度，数值优化，第二层边长 8–10','第一层宽度，数值优化，第二层边长 5–7',
           '目标数与优化结果','目标数与闭式解','按两段距离展开入射与出射的功率扫描','按两段距离展开入射与出射的目标数扫描']
}


def links(p,n):
    """Return literal relative paths. Every primary link must also be in the ledger."""
    if p==HOT:
        a=[f'figures/fig{n:02d}.svg',f'figures/fig{n:02d}.csv']
        if n==10:a+=['precision/fig10.csv','precision/protection-bounds.svg','precision/README.md','figures/statistical-pairs.csv','focused.svg','focused.csv','CASE13.md',
                  'frame-rates.svg','frame-rates.csv','reliable.svg','reliable.csv','network.svg','network.csv','statistical.csv']
        if n==10:a+=['risk-target/'+key for key in ('sensitivity.svg','frames.csv','resolution.csv','README.md')]
        if n in (4,8,9):a+=['figures/instant-pairs.csv']
        if n==2:a+=['qrcontrast/selector.svg','qrcontrast/trajectory.csv','qrcontrast/paired.csv','qrcontrast/gates.svg','rounding/selector.svg']
        if n==4:a+=['qrcontrast/portfolio.svg','qrcontrast/portfolio.csv','branches/README.md','ceilings/overview.svg','ceilings/sensitivity.svg']
        if n==2:a+=['qrcontrast/README.md','continuation/budget.svg','continuation/means.csv']
        if n in (5,6,7):a+=['minimum/rates.svg','minimum/rates.csv']
        if n==9:a+=['apertures/aperture.svg','apertures/rates.csv']
        if n==10:a+=['orthogonal/gains.svg','orthogonal/rates.csv','balanced.csv','fairness/balance.svg','fairness/users.csv','fairness/summary.csv','fairness/README.md',
                   'fairness/switches/cost.svg','fairness/switches/configs.csv','fairness/switches/costs.csv','fairness/switches/intervals.csv','fairness/switches/README.md',
                   'theory/bounds/bounds.csv','theory/README.md',
                     'pitch/pitch.svg','pitch/pitch.csv','pitch/rates.csv','pitch/intervals.csv','pitch/screen.csv','pitch/README.md','identifiers.md','receiver-map.csv',
                     'pitch/static/fixed.svg','pitch/static/curve.csv','pitch/static/thresholds.csv','pitch/static/ends.csv','pitch/static/README.md']
        return a
    if p==COOP:
        h='propagation/'
        a=[h+f'figure-{n:02d}.svg',h+('clock-summary.csv'if n==13 else 'curves.csv'),
           f'updated/figure-{n:02d}.svg','updated/clock-summary.csv'if n==13 else 'updated/curves.csv']
        if n in (2,3,4,5):a+=[h+f'adjacent-{n:02d}.svg',h+f'retained-{n:02d}.svg',h+'adjacent.csv',
                  'updated/continuation.csv',f'continuation/figure-{n:02d}.svg']
        if n<=12:a+=[f'spherical/figure-{n:02d}.svg','spherical/paired.csv','spherical/README.md',f'spherical/pool/figure-{n:02d}.svg','spherical/pool/curves.csv','spherical/pool/README.md']
        if n<=12:a+=['spherical/pool/finish/'+k for k in [f'figure-{n:02d}.svg','curves.csv','README.md']]
        if n<=12:a+=['spherical/regenerate/README.md','spherical/regenerate/summary.json']
        if n in (11,12):a+=['spherical/pool/matched/'+k for k in [f'figure-{n:02d}.svg','comparisons.csv','README.md','effort.csv',f'finish/figure-{n:02d}.svg','finish/curves.csv','finish/README.md']]
        if n==11:a+=['spherical/pool/finish/global/'+k for k in ['price-ratio.svg','pairs.csv','README.md','interval/separation.csv','interval/README.md']]
        if n==11:a+=['spherical/pool/finish/matching-bound/'+k for k in ['architecture-bounds.svg','refined.csv','sign-gains.svg','signs.csv','README.md','interval/ratios.csv','interval/README.md']]
        if n in (11,12):a+=['spherical/pool/finish/matching-bound/continuation/'+k for k in ['stops.svg','starts.csv','cases.csv','README.md']]
        if n==4:a+=[h+'transfer.svg',h+'transfer.csv',h+'impact.svg']
        if n in (4,5):
            a+=[f'polish-figures/figure-{n:02d}.svg',f'polish-figures/figure-{n:02d}.csv',
                'polish-figures/README.md','polish/results.csv','polish/paths.csv','polish/README.md']
        if n in (4,5):
            a+=['mount/README.md','mount/thresholds.svg','mount/rates.svg','mount/rates-tilted.csv','mount/stage-repairs.csv','mount/stage-changes.csv','elevated/README.md']
        if n in (11,12):
            a+=['mount/README.md','mount/near.svg','mount/far.svg','mount/stronger-single.csv','mount/cooperation.csv','elevated/README.md']
        if n==13:
            a=['clock9/figure-13.svg','clock9/clock-summary.csv','clock9/clock-pairs.csv',
               'clock9/three-starts.svg','clock9/README.md',*a,h+'three-starts.svg',h+'clock-pairs.csv']
        return a
    if p==MA:
        if n in (19,20):
            return [f'fullgrid/fig{n}.svg',f'fullgrid/fig{n}.csv','fullgrid/ordering.svg',
                    'fullgrid/ordering.csv','fullgrid/GUIDE.zh.md','restart/restart.svg','restart/gains.csv',
                    'restart/ranking.svg','restart/transfer.svg','restart/GUIDE.zh.md','plots/grid.svg',f'curves/fig{n}.csv']
        name=('convergence','power','factor','area','users','spatial','spatial','position','grid')[(n-3)//2]
        a=[f'plots/{name}.svg',f'curves/fig{n:02d}.csv']
        if n in (5,6,7,8,11,12):
            img='users.svg' if n>=11 else 'power.svg'
            a+=['controls/'+img,'controls/contrasts.csv','robust/'+img,'robust/paired.csv']
            if n in (7,8):a+=['robust/factor.svg','robust/crossover/contrasts.csv','robust/crossover/README.md']
            if n==7:
                a+=['inverse/'+k for k in ['README.md','DERIVATION.zh.md','bounds.svg','sampling.svg','starts.svg','choices.svg','summary.csv',
                      'MULTISTART.zh.md','ORTHOGONAL.zh.md','nested.svg','ceilings.svg','matched.svg','multistart.csv','aperture/README.md','aperture/DERIVATION.zh.md','aperture/selection.svg','aperture/gap.svg','aperture/means.csv']]
            if n in (11,12):a.append('LOADING.md')
        return a
    if p==ISAC:
        a=[f'charts/joint-{n:02d}.svg','coordinates.csv','settings.csv','extension/figure_comparison.csv']
        a+=[f'receiving/charts/received-{n:02d}.svg','receiving/coordinates.csv',
            f'receiving/rounds/charts/rounds-{n:02d}.svg','receiving/rounds/coordinates.csv',f'receiving/final/charts/final-{n:02d}.svg','receiving/final/coordinates.csv']
        if n in (11,13):a+=['extension/progress.svg','extension/README.md']
        if n in (2,3,4,5,6,7):
            a+=['bridge/'+f for f in ['effects.svg','paired.csv','visibility.svg','activity.csv','README.md']]
            a+=['bridge/continuation/'+f for f in ['gains.svg','gains.csv','budget.csv','README.md']]
        if n in (2,4,6,8,9,10):
            a+=['receiving/active/'+f for f in ['effects.svg','comparison.csv','README.md']]
            a+=['receiving/corners/independent/'+f for f in ['seven.csv','README.md']]
        if n in (2,4,6,8,9,10,14,15,16):
            a+=['receiving/coupled/'+f for f in [f'charts/paired-{n:02d}.svg','coordinates.csv','small/coordinates.csv','README.md']]
        if n in (3,5,7,17):
            a+=['service/service.svg','service/service.csv','service/nested.csv','service/margin.svg','service/margin.csv','service/README.md','sector/windows.svg','sector/policies.csv','sector/protected.svg','sector/protected.csv','sector/widths.csv','sector/certificates/bounds.csv','sector/README.md']
        if n in (2,3,4,5,6,7,14,15,16):a+=['commands/ticks.svg','commands/resolution.csv']
        return a
    stem='comm' if p==COMM else 'echo'
    a=[f'figures/{stem}-{n:02d}.svg',f'figures/{stem}-{n:02d}.csv']
    if p==SENSE and n in (2,3):
        a=[f'figures/echo-{n:02d}-recovered.svg',a[1],a[0]]
    if p==COMM and n==7:a+=['figures/comm-07-axis.svg','figures/comm-07-axis.csv']
    if p==SENSE and n in (2,3,4):
        if n!=4:a.append(f'figures/echo-{n:02d}-gain-recovered.svg')
        a.extend([f'figures/echo-{n:02d}-gain.svg',f'figures/echo-{n:02d}-gain.csv'])
    if p==SENSE and n in (5,6):
        for part in ('replayed','linear'):
            a.extend(f'figures/echo-{n:02d}-{part}.'+ext for ext in ('svg','csv'))
    if p==SENSE and n in (8,10,14):a+=['geometry-fields/settings.csv','geometry-fields/targets.csv','geometry-fields/README.md']
    if p==SENSE and n==2:a+=['sensing-theory/offset-profile.svg','sensing-theory/phase-offset.csv','sensing-theory/offset-profile.csv','sensing-theory/README.md']
    if p==COMM and n==8:a+=['communication-theory/FOUR_CELLS.md','communication-theory/four_cells.json']
    if p==SENSE and n==3:a+=['figures/echo-03-screen.svg','figures/echo-03-screen-recovered.svg','figures/echo-03-screen.csv']
    if p==SENSE and n in (3,5,6):a+=['allstarts/distribution.svg','allstarts/distribution.csv','allstarts/README.md']
    if p==SENSE and n==4:a+=['figures/echo-04-nofloor.svg','figures/echo-04-nofloor.csv','peaks/targets.csv',
                              'peaks/tradeoff.svg','peaks/echo-change.svg','peaks/mesh-change.svg','peaks/mesh-contrast.csv']
    if p==SENSE and n in (15,16):
        a=[f'illumination/physical-{n}.svg','illumination/comparison.csv',*a]
        a+=['illumination/'+f for f in ['improvements.svg','margins.svg','phase.svg','spread.svg',
           'effect.csv','distances.csv','plane-controls.csv','plane-mis.csv','sphere-controls.csv',
           'DERIVATION.zh.md','README.md','ceiling/ceilings.csv','ceiling/opposite.csv','ceiling/README.md']]
        a+=['illumination/ceiling/comparison/'+f for f in ['hardware.svg','winners.csv','README.md']]
        if n==16:a+=['illumination/ceiling/'+f for f in ['comparison/guarantee.svg','priced/attained.csv','priced/README.md']]
    if p==SENSE and n>=7:a.append('power-summary.csv')
    if p==COMM and n>=9:
        a+=['travel/cost.svg','travel/travel.csv','travel/README.md']
        a+=['travel/joint/interval/'+k for k in ['separation.svg','summary.csv','travel-counts.csv','README.md']]
        if n==11:a+=['travel/joint/interval/'+k for k in ['two-travel.svg','two-travel.csv','two-directions.csv','DERIVATION.zh.md']]
        a+=['travel/joint/'+k for k in [f'visit-{n:02d}.svg','points.csv','distance.svg','distances.csv','README.md']]
    return a


def generate(here=HERE,records=None):
    root=here.parent
    if records is None:records=json.loads((here/'ledger.json').read_bytes())
    rows={(v['paper'],v['number']):v for v in records if v['kind']=='figure' and v['language']=='python'}
    need(len(rows)==75 and sum(map(len,CN.values()))==75,'scope')
    parts=['# 六篇论文的仿真图 · Simulation figures','',
        '[逐项证据](README.md) · [离线浏览](explore.html) · [逐图求解记录](RECOMPUTED.zh.md) · [复算入口](../RUN.md) · [MATLAB](../MATLAB.md) · [修正说明](../CORRECTIONS.zh.md)','',
        '点图号可查看重新绘制的矢量图。每行同时列出表格或数值依据。有的图共用同一组数据，也有同一图号对应多种参数的情况。论文原图、原始工作区及实测记录未随仓库分发。','',
        'The figure number links to a newly drawn chart. Each row gives a numerical source or a method description. '
        'Some charts combine several panels. A link records coverage, with accuracy and outstanding differences in the [ledger](ledger.csv).','',
        ' · '.join(f'[{SETS[p][1]}](#{i})'for i,p in enumerate(ORDER,1)),'']
    seen=set()
    for i,p in enumerate(ORDER,1):
        path,zh,en,guide,caption=SETS[p]
        base=f'origins/{path}/'
        need((root/base/guide).is_file(),'experiment notes')
        parts += [f'<a name="{i}"></a>',f'## {zh} · {en}','',
            f'[实验说明](../{base}{guide})　{caption}'+(' [入选后复核](../origins/isac-kkt/selected/README.md) · [转用后优化](../origins/isac-kkt/receiving/README.md) · [多轮交换](../origins/isac-kkt/receiving/rounds/README.md) · [合并方案](../origins/isac-kkt/receiving/final/README.md) · [早期主图](../origins/isac/FINAL.md) · [独立求解](../origins/isac/RESULTS.md) · [从信道重建合并图](../origins/isac-kkt/regeneration/combined/GUIDE.zh.md)'if p==ISAC else ''),'','| 图 | 研究问题 | Quantity | 数据与对照 |','|---:|---|---|---|']
        for n,topic in enumerate(CN[p],7 if p==COMM else 3 if p==MA else 2):
            r=rows[p,n];seen.add((p,n))
            files=links(p,n)
            need(title(p,'figure',n)==r['title'],'ledger topic')
            need(all(base+f in r['evidence']for f in files),f'primary chart and links {base+files[0]}')
            for f in files:
                need((root/base/f).is_file(),f)
            def label(name):
                if name in ('figures/echo-15.svg','figures/echo-16.svg'):return '原程序入射'
                if name in ('figures/echo-15.csv','figures/echo-16.csv'):return '原程序口径的重算值'
                if name.startswith('illumination/ceiling/comparison/'):
                    return {'hardware.svg':'全部排序','winners.csv':'优势下限','guarantee.svg':'六目标差额','README.md':'两类硬件'}[name.split('/')[-1]]
                if name.startswith('illumination/ceiling/priced/'):
                    return '指令与全域界'if name.endswith('.csv')else '六目标证明'
                if name.startswith('illumination/ceiling/'):
                    return {'ceilings.csv':'滑动上界','opposite.csv':'电子上界','README.md':'硬件胜负'}[name.split('/')[-1]]
                if name.startswith('illumination/'):
                    return {'improvements.svg':'增加搜索','margins.svg':'相对上界','phase.svg':'球面相位',
                            'spread.svg':'含距离损耗','effect.csv':'入射差异','distances.csv':'10 米阵列',
                            'plane-controls.csv':'电子相位','plane-mis.csv':'滑动相位','sphere-controls.csv':'球面控制',
                            'DERIVATION.zh.md':'传播推导','README.md':'路径复算'}.get(name.split('/')[-1],'按两段路径')
                if name.startswith('geometry-fields/'):
                    return {'settings.csv':'三种停点选择','targets.csv':'逐目标回波','README.md':'闭式与优化'}[name.split('/')[-1]]
                if name.startswith('risk-target/'):
                    return {'sensitivity.svg':'风险预算','frames.csv':'配对速率','resolution.csv':'小数位复核','README.md':'功率区间'}[name.split('/')[-1]]
                if name=='identifiers.md':return '终端编号'
                if name.startswith('travel/joint/interval/'):
                    return {'separation.svg':'严格胜出数','summary.csv':'严格计数','travel-counts.csv':'步数统计',
                            'README.md':'静止对照','two-travel.svg':'两方向全局图','two-travel.csv':'逐步上界',
                            'two-directions.csv':'全局解','DERIVATION.zh.md':'严格推导'}[name.split('/')[-1]]
                if name.startswith('travel/joint/'):
                    if name.startswith('travel/joint/visit-'):return '联合设计图'
                    return {'distance.svg':'完整行程','points.csv':'三档对照','distances.csv':'最短步数','README.md':'两层调相'}[name.split('/')[-1]]
                if name.startswith('spherical/regenerate/'):return '23 段求解' if name.endswith('.md')else '运行记录'
                if name.startswith('spherical/pool/finish/matching-bound/continuation/'):
                    return {'stops.svg':'梯度散点','starts.csv':'三次精修','cases.csv':'终点比较','README.md':'追加预算'}[name.split('/')[-1]]
                if name.startswith('spherical/pool/finish/matching-bound/interval/'):
                    return 'MR 严格比值' if name.endswith('csv') else 'MR 整数核验'
                if name.startswith('spherical/pool/finish/matching-bound/'):
                    return {'architecture-bounds.svg':'MR 比值图','refined.csv':'MR 比值区间','sign-gains.svg':'符号起点图',
                            'signs.csv':'额外搜索','README.md':'MR 上界'}[name.split('/')[-1]]
                if name.startswith('spherical/pool/finish/global/'):
                    return {'price-ratio.svg':'全相位比值图','pairs.csv':'AP 比值区间','README.md':'全相位上界',
                            'interval/separation.csv':'严格分离量','interval/README.md':'整数核验'}[name.split('global/')[1]]
                if name.startswith('precision/'):
                    return {'fig10.csv':'完整上下界','protection-bounds.svg':'可行下界','README.md':'精度勘误'}[name.split('/')[-1]]
                if name.startswith('pitch/static/'):
                    return {'fixed.svg':'固定波束','curve.csv':'功率区间','thresholds.csv':'容差边界','ends.csv':'端点反例','README.md':'未知间距'}[name.split('/')[-1]]
                if name.startswith('bridge/continuation/'):
                    return {'gains.svg':'效用与代价','gains.csv':'增益阈值','budget.csv':'预算计数','README.md':'接续规则'}[name.split('/')[-1]]
                if name.startswith('bridge/'):
                    return {'effects.svg':'桥径换向','paired.csv':'指令对照','visibility.svg':'路径可见性','activity.csv':'可见计数','README.md':'三种相位'}[name.split('/')[-1]]
                if name.startswith('receiving/coupled/'):
                    if name.endswith('.svg'):return '多轴配对图'
                    if '/small/'in name:return '低门槛坐标'
                    return '多轴坐标'if name.endswith('.csv') else '联合修正'
                if name.startswith('receiving/active/'):
                    return {'effects.svg':'无反射面增益','comparison.csv':'起点对照','README.md':'可见路径'}[name.split('/')[-1]]
                if name.startswith('receiving/corners/independent/'):
                    return '多轴增益' if name.endswith('.csv') else '联动检验'
                if name=='receiver-map.csv':return '失效概率对照'
                if name.startswith('spherical/pool/finish/figure-'):return '角度精修'
                if name.startswith('spherical/pool/matched/finish/figure-'):return '等预算精修'
                if name.startswith('spherical/pool/matched/figure-'):return '等候选数比较'
                if name.startswith('spherical/pool/figure-'):return '共同相位候选'
                if name.startswith('receiving/final/charts/'):return '合并改进图'
                if name.startswith('spherical/figure-'):return '各段逐单元解'
                if name=='spherical/paired.csv':return '传播对照'
                if name=='spherical/README.md':return '逐段重算'
                if name.startswith('receiving/charts/'):return '转用后优化'
                if name.startswith('receiving/rounds/charts/'):return '多轮交换'
                key={'spherical/pool/finish/curves.csv':'精修数据','spherical/pool/finish/README.md':'角度与功率检查',
                     'spherical/pool/matched/finish/curves.csv':'等预算精修表','spherical/pool/matched/finish/README.md':'等预算精修说明',
                     'spherical/pool/matched/comparisons.csv':'192 对结果','spherical/pool/matched/README.md':'对齐搜索预算',
                     'spherical/pool/matched/effort.csv':'实际步数','receiving/final/coordinates.csv':'合并改进表','spherical/pool/curves.csv':'共同候选数据',
                     'spherical/pool/README.md':'预算与相位','inverse/aperture/README.md':'孔径试验',
                     'inverse/aperture/DERIVATION.zh.md':'联合界推导','inverse/aperture/selection.svg':'单起点构造',
                     'inverse/aperture/gap.svg':'联合上界','inverse/aperture/means.csv':'孔径结果',
                     'receiving/coordinates.csv':'优化数表','receiving/rounds/coordinates.csv':'多轮数表',
                     'mount/README.md':'安装角','mount/thresholds.svg':'最低 SINR','mount/rates.svg':'总速率',
                     'mount/near.svg':'1.25°','mount/far.svg':'2.5°','mount/stage-repairs.csv':'内层补算',
                     'mount/stage-changes.csv':'终点差异','elevated/README.md':'离地净空',
                     'inverse/README.md':'等功率积分','inverse/DERIVATION.zh.md':'逆矩与梯度',
                     'inverse/ORTHOGONAL.zh.md':'正交上界','inverse/MULTISTART.zh.md':'双准则选位',
                     'inverse/bounds.svg':'下界分解','inverse/sampling.svg':'采样误差','inverse/starts.svg':'起点配对',
                     'inverse/choices.svg':'改进计数','inverse/nested.svg':'搜索量','inverse/ceilings.svg':'几何界限','inverse/matched.svg':'八种基线'}
                if name in key:return key[name]
                if name in ('figures/echo-02.svg','figures/echo-03.svg'):return '单 PRI 假设'
                if name=='figures/echo-03-screen.svg':return '初筛单 PRI'
                if name=='figures/echo-03-screen-recovered.svg':return '初筛存档系数'
                if name in ('controls/users.svg','controls/power.svg'):return '同策略 10 样本'
                if name in ('robust/users.svg','robust/power.svg'):return '同策略 1,000 样本'
                if name=='robust/factor.svg':return '弱视距误差条'
                if name=='robust/crossover/README.md':return '分离散射与配对'
                if name=='robust/crossover/contrasts.csv':return '四组交叉对照'
                if name=='restart/restart.svg':return '连续多起点'
                if name=='restart/ranking.svg':return '候选排序'
                if name=='restart/transfer.svg':return '跨样本表现'
                if name=='restart/GUIDE.zh.md':return '起点选择'
                if name=='service/margin.csv':return '门限复核'
                if name=='service/margin.svg':return '同服务续算'
                if name=='service/service.svg':return '同服务两起点'
                if name=='service/README.md':return '服务约束'
                if name=='figures/comm-07-axis.svg':return '一行两列对照'
                if name=='peaks/mesh-change.svg':return '漏峰对照'
                if name.endswith('-gain-recovered.svg'):return '单程功率（存档）'
                if name.endswith('-gain.svg'):return '单程功率（单 PRI）'
                if name.endswith('-replayed.svg'):return '逐起点线性均值'
                if name.endswith('-linear.svg'):return '早期实验线性均值'
                if name.startswith('updated/figure'):return '旧方向'
                if name.startswith('updated/')and 'continuation'not in name:return '旧方向数据'
                if name=='service/nested.csv':return '复用可行起点'
                if name=='sector/windows.svg':return '按立体角计分'
                if name=='sector/protected.svg':return '优化误差与服务复核'
                if name=='sector/protected.csv':return '六组服务门限'
                if name=='sector/widths.csv':return '上下界差距'
                if name=='sector/README.md':return '角域方案'
                if name=='sector/certificates/bounds.csv':return '逐信道上下界'
                if name=='extension/progress.svg':return '延长搜索'
                if name=='extension/README.md':return '收敛复查'
                if name=='extension/figure_comparison.csv':return '追加预算对照'
                if name.startswith('polish-figures/figure-'):
                    return '相位精修' if name.endswith('svg')else '精修数据'
                more={'polish-figures/README.md':'配对图说明','polish/results.csv':'逐档结果',
                   'polish/paths.csv':'搜索路径','polish/README.md':'精修推导',
                   'clock9/README.md':'计时参数','propagation/figure-13.svg':'10/10 dB 控制','propagation/clock-summary.csv':'10/10 dB 计时',
                   'fairness/switches/cost.svg':'相位切换开销','fairness/switches/configs.csv':'配置数量',
                   'fairness/switches/costs.csv':'切换代价','fairness/switches/intervals.csv':'切换阈值','fairness/switches/README.md':'调度推导',
                   'theory/bounds/bounds.csv':'全相位上下界','theory/README.md':'公式与推导',
                   'clock9/three-starts.svg':'三起点计时','clock9/clock-pairs.csv':'计时对照','sensing-theory/offset-profile.svg':'单相位改进',
                   'sensing-theory/phase-offset.csv':'公共相位区间','sensing-theory/offset-profile.csv':'逐度扫描',
                   'sensing-theory/README.md':'回波推导','communication-theory/FOUR_CELLS.md':'图 8 证明',
                   'communication-theory/four_cells.json':'解析核算'}
                if name in more:return more[name]
                if p==HOT:
                    special={'pitch/pitch.svg':'馈源间距','pitch/README.md':'间距与准入','pitch/intervals.csv':'连续区间','pitch/screen.csv':'两用户检验','fairness/balance.svg':'六人最低服务','fairness/README.md':'同时与分时','continuation/budget.svg':'延长交替与改用联合','minimum/rates.svg':'每人保底',
                       'qrcontrast/README.md':'运算顺序','rounding/selector.svg':'仿射重建','branches/README.md':'跨语言分叉',
                       'qrcontrast/selector.svg':'先判正与完整定义域','qrcontrast/gates.svg':'弱信号两例','qrcontrast/portfolio.svg':'按信道选择策略',
                       'ceilings/overview.svg':'速率上界','ceilings/sensitivity.svg':'未停止样本',
                       'orthogonal/gains.svg':'正交与白化','apertures/aperture.svg':'有限孔径'}
                    if name in special:return special[name]
                if name.startswith('continuation/'):return '旧方向追加搜索'
                if name.endswith('.svg'):return name.split('/')[-1][:-4].replace('-',' ')
                if name.endswith('.md'):return '模型'
                return name.split('/')[-1]
            other=' · '.join(f'[{label(v)}](../{base}{v})'for v in files[1:])
            parts.append(f"| [{n}](../{base}{files[0]}) | {topic} | {r['title']} | {other} |")
        parts.append('')
    need(seen==set(rows),'figure numbers')
    return '\n'.join(parts)


if __name__=='__main__':
    t=generate()
    need((HERE/'GALLERY.md').read_text('utf8')==t,'gallery changed')
    print('Verified all 75 figure links against the evidence ledger.')
