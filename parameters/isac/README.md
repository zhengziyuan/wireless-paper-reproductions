# 可旋转阵列通感 · 图 2–17 参数索引

[逐点设置](settings.csv) · [静态核对脚本](index.py) · [物理推导](../../replay/origins/isac-kkt/theory/README.md) · [模型与历史参数出处](../../replay/origins/isac/PROVENANCE.md) · [全流程复算](../../replay/origins/isac-kkt/regeneration/combined/GUIDE.zh.md)

先按图号查扫参变量，再用方案名和横轴输入定位设置。**图 17 要输入权重，绘图横坐标则是计算出的 NMSE。** 其余图的输入档位就是横坐标。按论文 v2 的图号排列。所有实验只使用同一套加权误差定义，历史结果另列。

| 扫参 | 效用 $J$ | 和速率 $R$ | 方向图误差 $E$ |
|---|---|---|---|
| 发射功率，$b=0$ | [图 2](#图-2) | [图 4](#图-4) | [图 6](#图-6) |
| 发射功率，$b=2$ | [图 3](#图-3) | [图 5](#图-5) | [图 7](#图-7) |
| 基站线阵规模 | [图 8](#图-8) | [图 9](#图-9) | [图 10](#图-10) |
| 通信用户数 | [图 11](#图-11) | [图 12](#图-12) | [图 13](#图-13) |
| 欧拉角限位 | [图 14](#图-14) | [图 15](#图-15) | [图 16](#图-16) |
| 感知权重 | 同一解的速率与误差 | [图 17](#图-17) | [图 17](#图-17) |

## 按一条曲线找参数

在仓库的 `parameters/isac/` 下用 Python 3.12 标准库运行。以下命令均只读，不调用优化器。

```sh
python -B index.py
python -B index.py --figure 3 --scheme Rot+Rot --coordinate 30
python -B index.py --figure 14 --scheme BS/45 --coordinate 0
python -B index.py --figure 17 --coordinate 10
python -B index.py --id 42
python -B test_index.py
```

第一条核对代码中的关键常量与表达式、输入清单、全部设置和选择标签、三套作图表及图名，最后逐行对照本目录的 CSV。可用 `--replay DIR` 指定同版的 `replay` 目录。`--output new.csv` 可把核查后的静态索引写入新文件。脚本不从 SVG 提取读数，也不调用仿真代码。它检验表间的一致性，物理复算另见下文。

[settings.csv](settings.csv) 每个图点占一行，行号包括表头。筛选 `row_kind=point` 得到三套作图表共用的 **706 行**。`coordinates_line` 是这些表中相同图点的行号。`settings_line` 是三套设置统计表中该物理设置的行号，等于零基 `id` 加 2。`bank` 从 `replay/` 起算。每个 `id` 在图中出现的次数、图号集合见 `points_for_id`、`figures_for_id`。

**例子。** 图 3、两端均可转、30 dBm 对应 `id=42`。它也出现在图 5、7，图 14–16 的 `BS/90`、90°，以及图 17 的 `Rot+Rot`、$\rho=10$。七个点共用 [设置 42 的 100 行联合求解记录](../../replay/origins/isac-kkt/results/run-042.json) 与[逐信道来源](../../replay/origins/isac-kkt/selection.csv#L44)。同一物理状态先计算 $R$ 与 $E$，再算 $J=R-\rho E$。不能分别挑不同状态的最高速率与最低误差。

总账可由 [run.json](../../replay/origins/isac/run.json) 的 `axes` 和 `settings` 重建。

- 六个主扫参族有 $4\times5\times6+11\times6+37\times6=408$ 条输入与方案组合。按完整九列物理配置去重，得到 **390 个设置**，编号 0–389。每个设置 100 个信道，共 39,000 个设置与信道配对。
- 图 2–13 每张 30 点，图 14–16 每张 66 点，图 17 有 148 点。这 706 个图点涉及 **318 个不同设置**。另有图 17 的 74 条无 RIS 扫权重输入，标成 `unplotted_weight`，在本表第 708–781 行，图坐标留空。两条在 $\rho=10$ 复用 `id=44,47`，所以只增加 72 个设置。
- 编号 390–449 是旧 $b=0$ 双面响应的 60 个独立对照。首次求解含它们，三套新主表均不把它们作为候选。每份作图表重复出现的 `id` 和不同图层相同的点都不能增加样本量。

## 三套结果如何选

| 版本 | 适合回答的问题 | 作图表 | 每个设置的结果 |
|---|---|---|---|
| [joint](../../replay/origins/isac-kkt/README.md) | 按图号复现首次联合选择，作为基准 | [coordinates.csv](../../replay/origins/isac-kkt/coordinates.csv) | [settings.csv](../../replay/origins/isac-kkt/settings.csv) 的 `utility,rate,nmse` |
| [combined](../../replay/origins/isac-kkt/receiving/final/README.md) | 同一物理条件下，加接收档再优化、交换和边界搜索后的完整 16 图 | [coordinates.csv](../../replay/origins/isac-kkt/receiving/final/coordinates.csv) | [summary.csv](../../replay/origins/isac-kkt/receiving/final/summary.csv) 的 `final_*` |
| [coupled](../../replay/origins/isac-kkt/receiving/coupled/README.md) | 在 combined 上额外联动多个机械角，检查还可改善多少 | [coordinates.csv](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv) | [settings.csv](../../replay/origins/isac-kkt/receiving/coupled/settings.csv) 的 `utility,rate,nmse` |

选择一行版本后，整组读取该表的 `x,y,x_se,y_se`。每个点的 `coordinate` 是输入，`quantity` 是纵轴类型。本索引的 `joint_x,combined_x,coupled_x` 保留三个版本的实际横坐标。图 17 的横坐标和误差棒都可能随优化结果改变。以 `figure,scheme,coordinate,id` 关联版本，避免按浮点 `x` 合并。`coupled` 中 `old_x,old_y` 指向 `combined`，右图为同信道新减旧，误差棒为一倍配对标准误。仅 42 个设置的 126 个图点有控制更换，故只为九幅图生成附图，全 706 行均可查。另有[低门槛比较](../../replay/origins/isac-kkt/receiving/coupled/small/coordinates.csv)，其预算和采用规则另计。

注意几个相近的列名。`joint` 统计表中 `previous_*` 为进入二阶求解前，`local_*` 为本档二阶更新后，`combined_utility_gain` 表示本档更新与首次重选的合计增量。后者早于 `receiving/final` 的合并版。更早的 [panels.csv](../../replay/origins/isac/panels.csv) 中 `joint` 指第一次分块后的联合一阶优化，`paper` 是读图对照。这里的三种新图均不用早期表的读图值选解或绘图。

## 不随图号变化的条件

**几何与可见性。** [channels.py](../../replay/origins/isac/channels.py#L12-L49) 中波长 0.10 m，阵元间距 0.05 m，局部阵列在 $xy$ 平面，正面法向为 $+z$。[model.py](../../replay/origins/isac/model.py#L37-L114) 中 BS 阵心在 $(0,0,0)$ m，RIS 阵心在 $(10,0,0)$ m。面板绕自身阵心转，旋转矩阵为 $R_xR_yR_z$。表中 `BS_deg,RIS_deg` 是**每一轴**对称限位的半宽，度。输入进入 `Scene` 时转为弧度。功率增益在方向余弦 $z>0$ 时为 $2(b+1)z^b$，背面及 $z=0$ 取 0。基站与 RIS 用同一指数。代码明确只实现 0、2 两值。$b=0$ 仍为单面，$b=2$ 对应正面的振幅与 $z$ 成正比。

**功率与通信。** BS 有 $M=M_xM_y$ 个阵元，向 $K$ 个单天线用户发 $K$ 列通信流，另有 $M$ 列感知流。全体列共用一个上限

$$
\lVert W\rVert_F^2\le P=10^{(P_{\rm dBm}-30)/10}\ {\rm W}.
$$

有 RIS 时用 $6\times6=36$ 个单位模反射系数。接收噪声功率是**每用户 0.001 W**。令 $Y=F^HW$，前 $K$ 行为用户，后 66 行为感知方向。每条流除本用户目标列外均计入干扰。和频谱效率为

$$
R=\sum_{k=1}^K\log_2\left(1+
 \frac{|Y_{kk}|^2}{0.001+\sum_{j\ne k}|Y_{kj}|^2}\right)
 \quad\text{bit/s/Hz}.
$$

**感知与效用。** [aim()](../../replay/origins/isac/channels.py#L44-L49) 的方位为 $-180^\circ$ 至 $180^\circ$，步长 $36^\circ$。仰角为 $-45^\circ$ 至 $45^\circ$，步长 $18^\circ$。两个端点方位都计入。角窗按方位和仰角依次为 $[18,36]\times[18,36]$ 和 $[126,144]\times[0,18]$ 度，网格上只有 $(36,27)$ 和 $(144,9)$ 两个单位目标，其余 64 点为零。记 $p_i=\sum_j|Y_{K+i,j}|^2$、目标掩码为 $d$。[每条信道单独拟合尺度](../../replay/origins/isac/model.py#L115-L138)，再取均值。

$$
a=\frac{d^Tp}{p^Tp},\qquad
E=\frac{\lVert ap-d\rVert_2^2}{d^Td},\qquad J=R-\rho E.
$$

$E$ 是线性、无量纲的方向图 NMSE，越低越好。$J$ 是用于选择的加权分数，越高越好，可以为负。要求目标重叠 $d^Tp>10^{-14}$，仅用来排除数值退化，不能据此认定绝对照射足够。另见[固定照射下限](../../replay/origins/isac-kkt/service/README.md)与[连续角窗积分](../../replay/origins/isac-kkt/sector/METHOD.md)。

**抽样和路径。** 每种 $(M,K)$ 读一份 [draws](../../replay/origins/isac/draws/summary.json)。[make_paths.m](../../replay/origins/isac/make_paths.m) 按 MATLAB R2022b Twister、种子 $20251021+s$、$s=1,\ldots,100$，先抽复高斯 $M\times K$ 并取正交列，再抽 BS–用户、RIS–用户及两端桥径。每条链路两径，方位均匀于 $[-\pi,\pi]$、仰角均匀于 $[-\pi/3,\pi/3]$。系数分别为 $0.05(X+iY)$、$0.005(X+iY)$、$0.05(X+iY)$，$X,Y$ 独立标准正态。计入阵列响应前的两径期望总功率依次为 0.01、0.0001、0.01。主模型对 RIS 侧桥径使用共轭转置。独立角度不唯一确定真实散射几何，[三种相位约定](../../replay/origins/isac-kkt/bridge/README.md)另作对照。

改变 $M$ 或 $K$ 会改变抽取路径前消耗的随机数。即便信道行号相同，也不要把不同尺寸当作完全相同的信道。相同 $(M,K)$ 复用同一份样本。跨档借用解还需相同阵列形状、指数、可见性规则、RIS 有无及接收档能容纳的转角范围。均值标准误是 100 个样本的标准差除以 10。比较同信道结果时，先逐信道作差，再算差的标准误。

## 曲线名称与优化预算

[plan.py](../../replay/origins/isac/plan.py#L8-L23) 定义六种标准方案。表中顺序为 BS、RIS。`Rot` 表示每轴可在 $[-90^\circ,90^\circ]$ 内优化，`Fix` 表示三轴固定在零。**固定反射面仍然优化 36 个相位。** `None` 表示移除 RIS，此时程序用 `None`，数值表用 $-1$，通信和感知都不经过反射面。

| 标准方案 | BS 半宽 | RIS 半宽 | 适用范围 |
|---|---:|---:|---|
| `Rot+Rot` | 90° | 90° | 图 2–13、17 |
| `Rot+Fix` | 90° | 0° | 图 2–13、17 |
| `Rot+None` | 90° | 移除 | 图 2–13，图 17 仅作对照 |
| `Fix+Rot` | 0° | 90° | 图 2–13、17 |
| `Fix+Fix` | 0° | 0° | 图 2–13、17 |
| `Fix+None` | 0° | 移除 | 图 2–13，图 17 仅作对照 |

图 14–16 改用 [SWEEP](../../replay/origins/isac/plan.py#L62-L74)。曲线名的前半是被扫描的一端，后半表示另一端的固定限位。$c$ 是横坐标。

| 扫角方案 | BS 半宽 | RIS 半宽 |
|---|---:|---:|
| `BS/90` | $c$ | 90° |
| `BS/45` | $c$ | 45° |
| `BS/0` | $c$ | 0° |
| `BS/no RIS` | $c$ | 移除 |
| `RIS/45` | 45° | $c$ |
| `RIS/0` | 0° | $c$ |

1. **选起点。** [design.starts](../../replay/origins/isac/design.py#L76-L112) 用正交通信列拼接感知单位阵，按当前 $P$ 归一化，RIS 系数从全 1、转角从零开始。再比较正则化迫零、弱感知流、按用户对齐的相位与确定性姿态。可转时的 `poses=9` 含零姿态与八个分散姿态，双转时还比较只动一端的变体。按实际效用保留一个起点进入后续迭代。
2. **独立求解与接收档优化。** [experiments.py](../../replay/origins/isac/experiments.py#L13-L17) 将外层上限设为 **12**，会覆盖 `design.Policy` 的 36 次默认值。每轮最多做 4 次波束、4 次可用的相位和 3 次可用的转角更新，再联合做最多 360 步一阶优化。外层相对变化连续 3 次低于 $10^{-5}$ 可提前停止。一阶联合阶段至少 8 步后连续 4 次低于 $10^{-6}$ 为目标变化停止。兼容候选重选时，功率改变按 $\sqrt{P_{\rm 目的}/P_{\rm 来源}}$ 缩放复波束，噪声不变。按目的权重重算效用。[迁移实验](../../replay/origins/isac-polish/README.md) 对 16,210 次转入另给最多 360 步，其余 22,790 次保留本档解。
3. **joint。** 按[协议](../../replay/origins/isac-kkt/protocol.json)对 39,000 个设置与信道配对各做最多 140 步[联合二阶更新](../../replay/origins/isac-kkt/newton_phase.py#L106-L125)，普通残差阈值 $10^{-5}$。再用[同一信道的兼容终态](../../replay/origins/isac-kkt/joint_status.py)择优。局部退出原因不能替代[入选后重查](../../replay/origins/isac-kkt/selected/README.md)。入选后普通残差通过 33,180 项。
4. **combined。** 继续按接收目标优化并交换候选。另做八轮转用，再用四轮合并角域边界和限位处理。普通残差通过 34,465 项。按同一可见侧的残差与规定的单轴试探，39,000 项均通过。试探固定其余控制，对可转分量分别施加正负 $2\times10^{-7}$ rad 和 $0.01^\circ$，截到限位，增益超过 $10^{-6}$ 记为异常。这是局部诊断。
5. **coupled。** 只对 4,535 个普通残差例外和 255 个通过样本作[同侧联动补测](../../replay/origins/isac-kkt/receiving/coupled/METHODS.zh.md)。主补充方案要求归一化位移不超过 $10^{-4}$，检查真实有效路径的同侧残差、两档探测与物理约束，效用提升须超过 $10^{-7}$。采用 1,457 组。未替换样本继续参与 100 次均值，配对差填零。以上阶段都没有证明联合全局最优。

## 如何改一项参数

先用索引找到原设置，再在独立的试验脚本里复制 `Point`，避免把不同协议的输出写进旧表。下面以图 3 的 `id=42` 为例，把总功率改为 31 dBm。工作目录为 `replay/origins/isac/`，使用[仿真依赖](../../replay/requirements.txt)。此片段只演示**独立分块和一阶联合阶段**，不含跨档重选与二阶求解。留在相同的四天线、双用户信道库即可对照原设置。

```python
from dataclasses import replace
from plan import layout
from experiments import BLOCKS, JOINT, optimize, refine

reference = layout()[0][42]
trial = replace(reference, dbm=31)
for p in (reference, trial):
    scene = p.active([1, 2])
    start, blocks, _ = optimize(scene, BLOCKS)
    state, stop, _ = refine(scene, start, JOINT)
    result = scene.diagnostics(*state)
    print(p.vector(), p.power)
    for key in ("rate", "nmse", "utility", "power_error", "modulus", "box"):
        print(key, result[key])
```

示例只取两条信道以便查看物理量。做完整单档均值时换成 `list(range(1, 101))`，并报告停止情况。要对照原图，还须重算该设置所依赖的候选及其接收档分数。不要只替换坐标或沿用旧的 `selection.csv`。

| 想调整什么 | 先改哪里 | 需要同步的条件 |
|---|---|---|
| 功率、形状、用户、权重、角限 | [Point 与 setting](../../replay/origins/isac/plan.py#L26-L74) 中的 `dbm,shape,k,rho,bs,ris` | `Point.power` 作 dBm 到 W 的换算。保持 $K\le M$、正权重、角度 0–90°。程序中移除 RIS 要传 `ris=None`。 |
| 增加整条曲线的新档位 | [GROUPS、POWERS、WEIGHTS、STANDARD、SWEEP](../../replay/origins/isac/plan.py#L8-L23) | 变化会影响去重编号、候选关系与面板长度。另建实验目录和输出表，更新 [revised.axes](../../replay/origins/isac/revised.py#L50-L106) 与[协议验证](../../replay/origins/isac-kkt/regeneration/rebuild.py#L82-L105)。原有 390 档检查专用于原参数。 |
| 噪声、波长、路径增益、随机数 | [channels.py](../../replay/origins/isac/channels.py#L12-L79)、[make_paths.m](../../replay/origins/isac/make_paths.m) | 用功率改 `NOISE`，不要输入标准差。波长同时影响相位与间距。改 `DIMS`、样本量或随机协议会影响输入宽度、种子范围、文件清单、汇总和 MATLAB 校验。 |
| RIS 大小、法向、阵心、指数 | [Aperture 和 Scene](../../replay/origins/isac/model.py#L37-L114)、[channels.N](../../replay/origins/isac/channels.py#L12-L15) | 同步 6×6 形状、相位长度、归一化、导数和 MATLAB 重建。增加 $b$ 的新值要重写响应及一二阶导数，不能只放宽取值检查。 |
| 感知角窗与尺度 | [aim](../../replay/origins/isac/channels.py#L44-L49)、[metrics](../../replay/origins/isac/model.py#L115-L138) | 保证掩码非零，检查方向个数、目标重叠、归一化分母和方向导数。改变采样权重会改变目标函数。 |

### 复算入口

从 `replay/origins/isac-kkt/` 运行。第一条检查四种设置在受限候选池中的选择，第二条从已有状态复建全部首次联合选择并与表对照。第三条核对合并流程的记录。输出目录用新名称。

```sh
python -B -m regeneration.rebuild --smoke 42 43 45 46
python -B -m regeneration.rebuild --output rebuilt --compare .
python -B regeneration/combined/verify.py
```

重做优化时依次参照[从随机输入复建 joint](../../replay/origins/isac-kkt/regeneration/README.md#fresh-optimization-from-the-public-channel-draws)、[继续至 combined](../../replay/origins/isac-kkt/regeneration/combined/README.md#full-calculation) 与[复查或重算 coupled](../../replay/origins/isac-kkt/receiving/coupled/RUN.md)。[rolling.py](../../replay/origins/isac-kkt/rolling.py#L81-L110) 的 `--start, --stop` 是 [ORDER](../../replay/origins/isac-kkt/checkpoint.py#L17-L18) 中的半开区间位置，所以 `--start 0 --stop 6` 运行编号 42–47。仅这六个设置不足以重建全部候选。

## 论文与历史程序的边界

论文 v2 使用加权 NMSE。旧试验还有未归一化 MSE 上限 0.1、噪声 $10^{-6}$、相反正面符号、0–10 dBm 的另一分支。[来源说明](../../replay/origins/isac/PROVENANCE.md)区分了这些记录和最初的单位方差重建。图 8–10 有一组保留下来的均值能按 100 个样本闭合，其他扫描复用该输入生成规则属于可检验的重建假设。

[历史波束更新对照](../../replay/origins/isac/METHOD.md#L35-L53)核对了线性系数中的额外共轭与感知损失的符号。修订后通信项按有效信号幅度构造，感知线性项从正损失梯度中相减。500 个相同初始设计、每个 50 次波束更新的固定尺度试验中，分数下降步由 1,011 次降为 0 次。该结论限于同输入首块试验。旧分支还曾用每块 50 步波束、最多 500 步相位和 500 步姿态、外层最多 6,000 轮。主图同时调整了模型解释、初值、算法、额外搜索和终止条件，单凭与论文读数的差距无法分解各项贡献。

## 图 2

[输入 2–31 行](settings.csv#L2-L31) · [joint 图](../../replay/origins/isac-kkt/charts/joint-02.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L2-L31) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-02.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L2-L31) · [coupled 图](../../replay/origins/isac-kkt/receiving/coupled/charts/paired-02.svg) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L2-L31)

**发射功率与加权效用，$b=0$。** 扫 26、28、30、32、34 dBm，纵轴 $J$。BS 为 2×2，$K=2$，$\rho=10$，六种标准方案共用 `m4k2.csv`，设置 0–29。两端均可转时，30 dBm 的 `id=12` 在 joint 中得 6.5013778。

调整 `POWERS` 时同步归一化初始化和所有转入波束。五档功率约为 0.398107、0.630957、1、1.584893、2.511886 W。若最低一档仍以 1 W 计初值，会超出预算约 2.512 倍。$b=0$ 的旧双面响应另见 [历史可见性对照](../../replay/origins/isac/PROVENANCE.md#L61-L71)。

## 图 3

[输入 32–61 行](settings.csv#L32-L61) · [joint 图](../../replay/origins/isac-kkt/charts/joint-03.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L32-L61) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-03.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L32-L61) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L32-L61)

**发射功率与加权效用，$b=2$。** 扫 26、28、30、32、34 dBm，纵轴 $J$。BS 为 2×2，$K=2$，$\rho=10$，六种标准方案共用 `m4k2.csv`，设置 30–59。两端均可转时，30 dBm 的 `id=42` 在 joint 中得 7.1274361，combined 中得 7.2046142。

在 `power2` 调 `dbm`，注意 `POWERS` 也被 `power0` 和历史功率族使用。若只动一族，单独复制它的域。比较图 2 时，两面的 $b$ 均从 0 改到 2，峰值功率增益也从 2 变到 6。

## 图 4

[输入 62–91 行](settings.csv#L62-L91) · [joint 图](../../replay/origins/isac-kkt/charts/joint-04.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L62-L91) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-04.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L62-L91) · [coupled 图](../../replay/origins/isac-kkt/receiving/coupled/charts/paired-04.svg) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L62-L91)

**发射功率与和速率，$b=0$。** 扫 26、28、30、32、34 dBm，纵轴 $R$，单位 bit/s/Hz。BS 为 2×2，$K=2$，$\rho=10$，沿用图 2 的六种方案、`m4k2.csv` 和设置 0–29。30 dBm 双转点 `id=12` 在 joint 中得 8.8411998。

重用 `power0` 的入选控制，取 `rate`。若改 `NOISE`，候选速率、起点中的正则化项和功率转移时的干扰分母都要重算。即使功率更高时最优效用不降，入选速率仍取决于误差项。

## 图 5

[输入 92–121 行](settings.csv#L92-L121) · [joint 图](../../replay/origins/isac-kkt/charts/joint-05.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L92-L121) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-05.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L92-L121) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L92-L121)

**发射功率与和速率，$b=2$。** 扫 26、28、30、32、34 dBm，纵轴 $R$，单位 bit/s/Hz。BS 为 2×2，$K=2$，$\rho=10$。图 3、5、7 共用 `power2` 六种方案、`m4k2.csv` 和设置 30–59。30 dBm 双转点 `id=42` 的 joint 和速率为 9.4138672。

只看波束的功率敏感性时，可把旧波束按功率比平方根缩放，保持相位与姿态不变。要重现图 5 的扫描，须在每档重新优化并重选。桥径相位改变时也应重新评价有效通信场。

## 图 6

[输入 122–151 行](settings.csv#L122-L151) · [joint 图](../../replay/origins/isac-kkt/charts/joint-06.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L122-L151) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-06.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L122-L151) · [coupled 图](../../replay/origins/isac-kkt/receiving/coupled/charts/paired-06.svg) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L122-L151)

**发射功率与方向图 NMSE，$b=0$。** 扫 26、28、30、32、34 dBm，纵轴 $E$，用线性比值。BS 为 2×2，$K=2$，$\rho=10$，图 2、4、6 共用 `power0`、`m4k2.csv`、六种方案及设置 0–29。30 dBm 双转点 `id=12` 在 joint 中得 0.2339822。

只按正数缩放同一个波束矩阵时，重新拟合的 $a$ 会抵消图样功率变化。若想检验功率是否足以照射两个目标，另查原始功率或施加绝对照射下限。旧双面模型在两阵面均水平且开启时有镜像约束，NMSE 下限 0.5 不能直接用于这里的正面模型。

## 图 7

[输入 152–181 行](settings.csv#L152-L181) · [joint 图](../../replay/origins/isac-kkt/charts/joint-07.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L152-L181) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-07.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L152-L181) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L152-L181)

**发射功率与方向图 NMSE，$b=2$。** 扫 26、28、30、32、34 dBm，纵轴为无量纲 $E$。BS 为 2×2，$K=2$，$\rho=10$，六种方案及 `m4k2.csv` 与图 3、5 相同，设置 30–59。30 dBm 双转点 `id=42` 在 joint 中得 0.2286431。

调整 `power2` 后，取与图 3、5 相同入选终态的 `nmse`。检查 $J=R-10E$ 应用表中未舍入数值。若单独选每条信道误差最小者，该策略就改变了。

## 图 8

[输入 182–211 行](settings.csv#L182-L211) · [joint 图](../../replay/origins/isac-kkt/charts/joint-08.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L182-L211) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-08.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L182-L211) · [coupled 图](../../replay/origins/isac-kkt/receiving/coupled/charts/paired-08.svg) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L182-L211)

**基站线阵规模与加权效用。** 扫 $M=4,5,6,7,8$ 个天线，纵轴 $J$。BS 为 1×$M$，$K=3$，$b=0$，30 dBm，$\rho=10$，六种标准方案，设置 60–89。输入由 `m4k3.csv` 逐档到 `m8k3.csv`。六单元双转点 `id=72` 在 joint 中得 9.3656926。

修改 `array` 时设 `shape=(1,M)`，轴顺序影响初始朝向下的单元位置。图 8–10 的历史 `Fix+Fix` 开启 RIS，200 条存档的前 100 条分别闭合三图各五个读数，合计 15/15。后 100 条或全 200 条均不能重现这些均值。这个[历史匹配](../../replay/origins/isac/historical.json)只核对该分支。

## 图 9

[输入 212–241 行](settings.csv#L212-L241) · [joint 图](../../replay/origins/isac-kkt/charts/joint-09.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L212-L241) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-09.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L212-L241) · [coupled 图](../../replay/origins/isac-kkt/receiving/coupled/charts/paired-09.svg) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L212-L241)

**基站线阵规模与和速率。** 扫 4、5、6、7、8 个天线，纵轴 $R$，单位 bit/s/Hz。BS 为 1×$M$，$K=3$，$b=0$，30 dBm，$\rho=10$，图 8–10 共用六种方案、从 `m4k3.csv` 到 `m8k3.csv` 的五份输入与设置 60–89。六单元双转点 `id=72` 在 joint 中得 12.5273198。

天线数增加时波束矩阵的行数和感知列数同时增加，发射功率仍总计 1 W。跨天线规模只比较各自 100 条信道的均值。某一规模内比较方法可使用配对差。

## 图 10

[输入 242–271 行](settings.csv#L242-L271) · [joint 图](../../replay/origins/isac-kkt/charts/joint-10.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L242-L271) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-10.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L242-L271) · [coupled 图](../../replay/origins/isac-kkt/receiving/coupled/charts/paired-10.svg) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L242-L271)

**基站线阵规模与方向图 NMSE。** 扫 4、5、6、7、8 个天线，纵轴为无量纲 $E$。BS 为 1×$M$，$K=3$，$b=0$，30 dBm，$\rho=10$，同图 8 的六种方案、设置 60–89 及对应的三用户抽样。六单元双转点 `id=72` 在 joint 中得 0.3161627。

调整 `shape` 要同步改变数字子空间和输入文件，感知方向仍共 66 个。设置 72 的 combined 与 coupled 小差值可按[三项配对表](../../replay/origins/isac-kkt/receiving/coupled/README.md#L43-L49)核对。附图纵轴对差值单独放大。

## 图 11

[输入 272–301 行](settings.csv#L272-L301) · [joint 图](../../replay/origins/isac-kkt/charts/joint-11.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L272-L301) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-11.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L272-L301) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L272-L301)

**用户数与加权效用。** 扫 $K=2,3,4,5,6$ 名用户，纵轴 $J$。BS 为 2×4，$M=8$，$b=2$，30 dBm，$\rho=10$，六种标准方案，设置 90–119。输入由 `m8k2.csv` 逐档到 `m8k6.csv`。三用户双转点 `id=96` 在 joint 中得 10.3380922。

修改 `users` 会同时改变用户抽样长度、通信列数与干扰维度。$M=8,K=3$ 和图 8 的八天线点共用随机输入，但阵列形状及指数不同，不能跨这两组搬用终态。

## 图 12

[输入 302–331 行](settings.csv#L302-L331) · [joint 图](../../replay/origins/isac-kkt/charts/joint-12.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L302-L331) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-12.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L302-L331) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L302-L331)

**用户数与和速率。** 扫 2、3、4、5、6 名用户，纵轴是全体用户的 $R$，单位 bit/s/Hz。BS 为 2×4，$b=2$，30 dBm，$\rho=10$。沿用图 11 的六种方案、五份八天线输入和设置 90–119。三用户双转点 `id=96` 的 joint 和速率为 14.4842141，combined 为 14.4536421。

增加 $K$ 不会把总功率乘以人数，也不改变单用户 0.001 W 噪声。评价时保留八列感知流对每个用户的干扰。若要考察人均速率，可另派生 $R/K$，应另行标识指标。

## 图 13

[输入 332–361 行](settings.csv#L332-L361) · [joint 图](../../replay/origins/isac-kkt/charts/joint-13.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L332-L361) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-13.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L332-L361) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L332-L361)

**用户数与方向图 NMSE。** 扫 2、3、4、5、6 名用户，纵轴为无量纲 $E$。BS 为 2×4，$b=2$，30 dBm，$\rho=10$。沿用图 11、12 的六种方案、八天线输入与设置 90–119。三用户双转点 `id=96` 的 joint 误差为 0.4146122，combined 为 0.3962683。

变更 `k` 后，感知行应从第 $K+1$ 行开始，目标方向功率要累计所有 $K+8$ 列。对照上图，误差降幅乘 10 足以抵偿速率下降，故效用仍提高。

## 图 14

[输入 362–427 行](settings.csv#L362-L427) · [joint 图](../../replay/origins/isac-kkt/charts/joint-14.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L362-L427) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-14.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L362-L427) · [coupled 图](../../replay/origins/isac-kkt/receiving/coupled/charts/paired-14.svg) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L362-L427)

**机械角限与加权效用。** 横轴为单个欧拉角的限位半宽 $c=0,9,18,27,36,45,54,63,72,81,90$ 度，纵轴 $J$。BS 为 2×2，$K=2$，$b=2$，30 dBm，$\rho=10$，使用 `m4k2.csv`。六条 `SWEEP` 曲线的 66 个图点只含 60 个设置，编号 42–47 及 120–173。`BS/45` 与 `RIS/45` 在 $c=45^\circ$ 都是 `id=147`，joint 效用为 4.2172579。

只改变 `setting("range",c,scheme)` 中被扫的一端。论文图例与正文对两端角限的描述有区别。这里按图例的六条路径，正文两端同限的[等角限对照](../../replay/origins/isac/equal_bounds.py)单列。早期从 0° 每 15° 一档的结果也与本组不同。

## 图 15

[输入 428–493 行](settings.csv#L428-L493) · [joint 图](../../replay/origins/isac-kkt/charts/joint-15.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L428-L493) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-15.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L428-L493) · [coupled 图](../../replay/origins/isac-kkt/receiving/coupled/charts/paired-15.svg) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L428-L493)

**机械角限与和速率。** 扫 0、9、18、27、36、45、54、63、72、81、90°，纵轴 $R$，单位 bit/s/Hz。BS 为 2×2，$K=2$，$b=2$，30 dBm，$\rho=10$，沿用图 14 的六条路径、`m4k2.csv` 和 60 个设置。两端 45° 的 `id=147` 在 joint 中得 8.5396023。

例如 `BS/90` 的零点仍允许 RIS 各轴转动 90°，与 `RIS/0` 在 90° 的点重合为 `id=45`。若在程序里把 `RIS_deg=0` 当成物理移除，会丢掉仍应优化的反射路径。

## 图 16

[输入 494–559 行](settings.csv#L494-L559) · [joint 图](../../replay/origins/isac-kkt/charts/joint-16.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L494-L559) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-16.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L494-L559) · [coupled 图](../../replay/origins/isac-kkt/receiving/coupled/charts/paired-16.svg) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L494-L559)

**机械角限与方向图 NMSE。** 扫 0、9、18、27、36、45、54、63、72、81、90°，纵轴为无量纲 $E$。BS 为 2×2，$K=2$，$b=2$，30 dBm，$\rho=10$，沿用图 14、15 的六条路径、`m4k2.csv` 和 60 个设置。两端 45° 的 `id=147` 在 joint 中得 0.4322344。

调参时每轴在 $[-c,c]$ 内独立优化，限位不等于最终姿态。历史的[逐点读图核查](../../replay/strict/validation/rotatable-isac-20261229/curves/README.md)发现按图例对齐的部分三元组超出恒等式读数余量。此处用同一设置、同一信道、同一终态派生三图，保留重复设置。

## 图 17

[输入 560–707 行](settings.csv#L560-L707) · [joint 图](../../replay/origins/isac-kkt/charts/joint-17.svg) · [joint 表](../../replay/origins/isac-kkt/coordinates.csv#L560-L707) · [combined 图](../../replay/origins/isac-kkt/receiving/final/charts/final-17.svg) · [combined 表](../../replay/origins/isac-kkt/receiving/final/coordinates.csv#L560-L707) · [coupled 表](../../replay/origins/isac-kkt/receiving/coupled/coordinates.csv#L560-L707)

**速率与感知误差的权衡。** 横轴 $E$ 为线性 NMSE，向右减小。纵轴 $R$ 的单位为 bit/s/Hz。BS 为 2×2，$K=2$，$b=2$，30 dBm，使用 `m4k2.csv`。图上只画有反射面的 `Rot+Rot, Rot+Fix, Fix+Rot, Fix+Fix`。每条路径按输入权重 $\rho$ 递增连接 37 个解。

| 分段 | 全部权重 |
|---|---|
| 小于 1 | 0.1、0.2、0.3、0.4、0.5、0.6、0.7、0.8、0.9 |
| 个位 | 1、2、3、4、5、6、7、8、9 |
| 十位 | 10、20、30、40、50、60、70、80、90 |
| 百位及以上 | 100、200、300、400、500、600、700、800、900、1000 |

改 `WEIGHTS` 时保持正权重，在各档重新评分。输入是 `coordinate=rho`，横坐标由优化结果产生。比如双转曲线首点 `id=174` 的权重为 0.1，joint 的横、纵坐标约为 $(0.9300825,11.3349972)$，combined 约为 $(0.9577945,11.3693470)$。到 $\rho=10$，双转曲线复用 `id=42`。图上四个方案在这一档复用 42、43、45、46。其余权重含有 RIS 及无 RIS 方案的新增编号为 174–389。

固定候选集合并在同信道上用 $R-\rho E$ 选优时，权重上升会使入选的 $E$ 与 $R$ 均不增，可有平段。该性质依赖候选集与选解规则，[有限容差和额外搜索](../../replay/origins/isac-kkt/receiving/final/README.md#L48-L56)需要单独核对。v2 的四条曲线路径保留了 18、22、29、37 个标记，较短路径的原始权重无法唯一反推。这里每条均使用完整 37 档。图中缺席的两条无 RIS 控制可在[本索引末段](settings.csv#L708-L781)找到。
