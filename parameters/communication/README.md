# 滑动阵面通信｜图 7–11 的几何、预算与对照

[设置表](settings.csv) · [核对程序](index.py) · [模型与阵轴](../../replay/origins/mis/LINK_MODEL.md) · [主图与结果](../../replay/origins/mis/LINKS.md) · [独立重算](../../replay/origins/mis/regenerate/README.md)

设置表包含 758 个主设置和图 7 的一项阵轴对照。`figure` 和从零开始的 `point` 对应[原配置表](../../replay/strict/validation/mis-communications-20261229/configurations.json)。`case` 格式为「第一层行数 × 列数 − 第二层行数 × 列数 − 用户数」，如 `2x1-1x1-4`。`stationary`、`equal_total` 分别指同第一层和同总硬件数的静止对照。`table` 相对 `replay/`。每个算例中所有用户共用两层相位，但各自可选择不同的停点。

### 坐标与标度

两层阵元间距取半波长，法向入射，极角 $45^\circ$。$K$ 人的方位角等间隔覆盖 $[-60^\circ,60^\circ]$，两端都包含。行列从零记，列乘余弦、行乘正弦。指定停点 $s$ 下，令 $w_{rc}(s)$ 为第一层相位因子乘上覆盖该格的第二层相位因子，未覆盖时只取第一层。第 $k$ 人信噪比为

$$
S_k(s)=0.01\left|\sum_{r,c}w_{rc}(s)
\exp\left\{\mathrm i\pi\sin(45^\circ)
(c\cos\varphi_k+r\sin\varphi_k)\right\}\right|^2.
$$

优化目标为 $\min_k\max_s S_k(s)$。`0.01` 是**功率**系数。搜索时的缩放、早期程序的未缩放平方模和发表线性 SNR 要分开。主表生成会[逐格重建场](../../replay/origins/mis/main_communication.py)。第一、二层形状为 $(a,b),(h,w)$ 时，非空滑动层有 $(a-h+1)(b-w+1)$ 个停点。若滑动层为空，或它与第一层正好完全重合，只需一套静止相位。设置表保留原尺寸，`case` 可归一为第二层 `0x0` 的同一个问题。

### 起点、结果选择和复评

| 项目 | Python | MATLAB |
|---|---|---|
| 每项的首轮起点 | 6,000 个，每批最多 64 | 6,000 个，每批最多 64 |
| 随机流 | `default_rng([8,0,K,a,b,h,w,i])`，`i` 为批次首个起点的零基下标。每四个起点有一个按方向混合初始化 | `mt19937ar`，种子 $20261130+37(((67a+b)67+h)67+w)+K$。另有基于不同方向、不同停点的混合初始化 |
| 初筛与精修 | 最多 32 步，前六名，再按 [comm_grid.py](../../replay/origins/mis/comm_grid.py) 里的 500 步上限精修 | 初筛 24 轮，前八名，初次局部修正的外层上限 240、内层 48，见[预算](../../replay/origins/mis/independent/mis_options.m) |
| 共同对照 | 有可动第二层时再加入静止相位并令移动层相位因子全为一 | 采用相同的可行初值原则，初相与数值步骤独立 |

[Python 初相](../../replay/origins/mis/communication.py)和 [MATLAB 初相](../../replay/origins/mis/independent/mis_screen.m)都令第一个起点朝向第一条方向。两套初筛都含有结构化起点，不能把所有起点视为同分布样本。采用两种阵轴、加入控制并去重后得到 859 项，其中静止 127 项。每种语言合计 5,154,000 个筛选起点，另计续算。38 项 MATLAB 复查含 30 个初次停止未过的样本和 8 个对照。Python 对 41 个主设置和 7 个扩展设置追加了检查和搜索。扩展的 12 × 12 网格没有混入本表。

`selected_source` 与 `stationary_source` 记录每行最后选中的解的来源。两种方向可解析处理时优先使用解析解。其余设置按共用的局部证据筛选，MATLAB 候选超过 Python 候选 $10^{-8}$ 以上或后者未通过检查时选前者。程序对动态、静止两边应用同一规则。局部证据不保证全局最优。

## 图 7

第一层 **2 行 1 列**，第二层 1 × 1，四位用户在 −60°、−20°、20°、60°。图的方位角横轴为 −90° 至 90°，步长 0.25°。721 个绘图角中仅四个是优化方向。旧配置表首行用 1 行 2 列配另一套阵轴。按当前方向定义，主图取 `bank_view=rows` 的转置形状。另以 `axis-control` 保留 1 行 2 列。后者把正负角合并成两条方向。

[主图](../../replay/origins/mis/figures/comm-07.svg) · [主表](../../replay/origins/mis/figures/comm-07.csv) · [阵轴对照](../../replay/origins/mis/figures/comm-07-axis.svg) · [对照表](../../replay/origins/mis/figures/comm-07-axis.csv)

## 图 8

同一批四人和 721 个绘图角。第一层 2 × 2，第二层 1 × 1，共四个位置。按用户方位角递增，以一为起点，原刊给出 4、3、3、4。新算例选用 3、3、4、4。代码里的 `schedule` 则从零开始，报告中会看到 2、2、3、3。用户分组改变会影响可达值。在固定分组与自由分组下分别求解才能测量差异。

[图](../../replay/origins/mis/figures/comm-08.svg) · [数表](../../replay/origins/mis/figures/comm-08.csv) · [四个单元的可达界](../../replay/origins/mis/communication-theory/FOUR_CELLS.md)

## 图 9

第一层边长 $d\in\{6,8,10\}$，用户数 $K\in\{8,16,32\}$。第二层 $h,w$ 各自从 1 取到 $d$，共有 $3(6^2+8^2+10^2)=600$ 行。比较时以同一第一层的静止阵面为分母。每个面板右下角两层完全重合，共 9 个静止等价点。其余 591 个点在第一层之外增加了硬件。

[热图](../../replay/origins/mis/figures/comm-09.svg) · [尺寸与比值](../../replay/origins/mis/figures/comm-09.csv)

## 图 10

$K$ 同图 9。按总单元数 $d^2$ 约束，$d\in\{8,10,12\}$，$r=0,\ldots,d/2$。`split=1` 取第一层 $d\times(d-r)$，第二层 $2r\times(d/2)$。`split=2` 同时转置两层。这保证 $d(d-r)+2r(d/2)=d^2$。图上移动层单元数为 $rd$。108 行中有 72 个真正可动的配置。`square_control` 和 `square_ceiling` 才是同总量方阵的求解值和上界。按主图的选解规则，72 个中 59 个超过数值解，50 个超过上界。独立 MATLAB 单支的计数另外保留。

[图](../../replay/origins/mis/figures/comm-10.svg) · [两种分母](../../replay/origins/mis/figures/comm-10.csv) · [仅 MATLAB](../../replay/origins/mis/independent/README.md)

## 图 11

$K=2,4,\ldots,16$，第一层为 1 × 64 或 8 × 8，第二层分别为单行 36、16、4 个单元或边长 6、4、2 的方阵。每档用户数有 6 种组合。36 个单元的两种形状对应 29 或 9 个停点。按序服务的路径开销属于[另一组约束](../../replay/origins/mis/travel/README.md)。此前未完成的历史任务和本次独立求解的统计口径分开。

[图](../../replay/origins/mis/figures/comm-11.svg) · [48 组设置](../../replay/origins/mis/figures/comm-11.csv) · [双方向对照](../../replay/origins/mis/independent/balanced.csv)

### 怎样改设置

从仓库根目录运行 `python -B parameters/communication/index.py`。核查程序从整数尺寸重建扫描，读入已发布的配置表、求解分组和绘图表。要做新实验，请在副本中同步修改 `axes` 的几何和 [fresh_links.py](../../replay/origins/mis/regenerate/fresh_links.py) 的分组。修改入射或出射方向要同时检查 [Downlink](../../replay/origins/mis/communication.py)、[MATLAB 阵列定义](../../replay/origins/mis/independent/mis_layout.m)、独立场复核及静止上界。若存在用户不能共享位置等限制，逐用户独立取最佳停点的步骤也必须改动。
