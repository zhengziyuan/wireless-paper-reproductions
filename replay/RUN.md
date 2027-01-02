# 六篇仿真怎样复算 · Running the simulations

[图与数表](coverage/GALLERY.md) · [逐项清单](ISSUES.zh.md) · [实现勘误与算法](CORRECTIONS.zh.md) · [分项验证](coverage/README.md) · [MATLAB](MATLAB.md)

以下命令从仓库根目录执行。使用 Python 3.12。首次安装需要联网或本地软件包，之后检查和出图只读本仓库文件。计算时间和浮点轨迹可能受 CPU、线程数和数值库影响。完整检查时建议把 OpenBLAS、MKL 和 OpenMP 的线程数都设成 1。单例入口会在自己的进程中设置这些变量。

```sh
python -m pip install -r replay/requirements.txt
python -B replay/verify.py --files-only
```

重算角域协方差、功率锥规划或早期高精度对照时，额外安装以下依赖。主图数值核对、版本比较和标准验证只需各自注明的基础环境。编译 C 接口和运行 MATLAB 另需相应工具。

```sh
python -m pip install -r replay/requirements-solve.txt
```

少数历史读数提取工具另用 pypdf 或 Pillow，本机相应版本为 6.21.4 与 13.0.0。它们只供有权使用对应原件的人自行校对旧读数，原件不随仓库分发。复算与数值出图无需这些原件。部分从头求解程序会从同一仓库根目录的 `strict/` 读取已开源模型，请保留仓库的目录结构。

[版本对照](VERSIONS.zh.md)列出一组可直接比较的例子，解释哪些前后变化来自错误修正，哪些还增加了计算量或改变了目标。[数学推导](THEORY.zh.md)从阵面和信道出发，标出每篇的程序入口。

[75 个图号的重算记录](coverage/RECOMPUTED.zh.md)将图号、输入、计算入口和本机完成的比对放在一起。执行 `python -B replay/coverage/rebuilds.py --paper cooperative-satcom --figure 11` 可查多星图 11。这一步只复核记录。

## 把一个问题追到数值

在本地打开 `replay/coverage/changes.html`。按论文和图号筛选，或在地址末尾加 `#C-01` 查看多星中用户列索引的核对。标题下方分别说明问题、处理算法和核查边界。相关图提供场景背景，具体分支请查链接中的计算依据。可在命令行复核 [CSV](coverage/findings.csv)、[清单](ISSUES.zh.md)和交互版是否一致。

~~~sh
python -B replay/coverage/findings.py --paper cooperative-satcom --search C-01
python -B replay/coverage/findings.py --category 原程序错误
~~~

## 先出图

[redraw.py](redraw.py) 调用每篇论文的图表生成函数。输入包括已保存的设计、统计量、样本结果与计时记录。新建输出目录，保留各图对应的 CSV 表。脚本在生成后再与发行文件核对。省略 `--output` 就只在内存中重画和比较。指定目录需尚不存在并位于 `replay` 外面，避免覆盖已有工作。不同论文的同名模块在单独进程内运行。

```sh
python -B replay/redraw.py --paper hotspot-satcom --figure 10 --output fresh-fig10
python -B replay/redraw.py --output fresh-figures
python -B replay/redraw.py --updates --output fresh-comparisons
```

第一条命令输出 `fresh-fig10/figures/fig10.svg`、`fig10.csv`、`statistical-pairs.csv` 和一份 `index.json`。第二条命令按论文标识分目录写出 75 个仿真图号。可移动天线会在一张图中并列若干个图号。多星图 4、5 同时输出原主图和相位精修的配对图。滑动超表面通信另给图 7 的阵轴对照，感知另给归一化功率图和线性残差曲线。感知图 15、16 会同时输出按两段距离展开的主图和程序符号对照。旋转阵列默认输出首次联合选择的图。每篇的 `index.json` 包含文件路径、字节数、摘要与逐字节核对结果。计时图采用本次实际记录的时间，换机重算会变。

出图函数运行期间，Python 文件打开检查会拒绝访问 SVG、EPS、PDF、FIG 和常见位图。即使绘图函数捕获异常，检查仍会报错。这样可以发现误把已有图当输入的回归。文件检查只覆盖 Python 报告的打开操作，不能监测原生库的直接文件读取，也不能代替独立求解。所有图完成后，程序再读发行文件作比对。导出的 `index.json` 记录 `python_graphics_opens_during_generation`，另有[三项检查](test_redraw_inputs.py)。

第三条命令在同一目录树中另存改进实验。用 `--updates --paper cooperative-satcom --figure 11` 可将范围缩到多星图 11，依次看到旧相位、精修、等额候选与上下界对照。也可用 `--updates --paper rotatable-isac --figure 4` 比较首次选择、跨设置转用和同侧联动更新，或用 `--updates --paper mis-sensing --figure 16` 查看两段球面传播和增益假设。带 `--updates` 时，索引的 `source` 列区分本次生成的图表 `generated` 和随图另附的已有数值表 `supplied table`。只需要核查发行状态时可省略输出目录。

Run the first two examples to regenerate the main charts from computational states. The third adds revised controls and selected sensitivity studies. Use `index.json` to identify supplied tables. A comparison panel may refer to several paper figures, and its table can contain the full sweep. To solve again from input parameters, follow the study-specific commands below.

**本版在本机的核对结果。** 对全体 75 个仿真图号运行 `--updates` 时，六篇的合计输出为 290 份新生成图表文件和 60 份原样随附的数表。每份文件都与对应发行文件逐字节相同。原样附带的表在导出清单中标成 `supplied table`。它们是绘图依据，不能算作新求解。各机浮点细节、字体和平台可能不同，逐字节相同只描述本次结果。

| 论文 | 仿真图号 | 生成的文件 | 随附数表 |
|---|---:|---:|---:|
| 卫星热点 | 9 | 50 | 13 |
| 多星多 RIS | 12 | 44 | 11 |
| 双时间尺度可移动天线 | 18 | 37 | 3 |
| 可旋转阵列通感 | 16 | 66 | 13 |
| 滑动超表面通信 | 5 | 21 | 9 |
| 滑动超表面感知 | 15 | 72 | 11 |

初次合并绘图入口时，可转阵列的两对同名模块 `scope`、`records` 互相覆盖，程序报错并停止。现在按包选择各自的模块，并在离开时还原。新增[异常退出检查](test_redraw_inputs.py)验证导入状态恢复。此修订只影响绘图入口。[从原始输入开始的求解](coverage/RECOMPUTED.zh.md)另有记录。

## 再自己解一个例子

**在新目录中独立求解。** [独立示例](EXAMPLES.md)按文件清单为每篇新建一个目录，只复制本地求解脚本和必要的初始数据。多星多 RIS 的示例只有 17 份 Python 文件。输出含逐用户 SINR 和本次实际读取的依赖。以下两条分别运行单篇和六篇。

~~~sh
python -B replay/independent_examples.py --paper cooperative-satcom --output fresh-satellite
python -B replay/independent_examples.py --output fresh-six
~~~

[solve_one.py](solve_one.py) 读取模型和参数，为每篇选一个配置，直接运行求解器，输出 JSON。它不读 SVG、读图坐标或原论文文件。统计模拟的示例刻意采用较小的样本量，便于逐步检查。单例不估计整条曲线。传入 `--output 名称.json` 可同时保留新文件。

```sh
python -B replay/solve_one.py hotspot-satcom
python -B replay/solve_one.py cooperative-satcom
python -B replay/solve_one.py two-timescale-ma
python -B replay/solve_one.py rotatable-isac
python -B replay/solve_one.py mis-communications
python -B replay/solve_one.py mis-sensing
```

| 论文 | 示例做的计算 | 首先检查什么 |
|---|---|---|
| 多波束热点 | 从保护信道二阶矩重新算 case 13 上下界。另对图 4b 六热点的前 8 个信道做波束与反射优化，再要求每位热点用户至少 1 bit/s/Hz | 统计服务门限与瞬时和速率回答不同问题 |
| 多星协作 | 图 4 首个干扰门限，50 W、6 用户、3 个起点，末段使用球面波 | 同一方案 6 个 SINR 中的最小值 |
| 双时间尺度 | 图 5 的 30 dBm 点，前 2 组慢几何，每组 10 次衰落。先逐根移动，再联合优化天线坐标 | MRT 和 ZF 各自的物理速率与机械约束 |
| 旋转阵列 | 图 3 的 30 dBm、b=2 双转方案，独立求解 2 条信道，接着用耦合二阶步改进原终点 | 效用恒等式、约束误差和未通过的驻点条件 |
| 滑动阵面通信 | 图 8 的固定与可移动方案，分别从 6,000 个起点筛选 | 四个方向重新选择位置后的最低线性 SNR |
| 滑动阵面感知 | 九目标、25 个停点，两种噪声标度独立求解 | 最弱目标 SINR、位移与一阶残差 |

## 按论文从输入开始

若要排查某一步，先用上面的单例，再按下表进入各自的子目录。下列命令以该行目录为工作目录。完整流程可能持续数小时，先用小例子核对环境和参数。每篇说明都列出了完整范围、分段方法和不同于快速示例的正式预算。请保留各次运行的设置、随机流与失败记录。

| 目录和完整说明 | 首先可运行 | 扩大范围时要保留什么 |
|---|---|---|
| [hotspot/replicate](origins/hotspot/replicate/README.md) | `python -B run.py new example` | 图 2–9 的逐信道波束和反射相位，图 10 的 +3 dB 对照及统一门限。另见[表 I 的 LoS 实验](../fig10/README.md) |
| [coop/propagation](origins/coop/propagation/README.md) | `python -B wave_solve.py --profile sphere --case 35` | 各卫星功率、泄漏和六个用户的最弱 SINR。计时来自本机实测，固定线程数后另报 |
| [coop/guarded](origins/coop/guarded/README.md) | `python -B run_prices.py --out fresh` | 从 21 个源文件生成图 2–12。遇到零边际先回退试探目标。[原版独立复算](origins/coop/regeneration/README.md)保留原先的 18 文件入口 |
| [coop/spherical/regenerate](origins/coop/spherical/regenerate/README.md) | `python -B chain.py plan` | 显示计算次序。先跑 `python -B chain.py smoke run`，再按步骤在同一新目录从卫星与阵面位置开始，跑完整球面波和配对面板搜索。只有末端比对才需已有图表 |
| [ma/regeneration](origins/ma/regeneration/README.md) | `python -B regenerate.py --key p-100-30 --output point` | 用 Python 生成信道系数，先选慢时标位置，再评估快时标波束。图 19、20 见[整网格程序](origins/ma/fullgrid/README.md)，需可编译加速库的工具链。仅网格计算可用 `--fields` 另传 MATLAB 系数逐项比较 |
| [isac-kkt](origins/isac-kkt/regeneration/README.md) | `python -B -m regeneration.rebuild --smoke 42 43 45 46` | 示例只重做候选选择。完整计算从 `regeneration.primary` 开始，联合更新后复核实际入选状态。区域约束续算另需 [Clarabel](origins/isac-kkt/sector/README.md) |
| [isac-kkt · 合并主图](origins/isac-kkt/regeneration/combined/GUIDE.zh.md) | `python -B regeneration/combined/verify.py` | 这一步只验证记录。全量重算时，后半程须接收新求出的姿态与波束，复评合并后的 39,000 个状态 |
| [mis/regenerate · 通信](origins/mis/regenerate/README.md) | `python -B fresh_links.py python pattern-run --patterns-only` | 在 MATLAB 中另解，再核对物理方向和位移。完整实验涵盖 859 个设置，另有精确解和静止上界 |
| [mis/regenerate · 感知](origins/mis/regenerate/README.md) | `python -B fresh_paths.py screen paths-run --first 0 --last 1` | 两种系数配同一组初相，分开求解。九目标的 188 组都要算完。图 4 用[连续角域流程](origins/mis/regenerate/SECTOR.md)，图 7–16 从 `fresh_sweeps.py` 开始 |
| [mis/illumination · 感知图 15、16](origins/mis/illumination/README.md) | `python -B isolated.py fresh-echo` | 从几何和相位字母表重新求解，再用 `python -B rebuild.py report fresh-echo/result compared-echo --full --check` 作独立检查、出图并对照旧设置 |

## 继续核对一个改进算法

每行在对应的研究子目录运行。计算量有较大差别，列出的命令适合先理解试验输入。写入目录使用新名字。完整批次与输入隔离检查见各自说明。

| 算法问题 | 运行目录 | 命令与范围 |
| --- | --- | --- |
| 从模型输入重算全部热点图 | [hotspot/replicate/independent](origins/hotspot/replicate/independent/README.md) | `python -B check.py --copy-code clean` 先生成最小输入集，再按文档完成 62 个阶段 |
| 间距只知道范围，能否用同一套下行命令 | [hotspot/pitch/static](origins/hotspot/pitch/static/README.md) | `python -B rerun.py fresh` 重算两种中心间距，另查只看端点漏掉的内部失败 |
| 改变面板朝向的物理影响 | [coop/mount](origins/coop/mount/README.md) | `python -B from_geometry.py new-site --states` 只读程序，解 600 组含每个受保护门限的实验 |
| 交替优化中途的功率上下界 | [coop/mount](origins/coop/mount/README.md) | `python -B stage_prices.py price-run --focus` 仅跑发现异常的 4 组，去掉 `--focus` 重解全部 696 组 |
| 把全部卫星长链路的相位改为逐单元距离 | [coop/spherical](origins/coop/spherical/README.md) | `python -B exact_tables.py --solve new-distances` 只读程序，重算图 2–12。用 `python -B solve_exact.py example --first 46 --stop 47` 单算图 4 末档 |
| 图 10 逐人与整帧等份预算的功率界 | [hotspot/risk-target](origins/hotspot/risk-target/README.md) | `python -B risk_power.py --check` 重解 108 个策略，`python -B risk_report.py` 复核数字精度与配对增益 | 
| 连续相位匹配波束的胜负与比值 | [coop/spherical/pool/finish/matching-bound/interval](origins/coop/spherical/pool/finish/matching-bound/interval/README.md) | `python -B verify_mr.py` 逐项检验整数界，随后用 `python -B ratios.py` 重建增益区间 |
| 图 11、12，逐起点核对匹配相位停止条件 | [coop/spherical/pool/finish/matching-bound/continuation](origins/coop/spherical/pool/finish/matching-bound/continuation/README.md) | `python -B test_sign_resume.py` 先做单元检查，`python -B analyze_stop.py` 复核 360 个起点及 46 次接续。重算命令另列在该目录 |
| 检查面板和链路的净空 | [coop/elevated](origins/coop/elevated/README.md) | `python -B check.py --copy-code minimal` 后运行 `python -B minimal/elevated/deploy.py solved`。用 `python -B check.py --run solved --dense --save compared` 独立复评 |
| 迫零遍历速率与位置 | [ma/inverse](origins/ma/inverse/README.md) | `python -B rebuild_positions.py all ../new-placement` 重算两个起点族、上界和八策略比较。仅试一个用户布局可用 `python -B start_search.py trial` |
| 离散换位和连续孔径上界 | [ma/inverse/aperture](origins/ma/inverse/aperture/README.md) | `python -B exchange_limit.py --solve` 重新检查位置交换何时不再改善。孔径上界和已存位置由 `python -B checks.py` 检查 |
| 不同发射功率与权重之间的转用 | [isac-kkt/receiving](origins/isac-kkt/receiving/README.md) | `python -B rebuild.py independent --first 0 --stop 1` 从已选状态重算首组。后续[多轮实验](origins/isac-kkt/receiving/rounds/README.md)另列 |
| 将两个采样方向扩展为两块角域 | [isac-kkt/sector](origins/isac-kkt/sector/README.md) | `python -B fresh_windows.py solve first-sector --first 0 --stop 10` 固定姿态和相位，对十条信道先作协方差搜索，再做非负余量检查 |
| 改变反射面桥径方向约定 | [isac-kkt/bridge](origins/isac-kkt/bridge/README.md) | `python -B bridge_results.py` 按三套相位约定核验双径可见性与实际物理量。补充起点由 `python -B bridge_sensitivity.py` 检查 |
| 角度和局部波束联动更新 | [isac-kkt/receiving/coupled](origins/isac-kkt/receiving/coupled/RUN.md) | `python -B verify.py` 检查通过与未采用的候选，重优化另见该目录的运行说明 |
| 一份行程下移动对静止有多少可证收益 | [mis/travel/joint/interval](origins/mis/travel/joint/interval/README.md) | `python -B prove.py` 验证三图中按行程联合选相的可行下界和静止上界。用 `--pilot` 可先跑小例 |
| 有限比特板与滑动方案谁占优 | [mis/illumination/ceiling](origins/mis/illumination/ceiling/README.md) | `python -B certify.py replay` 逐项检验界，再用 `python -B reverse.py` 核对反向比较 |
| 六目标的停点干扰能否改变排序 | [ceiling/priced](origins/mis/illumination/ceiling/priced/README.md) | `python -B prove.py replay` 重算全部指派和连续相位界，`python -B actual.py` 回代正式指令 |
| 每种硬件优势至少多少 | [ceiling/comparison](origins/mis/illumination/ceiling/comparison/README.md) | `python -B joint_evidence.py` 对三种传播版本分别合并，按整数比值核对 144 项并复核两张图 |

## 扩大样本或优化预算

The following commands run individual studies under their documented conventions. Use the local `--help` for the other arguments. Several commands accept a fresh output path to store the computed states. A full study can take hours. The individual experiments are independent and do not modify the published reference states.

| Question | Command from the checkout root |
|---|---|
| What happens when all 1,000 instantaneous channels in Figure 4b are solved again? | `python -B replay/origins/hotspot/physical_sweep.py --case 11 --draws 1000` |
| Is the +3 dB target admissible for the saved case 13 interval? | `python -B replay/origins/hotspot/shared_study.py --db 20 --users 1 --profile requested` |
| How does the other beam geometry change case 13? | `python -B replay/origins/hotspot/focused_feeds.py 13 --starts 50` |
| How much rate remains with a frame risk budget? | `python -B replay/origins/hotspot/tail_study.py 12 --joint --check-gradients` |
| How are the six users served on three satellites? | `python -B replay/origins/coop/propagation/wave_solve.py --profile sphere --case 35` |
| Can we repeat the position comparison and its fixed-array controls? | `python -B replay/origins/ma/reproduce.py p-100-30 --extended` |
| What does independent joint rotation achieve before transferring other solutions? | `python -B replay/origins/isac/experiments.py 42` |
| How many distinct phase problems underlie five communication figures? | `python -B replay/origins/mis/comm_grid.py --list` |
| What if all 29 offsets of the linear arrangement are allowed? | `python -B replay/origins/mis/comm_grid.py --code 1x64-1x36-2` |
| How do the first 32 matched starts change across 30 sensing iterations? | `python -B replay/origins/mis/ensemble.py --first 0 --end 32` |
| Which actual run supplied the selected trajectory? | `python -B replay/origins/mis/trace_twin.py` |

Check each study’s numbering before comparing settings. Many scripts use zero-based indices. In particular, `focused_feeds.py 13` uses the displayed case number and `tail_study.py 12` uses its zero-based index. Several experiments start from other precalculated states of the same study, such as a stationary design, a beam solution or a prior layout. See their method pages for the corresponding inputs.

图 8、10、14 的闭式滑动方案可从[独立几何脚本](origins/mis/geometry-fields/README.md)出发。进入 `origins/mis/geometry-fields`，运行 `python -B fields.py --geometry new-geometry` 只从参数做闭式与重排计算。改为 `python -B fields.py` 则会读取其他方案的控制，逐一对照。

## 怎样复核

```sh
python -B replay/verify.py
python -B replay/verify.py --paper mis-sensing
python -B replay/coverage/proof_geometry.py
```

完整检查包括发行文件、已保存的数值状态、梯度与物理约束、汇总表、图号及主图坐标。单篇检查仍先验证整份清单。复核覆盖的具体项目、MATLAB 是否独立重跑优化、哪些只复算入选状态，分别见[验证范围](README.md)、[MATLAB 入口](MATLAB.md)和[逐图记录](coverage/README.md)。非凸算法的可行终点、一阶停止与全局最优是不同的结论。
