# 从仿真输入重算图 3–20

[English](README.md) · [模型与来源](../PROVENANCE.md) · [原有复核入口](../GUIDE.zh.md)

这里的 `regenerate.py` 会重新求解阵元位置和波束。只用 [inputs](../inputs/) 下的 `geometry.json`、`fields-00.json` 和 `fields-25.json` 三份数值输入。主图使用其中编号 0–49 的仿真布局，每组共用 10 次散射。图 19、20 另用每组 1,000 次新散射检验。没有读入旧位置、历史最优波束、网格入选集合或参考图的数值。

如果只想快速核对已经发布的数据，可分别在上级目录运行 `curves.py`，在 `fullgrid` 目录运行 `fullgrid_report.py`。两者会用已有记录汇总曲线。下列流程才从参数、布局和散射重新运行优化。

## 先运行一个物理设置或一对图

使用 Python 3.12 和[根目录指定的依赖](../../../requirements.txt)，在本目录执行。下例按 Windows PowerShell 编写。小矩阵很多，建议限制 BLAS 线程。每次运行都给出一个新目录，已有目录会被拒绝。

```powershell
$env:OMP_NUM_THREADS = "1"
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
python -B test_regeneration.py
python -B regenerate.py --key p-100-30 --output point
python -B regenerate.py --figures 3 4 --output convergence
python -B compare_figures.py convergence
python -B audit_endpoints.py convergence
```

`p-100-30` 表示莱斯因子线性值 100、功率 30 dBm 的共享设置。这里的联合位置优化会使用**同一次运行**中逐阵元更新第一次达到停止条件的位置，并加入确定性的间距起点。计入最终曲线的阵列如果未通过一阶检验，就进入二阶信赖域复核。仍有缺口的 MRT 布局继续求解接触约束方程。若仍无法核验，流程停止并保留已有记录。

`--key` 只生成该设置的求解记录。要复算图 5、6 的完整功率图和逐信道固定波束对照，在原仓库的本目录运行

```powershell
python -B regenerate.py --figures 5 6 --output power_run
python -B compare_figures.py power_run
python -B audit_endpoints.py power_run
```

`compare_figures.py` 要求 `--figures` 或 `--pilot` 至少生成一张完整图。单点可以直接用 `python -B audit_endpoints.py point`。请查看输出中的 `changed`、`different_stopping_indices`，有网格时另查 `deployment_changes` 等计数。程序正常退出仍可能有终态差异。数值容差和文件逐字节相同也应分开报告。

## 在没有旧结果的目录里运行

可选的 `make_snapshot.py` 按清单复制模型、求解器、C 源码、MATLAB 系数生成器和三份数值输入，并核验输入摘要。不会复制比对脚本、旧结果或论文图。计算结束后可从原仓库单独比对。

```powershell
python -B make_snapshot.py "$HOME\ma_clean"
python -B "$HOME\ma_clean\origins\ma\regeneration\regenerate.py" --figures 3 4 --output clean_chart
python -B compare_figures.py clean_chart
```

全部计算和绘图完成后才生成 `complete.json`，其中记录设置、版本和各文件摘要。若运行中断，请保留未完成目录供诊断，随后另建全新目录。

## 选图与输出

```powershell
python -B regenerate.py --figures 3 5 7 9 11 13 17 --output figures_03_18
```

同一张 SVG 中的图会一起生成。上面的命令覆盖图 3–18。其 CSV 在 `curves`，图在 `plots`。图 19、20 分别生成到 `fullgrid`。

| 图号 | 图文件 | 复算内容 |
|---|---|---|
| 3、4 | `convergence.svg` | 600 次真实迭代、子问题下界、统计目标、数值仿真速率 |
| 5、6 | `power.svg` | 不同发射功率下的移动和固定阵列，横轴 dBm |
| 7、8 | `factor.svg` | 不同莱斯因子，横轴 dB |
| 9、10 | `area.svg` | 移动区域与对应初始间距，单位为波长 |
| 11、12 | `users.svg` | 不同用户数，统一固定阵列 MRT 的逐时隙功率规则 |
| 13–16 | `spatial.svg` | 600 次迭代中的独立、Bessel、sinc 三种散射 |
| 17、18 | `position.svg` | 用户位置估计误差以米计，阵元执行误差以波长计 |
| 19、20 | `fig19.svg`、`fig20.svg` | 各分辨率全网格搜索，另列原 10 次与新 1,000 次散射结果 |

## 实际执行全网格搜索

图 19、20 需要支持 AVX2 的 x86-64 处理器。请用仓库内的 [sets.c](../../../strict/validation/two-timescale-ma-20261229/sets/sets.c) 在本机编译动态库，关闭浮点乘加收缩和快速数学优化。Linux 命令见[英文说明](README.md)。若在 Windows 上已配置 x64 版 Clang 和相应工具链，可在本目录用以下命令。

```powershell
clang -O3 -mavx2 -ffp-contract=off -fno-fast-math -shared ../../../strict/validation/two-timescale-ma-20261229/sets/sets.c -o sets_local.dll
python -B regenerate.py --pilot --library .\sets_local.dll --output pilot
python -B compare_figures.py pilot
python -B regenerate.py --library .\sets_local.dll --output all_primary
```

小型试验 `--pilot` 会计算四个共享或接触难点设置，完整生成图 3、4，同时执行图 17 的前十个非零误差水平、图 18 的两组执行器保护扫描，以及两种阵元数下所有 50 组布局的 4×4 全网格。最后一条命令覆盖 100 个不同物理设置与 26 种离散网格，耗时主要在六阵元高密网格和 600 次完整迭代。

主表还包含独立的 MATLAB 统计系数核查。若要重做这七个跨语言诊断列，在本目录用启用 JVM 的 MATLAB R2022b 执行下列两句。输出仅为用输入几何计算的相位、增益和网格坐标。

```matlab
addpath('../fullgrid')
prepare_fullgrid('coefficients')
```

再回到 PowerShell 计算两组独立系数下的完整网格。

```powershell
python -B regenerate.py --library .\sets_local.dll --fields coefficients --output paired
python -B compare_figures.py paired
python -B audit_endpoints.py paired
```

若不指定 `--fields`，这七列留空。主图数据仍由全网格搜索和信道仿真给出。原有局部网格候选、嵌套网格控制、两种连续基线都在本次运行中重做。`--skip-order` 可以略过额外的 D=3 排列选择实验，主图不变。

## 数值与解释边界

- 固定端逐个时隙比较可行的 MRT 功率和完整波束候选，同时保留非负注水 ZF。连续位置和完整波束都是局部优化，不能据此认定全局最优。
- 图 17 在有误差的位置观测上重新设计，再回到真实仿真位置评分。图 18 给边界预留 0.05 个波长，设计最小间距取 `0.5 + 2√2 × 0.05` 个波长。主图采用受保护位置的仿真速率。
- 全网格先按统计目标和[既定近并列顺序](../fullgrid/METHOD.md)选取集合，再按站点编号排序评分。新散射不参与选位。单独的排列实验用原 10 次散射检查样本内挑选偏差。
- `compare_figures.py` 只在生成完成后读取旧的数值仿真表。逐列采用 `1e-6` 绝对容差，并另报 SVG 文件是否逐字节相同。各主曲线的标准误以布局均值为样本。`audit_endpoints.py` 比较停止下标、坐标、目标、速率、严格最大乘积摘要和实际部署集合。不同平台可能改变局部活跃约束或极接近的并列顺序。比对结果不会反馈给优化过程。

## 实际复算结果

详见[本轮核验记录](verification.json)。代表算例使用公开入口并运行了 5 个测试。全量复算按同一套函数拆分执行。每次 Python 计算先创建仅含 43 份程序文件与 3 份 JSON 输入的目录，并在运行时阻止读取原参考目录。网格还使用本机编译库及新生成的 MATLAB 统计系数。汇总只用本轮输出，最后一个独立任务才读取旧表和终态进行比较。19 个通过的任务含准备与比对共约 45 分钟，未计排队时间。

| 项目 | 结果 |
|---|---|
| 图 3–20 主表 | 29,628 行共 55,756 个数值项通过 `1e-6` 绝对容差 |
| 图文件 | 9 张主 SVG 与 1 张补充排列 SVG 逐字节相同 |
| 逐阵元算法 | 10,000 组终态与首次停止下标一致 |
| 联合位置优化 | 9,700 组终态一致，含信赖域与接触方程各修复 3 组 |
| 全网格 | 5,200 个波束与系数组合的实际部署、严格最大解和精确乘积摘要一致 |

只有图 17 的 CSV 不是逐字节相同。误差水平改成每 10 个一组，原分组为每 25 或 50 个。均值或标准误的最大差异为 `1.42e-14` bit/s/Hz。八阵元的三个空间相关性设置只需要迭代轨迹，所以联合终态少 300 组。上述核验说明声明设置下的计算可复现，不能据此推断连续算法已获全局最优。
