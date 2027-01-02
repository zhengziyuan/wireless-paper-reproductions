# 75 个图号是怎样重新算出来的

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
- **可移动天线。** 只提供三份数值输入，50 个慢布局各有 10 次配对散射。主图 18 个图号共用 9 张图，55,756 个数值中，图 17 表的最大差小于 $1.43\times10^{-14}$，9 张图完全一致。另有独立的顺序实验。图 19、20 穷举的是给定的网格和统计目标，另用新样本评分。
- **可旋转阵列。** 第一阶段从给定信道重算，4,088,140 个数值与 39 幅图一致。后续[合并版](../origins/isac-kkt/regeneration/combined/GUIDE.zh.md)从新求出的状态继续，按 39,000 个终态独立复评 706 个图点的均值和标准误。早期绘图源码有一处角度轴文字改动，核对历史摘要时只恢复该标签。
- **滑动通信。** 每种语言各对 859 个布局独立求解，每个布局 6,000 个起点。两者分别和各自的记录比。图 7 的阵轴对照使 5 个图号共有 6 对图表。
- **滑动感知。** 图 2、3、5、6 按 188 块扩展两套增益的全部起点。一个块的分贝换算有一个浮点间隔的差别。图 4 从指定的第 851 个起点复算，不重选起点。图 7–16 的[程序约定](../origins/mis/regenerate/sweep-checks.json)单列，644 条记录中，MATLAB 的 32 行需恢复单元素维度，15 项曲率得分只差分贝换算。24 个结果文件一致。图 15、16 还从几何单独求解两段传播模型，再接入旧程序对照。

**结论范围。** 文件一致只描述指定环境和规定输入下的复现。换硬件、数学库、随机样本或预算时，应比较约束、逐样本成绩和统计波动。[图形坐标核对](proof_geometry.py)独立检查图与数表的对应关系。[完整证据](README.md)区分可行性、局部停止、双语言和发表图读数。

## 卫星热点覆盖

| 图 | 数表 | 从什么算起 | 计算记录 |
|---|---|---|---|
| [2　交替优化的迭代轨迹](../origins/hotspot/figures/fig02.svg) | [数据](../origins/hotspot/figures/fig02.csv) | [逐信道重新求解](../origins/hotspot/replicate/independent/README.md) | [核对](../origins/hotspot/replicate/independent/comparison.csv) |
| [3　运行时间](../origins/hotspot/figures/fig03.svg) | [数据](../origins/hotspot/figures/fig03.csv) | [重新计时，保留两次实测](../origins/hotspot/replicate/independent/README.md) | [核对](../origins/hotspot/replicate/independent/comparison.csv) |
| [4　用户数与和速率](../origins/hotspot/figures/fig04.svg) | [数据](../origins/hotspot/figures/fig04.csv) | [逐信道重新求解](../origins/hotspot/replicate/independent/README.md) | [核对](../origins/hotspot/replicate/independent/comparison.csv) |
| [5　和速率的分布](../origins/hotspot/figures/fig05.svg) | [数据](../origins/hotspot/figures/fig05.csv) | [逐信道重新求解](../origins/hotspot/replicate/independent/README.md) | [核对](../origins/hotspot/replicate/independent/comparison.csv) |
| [6　各用户平均速率](../origins/hotspot/figures/fig06.svg) | [数据](../origins/hotspot/figures/fig06.csv) | [逐信道重新求解](../origins/hotspot/replicate/independent/README.md) | [核对](../origins/hotspot/replicate/independent/comparison.csv) |
| [7　各用户速率分布](../origins/hotspot/figures/fig07.svg) | [数据](../origins/hotspot/figures/fig07.csv) | [逐信道重新求解](../origins/hotspot/replicate/independent/README.md) | [核对](../origins/hotspot/replicate/independent/comparison.csv) |
| [8　莱斯因子](../origins/hotspot/figures/fig08.svg) | [数据](../origins/hotspot/figures/fig08.csv) | [逐信道重新求解](../origins/hotspot/replicate/independent/README.md) | [核对](../origins/hotspot/replicate/independent/comparison.csv) |
| [9　每个子表面的阵元数](../origins/hotspot/figures/fig09.svg) | [数据](../origins/hotspot/figures/fig09.csv) | [逐信道重新求解](../origins/hotspot/replicate/independent/README.md) | [核对](../origins/hotspot/replicate/independent/comparison.csv) |
| [10　统计信道与和速率](../origins/hotspot/figures/fig10.svg) | [数据](../origins/hotspot/figures/fig10.csv) | [分布选一次，另评 1,000 个信道](../origins/hotspot/replicate/independent/README.md) | [核对](../origins/hotspot/replicate/independent/comparison.csv) |

## 多星多 RIS

| 图 | 数表 | 从什么算起 | 计算记录 |
|---|---|---|---|
| [2　发射功率，20 dB](../origins/coop/propagation/figure-02.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [3　发射功率，0 dB](../origins/coop/propagation/figure-03.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [4　干扰门限，20 dB](../origins/coop/propagation/figure-04.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [5　干扰门限，0 dB](../origins/coop/propagation/figure-05.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [6　反射单元数，20 dB](../origins/coop/propagation/figure-06.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [7　反射单元数，0 dB](../origins/coop/propagation/figure-07.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [8　地面链路，0 dB](../origins/coop/propagation/figure-08.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [9　地面链路，10 dB](../origins/coop/propagation/figure-09.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [10　地面链路，20 dB](../origins/coop/propagation/figure-10.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [11　单星与协作的信干噪比](../origins/coop/propagation/figure-11.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [12　单星与协作的速率](../origins/coop/propagation/figure-12.svg) | [数据](../origins/coop/propagation/curves.csv) | [几何生成信道，再求功率与相位](../origins/coop/spherical/regenerate/README.md) | [核对](../origins/coop/spherical/regenerate/summary.json) |
| [13　墙钟与 CPU 时间，10/9 dB](../origins/coop/clock9/figure-13.svg) | [数据](../origins/coop/clock9/clock-summary.csv) | [10/9 dB，逐组实测墙钟与 CPU 时间](../origins/coop/clock9/README.md) | [核对](../origins/coop/clock9/clocks.json) |

## 可移动天线

| 图 | 数表 | 从什么算起 | 计算记录 |
|---|---|---|---|
| [3　MRT 收敛](../origins/ma/plots/convergence.svg) | [数据](../origins/ma/curves/fig03.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [4　ZF 收敛](../origins/ma/plots/convergence.svg) | [数据](../origins/ma/curves/fig04.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [5　功率，强视距](../origins/ma/plots/power.svg) | [数据](../origins/ma/curves/fig05.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [6　功率，中等视距](../origins/ma/plots/power.svg) | [数据](../origins/ma/curves/fig06.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [7　莱斯因子，六天线](../origins/ma/plots/factor.svg) | [数据](../origins/ma/curves/fig07.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [8　莱斯因子，四天线](../origins/ma/plots/factor.svg) | [数据](../origins/ma/curves/fig08.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [9　移动范围，六天线](../origins/ma/plots/area.svg) | [数据](../origins/ma/curves/fig09.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [10　移动范围，四天线](../origins/ma/plots/area.svg) | [数据](../origins/ma/curves/fig10.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [11　用户数，强视距](../origins/ma/plots/users.svg) | [数据](../origins/ma/curves/fig11.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [12　用户数，中等视距](../origins/ma/plots/users.svg) | [数据](../origins/ma/curves/fig12.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [13　空间相关，八天线 MRT](../origins/ma/plots/spatial.svg) | [数据](../origins/ma/curves/fig13.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [14　空间相关，八天线 ZF](../origins/ma/plots/spatial.svg) | [数据](../origins/ma/curves/fig14.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [15　空间相关，六天线 MRT](../origins/ma/plots/spatial.svg) | [数据](../origins/ma/curves/fig15.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [16　空间相关，六天线 ZF](../origins/ma/plots/spatial.svg) | [数据](../origins/ma/curves/fig16.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [17　用户位置误差](../origins/ma/plots/position.svg) | [数据](../origins/ma/curves/fig17.csv) | [重算，表格末位有差异](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [18　阵元定位误差](../origins/ma/plots/position.svg) | [数据](../origins/ma/curves/fig18.csv) | [慢几何选位，配对衰落评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [19　网格搜索，四天线](../origins/ma/fullgrid/fig19.svg) | [数据](../origins/ma/fullgrid/fig19.csv) | [穷举网格，另用新样本评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |
| [20　网格搜索，六天线](../origins/ma/fullgrid/fig20.svg) | [数据](../origins/ma/fullgrid/fig20.csv) | [穷举网格，另用新样本评分](../origins/ma/regeneration/GUIDE.zh.md) | [核对](../origins/ma/regeneration/verification.json) |

## 可旋转阵列通感

| 图 | 数表 | 从什么算起 | 计算记录 |
|---|---|---|---|
| [2　效用，b = 0](../origins/isac-kkt/charts/joint-02.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [3　效用，b = 2](../origins/isac-kkt/charts/joint-03.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [4　速率，b = 0](../origins/isac-kkt/charts/joint-04.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [5　速率，b = 2](../origins/isac-kkt/charts/joint-05.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [6　方向图误差，b = 0](../origins/isac-kkt/charts/joint-06.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [7　方向图误差，b = 2](../origins/isac-kkt/charts/joint-07.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [8　基站天线数与效用](../origins/isac-kkt/charts/joint-08.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [9　基站天线数与速率](../origins/isac-kkt/charts/joint-09.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [10　基站天线数与方向图误差](../origins/isac-kkt/charts/joint-10.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [11　用户数与效用](../origins/isac-kkt/charts/joint-11.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [12　用户数与速率](../origins/isac-kkt/charts/joint-12.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [13　用户数与方向图误差](../origins/isac-kkt/charts/joint-13.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [14　旋转范围与效用](../origins/isac-kkt/charts/joint-14.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [15　旋转范围与速率](../origins/isac-kkt/charts/joint-15.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [16　旋转范围与方向图误差](../origins/isac-kkt/charts/joint-16.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |
| [17　速率与方向图误差](../origins/isac-kkt/charts/joint-17.svg) | [数据](../origins/isac-kkt/coordinates.csv) | [从信道联合求解，按同一状态评三项指标](../origins/isac-kkt/regeneration/independent/README.md) | [核对](../origins/isac-kkt/regeneration/independent/validation.json) |

## 滑动超表面通信

| 图 | 数表 | 从什么算起 | 计算记录 |
|---|---|---|---|
| [7　双单元方向图](../origins/mis/figures/comm-07.svg) | [数据](../origins/mis/figures/comm-07.csv) | [两种语言分别搜索，逐项对照各自记录](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/link-checks.json) |
| [8　四单元方向图](../origins/mis/figures/comm-08.svg) | [数据](../origins/mis/figures/comm-08.csv) | [两种语言分别搜索，逐项对照各自记录](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/link-checks.json) |
| [9　矩形阵面热图](../origins/mis/figures/comm-09.svg) | [数据](../origins/mis/figures/comm-09.csv) | [两种语言分别搜索，逐项对照各自记录](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/link-checks.json) |
| [10　两层单元的分配](../origins/mis/figures/comm-10.svg) | [数据](../origins/mis/figures/comm-10.csv) | [两种语言分别搜索，逐项对照各自记录](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/link-checks.json) |
| [11　用户数与最差信噪比](../origins/mis/figures/comm-11.svg) | [数据](../origins/mis/figures/comm-11.csv) | [两种语言分别搜索，逐项对照各自记录](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/link-checks.json) |

## 滑动超表面感知

| 图 | 数表 | 从什么算起 | 计算记录 |
|---|---|---|---|
| [2　闭式方向图](../origins/mis/figures/echo-02-recovered.svg) | [数据](../origins/mis/figures/echo-02.csv) | [同一批初相，两种增益分别重算](../origins/mis/regenerate/independent-echo/README.md) | [核对](../origins/mis/regenerate/independent-echo/summary.json) |
| [3　优化方向图](../origins/mis/figures/echo-03-recovered.svg) | [数据](../origins/mis/figures/echo-03.csv) | [同一批初相，两种增益分别重算](../origins/mis/regenerate/independent-echo/README.md) | [核对](../origins/mis/regenerate/independent-echo/summary.json) |
| [4　峰值旁瓣比](../origins/mis/figures/echo-04.svg) | [数据](../origins/mis/figures/echo-04.csv) | [指定第 851 个初值，重算连续角域](../origins/mis/regenerate/SECTOR.md) | [核对](../origins/mis/regenerate/scope.json) |
| [5　迭代与信干噪比](../origins/mis/figures/echo-05.svg) | [数据](../origins/mis/figures/echo-05.csv) | [同一批初相，两种增益分别重算](../origins/mis/regenerate/independent-echo/README.md) | [核对](../origins/mis/regenerate/independent-echo/summary.json) |
| [6　公平约束违反量](../origins/mis/figures/echo-06.svg) | [数据](../origins/mis/figures/echo-06.csv) | [同一批初相，两种增益分别重算](../origins/mis/regenerate/independent-echo/README.md) | [核对](../origins/mis/regenerate/independent-echo/summary.json) |
| [7　功率与优化结果](../origins/mis/figures/echo-07.svg) | [数据](../origins/mis/figures/echo-07.csv) | [按设置复算两个增益，合并同几何的功率点](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/sweep-checks.json) |
| [8　功率与闭式解](../origins/mis/figures/echo-08.svg) | [数据](../origins/mis/figures/echo-08.csv) | [按设置复算两个增益，合并同几何的功率点](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/sweep-checks.json) |
| [9　固定位置数下的阵面尺寸](../origins/mis/figures/echo-09.svg) | [数据](../origins/mis/figures/echo-09.csv) | [按设置复算两个增益，合并同几何的功率点](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/sweep-checks.json) |
| [10　固定位置数下的闭式解](../origins/mis/figures/echo-10.svg) | [数据](../origins/mis/figures/echo-10.csv) | [按设置复算两个增益，合并同几何的功率点](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/sweep-checks.json) |
| [11　第一层宽度，数值优化，第二层边长 8–10](../origins/mis/figures/echo-11.svg) | [数据](../origins/mis/figures/echo-11.csv) | [按设置复算两个增益，合并同几何的功率点](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/sweep-checks.json) |
| [12　第一层宽度，数值优化，第二层边长 5–7](../origins/mis/figures/echo-12.svg) | [数据](../origins/mis/figures/echo-12.csv) | [按设置复算两个增益，合并同几何的功率点](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/sweep-checks.json) |
| [13　目标数与优化结果](../origins/mis/figures/echo-13.svg) | [数据](../origins/mis/figures/echo-13.csv) | [按设置复算两个增益，合并同几何的功率点](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/sweep-checks.json) |
| [14　目标数与闭式解](../origins/mis/figures/echo-14.svg) | [数据](../origins/mis/figures/echo-14.csv) | [按设置复算两个增益，合并同几何的功率点](../origins/mis/regenerate/README.md) | [核对](../origins/mis/regenerate/sweep-checks.json) |
| [15　按两段距离展开入射与出射的功率扫描](../origins/mis/illumination/physical-15.svg) | [数据](../origins/mis/illumination/comparison.csv) | [两段距离、量化搜索和两层滑动，求解后再配对](../origins/mis/illumination/README.md) | [核对](../origins/mis/illumination/regeneration.json) |
| [16　按两段距离展开入射与出射的目标数扫描](../origins/mis/illumination/physical-16.svg) | [数据](../origins/mis/illumination/comparison.csv) | [两段距离、量化搜索和两层滑动，求解后再配对](../origins/mis/illumination/README.md) | [核对](../origins/mis/illumination/regeneration.json) |
