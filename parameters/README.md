# 六篇论文的仿真参数

[从头复算](../replay/coverage/RECOMPUTED.zh.md) · [主图与对照](../replay/coverage/GALLERY.md) · [模型与推导](../replay/THEORY.zh.md) · [改动依据](../replay/ISSUES.zh.md) · [参数检查程序](check.py) · [离线浏览器](browser/view.html)

**并排检查两组参数。** 下载仓库后在本地打开 `parameters/browser/view.html`。选择论文和图号，按字段筛选，固定一行，再选择另一行即可逐项比较。可在多星图 4 输入 `method=AP-AO x=0.06`。浏览器只在本地读取主图，筛选结果可另存为 JSON。页内链接可直接定位到图号或 CSV 行号，如 `view.html#coop/4`。GitHub 的网页预览不执行这段交互程序。

把六张表和 75 张主图打包到一个可离线阅读的 HTML 文件，可从仓库根目录执行以下命令。第一条检查分发版本，第二条写入新文件。使用 [build.py](browser/build.py) 的 `--revision` 选项可以将外部链接指向特定的 40 位提交号。

```sh
python -B parameters/browser/build.py
python -B parameters/browser/build.py --output Parameters.html
```

**先看图号，再看横轴和方案。** 点击图号查该图的参数来源、单位、备选解释及重算步骤。右列是同一版本的主图和绘图数据。参数 CSV 共 4,160 行，覆盖 75 张编号仿真图。有的行描述一条轨迹，有的描述同一条件下的一种方法，一组相位还可能产生多张图。行数不能当作独立样本量。

**例子。** [多星多 RIS 图 4](coop/README.md#图-4)的干扰预算按噪声归一化，数值 0.06 是线性量。表中同一点有不同物理假设和起点预算。找 AP-AO 的设置和变体，可以在仓库根目录执行

```sh
python -B parameters/coop/index.py --figure 4 --x 0.06 --method AP-AO
```

用 Python 3.12 标准库核对全部参数、覆盖范围和链接，无需载入优化器。

```sh
python -B parameters/check.py
```

可进一步检查单位、计时样本、等尺寸点、标度和停点。测试在内存中改动输入并验证这些改动会被识别。

```sh
python -B parameters/test_controls.py
python -B parameters/coop/test_index.py
python -B parameters/ma/test_index.py
python -B parameters/isac/test_index.py
```

**English.** Select a figure number for the parameter notes. Use the CSV for machine-readable settings, then follow the plot or numerical source on the same row. The checker reconstructs the six indexes from input records, source constants and numerical tables. It checks the assignment of rows to figures. See the [recomputation guide](../replay/coverage/RECOMPUTED.zh.md) for the actual solvers.

| 论文 | 设置表 | 行数 | 容易混用的量 |
|---|---|---:|---|
| [卫星热点覆盖](hotspot/README.md) | [CSV](hotspot/settings.csv) | 418 | 功率、门限、统计信道与时隙 |
| [多星多 RIS](coop/README.md) | [CSV](coop/settings.csv) | 1408 | 卫星配置、干扰预算、传播方向与起点 |
| [可移动天线](ma/README.md) | [CSV](ma/settings.csv) | 346 | 统计与瞬时目标、误差模型、网格间距 |
| [可旋转阵列通感](isac/README.md) | [CSV](isac/settings.csv) | 780 | 效用、速率、方向图误差与角度限制 |
| [滑动超表面通信](communication/README.md) | [CSV](communication/settings.csv) | 759 | 阵轴、硬件预算、合法停点和调度 |
| [滑动超表面感知](sensing/README.md) | [CSV](sensing/settings.csv) | 449 | 回波归一化、初值、连续角域和入射方向 |

## 卫星热点覆盖 · Satellite hotspot coverage

[设置表](hotspot/settings.csv) · [参数程序](hotspot/index.py) · [参数说明](hotspot/README.md)

| 查参数 | 图中改变的量或比较内容 | 参数行数 | 复算结果 |
|---|---|---:|---|
| [图 2](hotspot/README.md#图-2) | 交替优化的迭代轨迹 | 4 | [图](../replay/origins/hotspot/figures/fig02.svg) · [数据](../replay/origins/hotspot/figures/fig02.csv) |
| [图 3](hotspot/README.md#图-3) | 运行时间 | 36 | [图](../replay/origins/hotspot/figures/fig03.svg) · [数据](../replay/origins/hotspot/figures/fig03.csv) |
| [图 4](hotspot/README.md#图-4) | 用户数与和速率 | 72 | [图](../replay/origins/hotspot/figures/fig04.svg) · [数据](../replay/origins/hotspot/figures/fig04.csv) |
| [图 5](hotspot/README.md#图-5) | 和速率的分布 | 6 | [图](../replay/origins/hotspot/figures/fig05.svg) · [数据](../replay/origins/hotspot/figures/fig05.csv) |
| [图 6](hotspot/README.md#图-6) | 各用户平均速率 | 36 | [图](../replay/origins/hotspot/figures/fig06.svg) · [数据](../replay/origins/hotspot/figures/fig06.csv) |
| [图 7](hotspot/README.md#图-7) | 各用户速率分布 | 12 | [图](../replay/origins/hotspot/figures/fig07.svg) · [数据](../replay/origins/hotspot/figures/fig07.csv) |
| [图 8](hotspot/README.md#图-8) | 莱斯因子 | 102 | [图](../replay/origins/hotspot/figures/fig08.svg) · [数据](../replay/origins/hotspot/figures/fig08.csv) |
| [图 9](hotspot/README.md#图-9) | 每个子表面的阵元数 | 42 | [图](../replay/origins/hotspot/figures/fig09.svg) · [数据](../replay/origins/hotspot/figures/fig09.csv) |
| [图 10](hotspot/README.md#图-10) | 统计信道与和速率 | 108 | [图](../replay/origins/hotspot/figures/fig10.svg) · [数据](../replay/origins/hotspot/figures/fig10.csv) |

## 多星多 RIS · Cooperative satellite links

[设置表](coop/settings.csv) · [参数程序](coop/index.py) · [参数说明](coop/README.md)

| 查参数 | 图中改变的量或比较内容 | 参数行数 | 复算结果 |
|---|---|---:|---|
| [图 2](coop/README.md#图-2) | 发射功率，20 dB | 128 | [图](../replay/origins/coop/propagation/figure-02.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 3](coop/README.md#图-3) | 发射功率，0 dB | 152 | [图](../replay/origins/coop/propagation/figure-03.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 4](coop/README.md#图-4) | 干扰门限，20 dB | 96 | [图](../replay/origins/coop/propagation/figure-04.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 5](coop/README.md#图-5) | 干扰门限，0 dB | 96 | [图](../replay/origins/coop/propagation/figure-05.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 6](coop/README.md#图-6) | 反射单元数，20 dB | 72 | [图](../replay/origins/coop/propagation/figure-06.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 7](coop/README.md#图-7) | 反射单元数，0 dB | 72 | [图](../replay/origins/coop/propagation/figure-07.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 8](coop/README.md#图-8) | 地面链路，0 dB | 120 | [图](../replay/origins/coop/propagation/figure-08.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 9](coop/README.md#图-9) | 地面链路，10 dB | 120 | [图](../replay/origins/coop/propagation/figure-09.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 10](coop/README.md#图-10) | 地面链路，20 dB | 120 | [图](../replay/origins/coop/propagation/figure-10.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 11](coop/README.md#图-11) | 单星与协作的信干噪比 | 240 | [图](../replay/origins/coop/propagation/figure-11.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 12](coop/README.md#图-12) | 单星与协作的速率 | 144 | [图](../replay/origins/coop/propagation/figure-12.svg) · [数据](../replay/origins/coop/propagation/curves.csv) |
| [图 13](coop/README.md#图-13) | 墙钟与 CPU 时间，10/9 dB | 48 | [图](../replay/origins/coop/clock9/figure-13.svg) · [数据](../replay/origins/coop/clock9/clock-summary.csv) |

## 可移动天线 · Two-timescale placement

[设置表](ma/settings.csv) · [参数程序](ma/index.py) · [参数说明](ma/README.md)

| 查参数 | 图中改变的量或比较内容 | 参数行数 | 复算结果 |
|---|---|---:|---|
| [图 3](ma/README.md#图-3) | MRT 收敛 | 2 | [图](../replay/origins/ma/plots/convergence.svg) · [数据](../replay/origins/ma/curves/fig03.csv) |
| [图 4](ma/README.md#图-4) | ZF 收敛 | 2 | [图](../replay/origins/ma/plots/convergence.svg) · [数据](../replay/origins/ma/curves/fig04.csv) |
| [图 5](ma/README.md#图-5) | 功率，强视距 | 9 | [图](../replay/origins/ma/plots/power.svg) · [数据](../replay/origins/ma/curves/fig05.csv) |
| [图 6](ma/README.md#图-6) | 功率，中等视距 | 9 | [图](../replay/origins/ma/plots/power.svg) · [数据](../replay/origins/ma/curves/fig06.csv) |
| [图 7](ma/README.md#图-7) | 莱斯因子，六天线 | 11 | [图](../replay/origins/ma/plots/factor.svg) · [数据](../replay/origins/ma/curves/fig07.csv) |
| [图 8](ma/README.md#图-8) | 莱斯因子，四天线 | 11 | [图](../replay/origins/ma/plots/factor.svg) · [数据](../replay/origins/ma/curves/fig08.csv) |
| [图 9](ma/README.md#图-9) | 移动范围，六天线 | 18 | [图](../replay/origins/ma/plots/area.svg) · [数据](../replay/origins/ma/curves/fig09.csv) |
| [图 10](ma/README.md#图-10) | 移动范围，四天线 | 18 | [图](../replay/origins/ma/plots/area.svg) · [数据](../replay/origins/ma/curves/fig10.csv) |
| [图 11](ma/README.md#图-11) | 用户数，强视距 | 12 | [图](../replay/origins/ma/plots/users.svg) · [数据](../replay/origins/ma/curves/fig11.csv) |
| [图 12](ma/README.md#图-12) | 用户数，中等视距 | 12 | [图](../replay/origins/ma/plots/users.svg) · [数据](../replay/origins/ma/curves/fig12.csv) |
| [图 13](ma/README.md#图-13) | 空间相关，八天线 MRT | 3 | [图](../replay/origins/ma/plots/spatial.svg) · [数据](../replay/origins/ma/curves/fig13.csv) |
| [图 14](ma/README.md#图-14) | 空间相关，八天线 ZF | 3 | [图](../replay/origins/ma/plots/spatial.svg) · [数据](../replay/origins/ma/curves/fig14.csv) |
| [图 15](ma/README.md#图-15) | 空间相关，六天线 MRT | 3 | [图](../replay/origins/ma/plots/spatial.svg) · [数据](../replay/origins/ma/curves/fig15.csv) |
| [图 16](ma/README.md#图-16) | 空间相关，六天线 ZF | 3 | [图](../replay/origins/ma/plots/spatial.svg) · [数据](../replay/origins/ma/curves/fig16.csv) |
| [图 17](ma/README.md#图-17) | 用户位置误差 | 102 | [图](../replay/origins/ma/plots/position.svg) · [数据](../replay/origins/ma/curves/fig17.csv) |
| [图 18](ma/README.md#图-18) | 阵元定位误差 | 102 | [图](../replay/origins/ma/plots/position.svg) · [数据](../replay/origins/ma/curves/fig18.csv) |
| [图 19](ma/README.md#图-19) | 网格搜索，四天线 | 16 | [图](../replay/origins/ma/fullgrid/fig19.svg) · [数据](../replay/origins/ma/fullgrid/fig19.csv) |
| [图 20](ma/README.md#图-20) | 网格搜索，六天线 | 10 | [图](../replay/origins/ma/fullgrid/fig20.svg) · [数据](../replay/origins/ma/fullgrid/fig20.csv) |

## 可旋转阵列通感 · Rotatable-array ISAC

[设置表](isac/settings.csv) · [参数程序](isac/index.py) · [参数说明](isac/README.md)

| 查参数 | 图中改变的量或比较内容 | 参数行数 | 复算结果 |
|---|---|---:|---|
| [图 2](isac/README.md#图-2) | 效用，b = 0 | 30 | [图](../replay/origins/isac-kkt/charts/joint-02.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 3](isac/README.md#图-3) | 效用，b = 2 | 30 | [图](../replay/origins/isac-kkt/charts/joint-03.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 4](isac/README.md#图-4) | 速率，b = 0 | 30 | [图](../replay/origins/isac-kkt/charts/joint-04.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 5](isac/README.md#图-5) | 速率，b = 2 | 30 | [图](../replay/origins/isac-kkt/charts/joint-05.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 6](isac/README.md#图-6) | 方向图误差，b = 0 | 30 | [图](../replay/origins/isac-kkt/charts/joint-06.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 7](isac/README.md#图-7) | 方向图误差，b = 2 | 30 | [图](../replay/origins/isac-kkt/charts/joint-07.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 8](isac/README.md#图-8) | 基站天线数与效用 | 30 | [图](../replay/origins/isac-kkt/charts/joint-08.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 9](isac/README.md#图-9) | 基站天线数与速率 | 30 | [图](../replay/origins/isac-kkt/charts/joint-09.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 10](isac/README.md#图-10) | 基站天线数与方向图误差 | 30 | [图](../replay/origins/isac-kkt/charts/joint-10.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 11](isac/README.md#图-11) | 用户数与效用 | 30 | [图](../replay/origins/isac-kkt/charts/joint-11.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 12](isac/README.md#图-12) | 用户数与速率 | 30 | [图](../replay/origins/isac-kkt/charts/joint-12.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 13](isac/README.md#图-13) | 用户数与方向图误差 | 30 | [图](../replay/origins/isac-kkt/charts/joint-13.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 14](isac/README.md#图-14) | 旋转范围与效用 | 66 | [图](../replay/origins/isac-kkt/charts/joint-14.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 15](isac/README.md#图-15) | 旋转范围与速率 | 66 | [图](../replay/origins/isac-kkt/charts/joint-15.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 16](isac/README.md#图-16) | 旋转范围与方向图误差 | 66 | [图](../replay/origins/isac-kkt/charts/joint-16.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |
| [图 17](isac/README.md#图-17) | 速率与方向图误差 | 222 | [图](../replay/origins/isac-kkt/charts/joint-17.svg) · [数据](../replay/origins/isac-kkt/coordinates.csv) |

## 滑动超表面通信 · Sliding aperture for communications

[设置表](communication/settings.csv) · [参数程序](communication/index.py) · [参数说明](communication/README.md)

| 查参数 | 图中改变的量或比较内容 | 参数行数 | 复算结果 |
|---|---|---:|---|
| [图 7](communication/README.md#图-7) | 双单元方向图 | 2 | [图](../replay/origins/mis/figures/comm-07.svg) · [数据](../replay/origins/mis/figures/comm-07.csv) |
| [图 8](communication/README.md#图-8) | 四单元方向图 | 1 | [图](../replay/origins/mis/figures/comm-08.svg) · [数据](../replay/origins/mis/figures/comm-08.csv) |
| [图 9](communication/README.md#图-9) | 矩形阵面热图 | 600 | [图](../replay/origins/mis/figures/comm-09.svg) · [数据](../replay/origins/mis/figures/comm-09.csv) |
| [图 10](communication/README.md#图-10) | 两层单元的分配 | 108 | [图](../replay/origins/mis/figures/comm-10.svg) · [数据](../replay/origins/mis/figures/comm-10.csv) |
| [图 11](communication/README.md#图-11) | 用户数与最差信噪比 | 48 | [图](../replay/origins/mis/figures/comm-11.svg) · [数据](../replay/origins/mis/figures/comm-11.csv) |

## 滑动超表面感知 · Sliding aperture for sensing

[设置表](sensing/settings.csv) · [参数程序](sensing/index.py) · [参数说明](sensing/README.md)

| 查参数 | 图中改变的量或比较内容 | 参数行数 | 复算结果 |
|---|---|---:|---|
| [图 2](sensing/README.md#图-2) | 闭式方向图 | 2 | [图](../replay/origins/mis/figures/echo-02-recovered.svg) · [数据](../replay/origins/mis/figures/echo-02.csv) |
| [图 3](sensing/README.md#图-3) | 优化方向图 | 2 | [图](../replay/origins/mis/figures/echo-03-recovered.svg) · [数据](../replay/origins/mis/figures/echo-03.csv) |
| [图 4](sensing/README.md#图-4) | 峰值旁瓣比 | 1 | [图](../replay/origins/mis/figures/echo-04.svg) · [数据](../replay/origins/mis/figures/echo-04.csv) |
| [图 5](sensing/README.md#图-5) | 迭代与信干噪比 | 2 | [图](../replay/origins/mis/figures/echo-05.svg) · [数据](../replay/origins/mis/figures/echo-05.csv) |
| [图 6](sensing/README.md#图-6) | 公平约束违反量 | 2 | [图](../replay/origins/mis/figures/echo-06.svg) · [数据](../replay/origins/mis/figures/echo-06.csv) |
| [图 7](sensing/README.md#图-7) | 功率与优化结果 | 48 | [图](../replay/origins/mis/figures/echo-07.svg) · [数据](../replay/origins/mis/figures/echo-07.csv) |
| [图 8](sensing/README.md#图-8) | 功率与闭式解 | 48 | [图](../replay/origins/mis/figures/echo-08.svg) · [数据](../replay/origins/mis/figures/echo-08.csv) |
| [图 9](sensing/README.md#图-9) | 固定位置数下的阵面尺寸 | 40 | [图](../replay/origins/mis/figures/echo-09.svg) · [数据](../replay/origins/mis/figures/echo-09.csv) |
| [图 10](sensing/README.md#图-10) | 固定位置数下的闭式解 | 40 | [图](../replay/origins/mis/figures/echo-10.svg) · [数据](../replay/origins/mis/figures/echo-10.csv) |
| [图 11](sensing/README.md#图-11) | 第一层宽度，数值优化，第二层边长 8–10 | 36 | [图](../replay/origins/mis/figures/echo-11.svg) · [数据](../replay/origins/mis/figures/echo-11.csv) |
| [图 12](sensing/README.md#图-12) | 第一层宽度，数值优化，第二层边长 5–7 | 36 | [图](../replay/origins/mis/figures/echo-12.svg) · [数据](../replay/origins/mis/figures/echo-12.csv) |
| [图 13](sensing/README.md#图-13) | 目标数与优化结果 | 48 | [图](../replay/origins/mis/figures/echo-13.svg) · [数据](../replay/origins/mis/figures/echo-13.csv) |
| [图 14](sensing/README.md#图-14) | 目标数与闭式解 | 48 | [图](../replay/origins/mis/figures/echo-14.svg) · [数据](../replay/origins/mis/figures/echo-14.csv) |
| [图 15](sensing/README.md#图-15) | 按两段距离展开入射与出射的功率扫描 | 48 | [图](../replay/origins/mis/illumination/physical-15.svg) · [数据](../replay/origins/mis/illumination/comparison.csv) |
| [图 16](sensing/README.md#图-16) | 按两段距离展开入射与出射的目标数扫描 | 48 | [图](../replay/origins/mis/illumination/physical-16.svg) · [数据](../replay/origins/mis/illumination/comparison.csv) |
