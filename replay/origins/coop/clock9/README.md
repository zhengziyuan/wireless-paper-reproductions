# Figure 13 at the journal's 10 dB and 9 dB setting

[One-start chart](figure-13.svg) · [Three-start chart](three-starts.svg) · [Summary](clock-summary.csv) · [Same-session ratios](clock-pairs.csv) · [Measured groups](clocks.json) · [Earlier 10/10 dB benchmark](../propagation/figure-13.svg)

[Figure 13 in the article](https://doi.org/10.1109/JSAC.2024.3460068), p. 294, explicitly sets the LEO factor to 10 dB and the RIS-to-user factor to **9 dB**. Table I uses 10 dB as the terrestrial default. This benchmark applies the caption's override while keeping the [timing protocol](../propagation/wave_clocks.py) and [four layouts](timing9.py) of the cooperative reconstruction. The earlier 10/10 dB chart remains a separate run. Its timings should not be subtracted from this run to attribute a cost to changing the Rician factor.

## Reproduce or replot

From the repository root, choose a new output directory for either operation. Python, NumPy and SciPy are sufficient. For comparable timings, limit BLAS and OpenMP to one thread before starting Python.

```bash
python -B replay/origins/coop/clock9/timing9.py --measure --out measured-10-9
python -B replay/origins/coop/clock9/timing9.py --read replay/origins/coop/clock9/clocks.json --out redrawn-10-9
python -B replay/origins/coop/clock9/test_timing9.py
```

The first command computes from geometry alone. The second validates the raw elapsed times, repeat counts, settings and end-of-group values, then redraws both charts and the tables. The tests also reject an incorrect terrestrial factor or a group with insufficient CPU time. They do not time the solvers again.

| Layout | Satellites and antennas | Subsurfaces per user | Power |
|---|---|---:|---:|
| 0 | Three, each 4 × 4 | 25 | 50 W each |
| 1 | Three, each 4 × 4 | 15 | 50 W each |
| 2 | One, 6 × 8 | 25 | 150 W |
| 3 | One, 4 × 12 | 25 | 150 W |

The single satellite has latitude 1.25°. The fourth layout probes the unspecified 48-element aspect ratio. The same six terminals, normalized aggregate protection limit of 0.06, GEO factor of 30 dB and other [propagation settings](../propagation/MODEL.md) apply throughout.

## 计时口径

原刊第 294 页图 13 的图注明确指定卫星莱斯因子 10 dB、末段 **9 dB**。先前的时钟实验沿用末段 10 dB 默认值。本次将末段按图注改成 $10^{9/10}$ 的线性值，保留原来四种阵列布局、三组交错对照和六个算法。两次实验在不同时间测量，不能单凭它们的时间差推断少 1 dB 的计算代价。

- [主图](figure-13.svg)是 `sphere_one`，采用正向角点、球面末段和单个对齐起点。[三起点图](three-starts.svg)是 `sphere_three`，加上两组固定随机初相位，与图 2 至 12 的搜索预算一致。`signed_one` 是同次测量的早期几何对照，只见于表格。
- [测量代码](timing9.py)轮换阵列、算法与对照顺序。每个组合预热一次，再测五组。每组同时满足墙钟时间与进程 CPU 时间各至少 0.5 秒，记录累计秒数和调用数。每个点是五个单次平均时间的中位数，区间为最小至最大值。对数轴单位为毫秒，区间不代表置信区间。
- [计时函数](../propagation/wave_clocks.py#L26-L61)不含信道构造和已预计算的输入。AP-NoRIS 计无面板发射端求解，AP-AO 从已求得的直达波束开始。两种 PA 已有 AP-AO 相位，只计相应的固定相位功率分配。两种 TS 从各自的直达功率开始，包含两阶段相位搜索和后续功率更新。三起点只重复涉及相位搜索的部分，PA 使用对应搜索选出的相位。
- [汇总表](clock-summary.csv)的 `minimum` 是预热时该方案的线性最低 SINR，用于核对每组最后一次调用与预热结果一致。`calls` 是五组累计调用数。`price_correction` 记录预热端点是否经过价格修正。
- [配对表](clock-pairs.csv)按同一阵列、同一方法、同一时钟，用各组合的中位数相除。算法、停止条件、软件与硬件环境均会影响绝对时间。这里测量的是公开实现使用指定参数的单次计算代价，不是对原作者设备或原优化软件计时的复刻。

## 本次计时实例

[原始记录](clocks.json)来自 Windows 上的 Python 3.12.16、NumPy 2.3.5 和 SciPy 1.18.1。OpenMP、OpenBLAS 和 MKL 的线程数环境变量均设为 1。360 组累计测量 92,391 次调用，不含预热。最短一组的墙钟时间为 0.5000021 秒，最短进程 CPU 时间为 0.5 秒。

下表选取[汇总表中的布局 0](clock-summary.csv#L26-L31)。前两列时间均为单起点下的每次中位耗时。末列为[同次测量的三起点与单起点之比](clock-pairs.csv#L2-L7)。

| 方案 | 墙钟，ms | 进程 CPU，ms | 墙钟倍数 |
|---|---:|---:|---:|
| AP-NoRIS | 2.797 | 2.793 | 1.001 |
| AP-AO | 17.054 | 17.188 | 3.353 |
| MR-S-PA | 0.711 | 0.710 | 0.997 |
| MR-TTS-PA | 0.733 | 0.732 | 1.007 |
| MR-S-TS | 176.780 | 177.083 | 3.067 |
| MR-TTS-TS | 317.506 | 312.500 | 2.976 |

在这组布局中，独立搜索相位的三种算法改用三个起点后耗时约为原来的三倍。两种 PA 的增量求解不到一毫秒，若系统还没有 AP-AO 给出的相位，就需要额外支付相位设计的成本。两只时钟的计数分辨率和记账范围不同，组中位数相差几毫秒不代表程序可在一只时钟的读数内硬性完成。
