# 从 18 个源码文件重求多星协作图 2–12

[主图及参数](../propagation/README.md) · [理论与图 4 单点算例](../theory/README.md) · [程序](rebuild.py) · [本次计算摘要](summary.json) · [与主档比较](comparison.json) · [English](#english)

## 一条命令

在本目录使用 Python 3.12、NumPy 和 SciPy，按[环境说明](../../../RUN.md)准备依赖。下列命令计算全部 216 个物理配置，直接从内存生成 11 张 SVG 和 `curves.csv`，生成完成后才读取主档作比较。输出路径须为新目录。

```sh
python -B rebuild.py --out fresh
```

省略 `--out fresh` 将只在内存中生成和比较。使用输出目录时，会同时写入 `summary.json` 和 `comparison.json`。若需把每个配置的详细控制量也另存一份，可用[原求解入口](../propagation/wave_solve.py)的 `--all` 模式。图 13 依赖本机计时，另见[计时实验](../clock9/README.md)。

## 在没有任何数据文件的目录里重算

下面的第一步只复制 [18 个 Python 源文件](rebuild.py#L17-L21)。新目录里不含任何解、论文、图或数据表。第二步只调用这份副本，第三步回到原入口做比对。依次在本目录运行，无需切换目录。

```sh
python -B rebuild.py --copy-code src-only
python -B src-only/regeneration/rebuild.py --standalone --out cold
python -B rebuild.py --check-run cold
```

`--standalone` 跳过归档比较，向标准输出打印摘要。`--check-run` 可重复检查一次已有输出。若只想核对本次公开的证据，用下面这条命令。它只依赖 Python 标准库，检查源码、计算摘要和归档，不启动求解器。

```sh
python -B rebuild.py --quick
```

## 哪些量重新算了

1. [物理配置](../updated/clean_model.py#L35-L68)只给横轴网格及参数。[传播模型](../propagation/propagate.py#L35-L87)取正向角点、带符号的方向余弦、卫星链路的一阶距离展开和 RIS 至用户的球面距离相位。各星发独立数据流，逐星限制平均功率，共用一个保护站的平均干扰限额。
2. [每项求解](../propagation/wave_solve.py#L51-L83)先求无 RIS 的发射解，对每个要优化的相位方案，分别试一次直达对齐和两组固定种子的均匀初相位。三星每项输出八种方案，包括无面板的三条基线、AP-AO、两种 MR-TS 和两种取 AP-AO 相位重分配功率的 MR-PA。单星只输出 AP-AO 与 MR-TTS-TS。起点、优选规则和停止条件见[求解说明](../propagation/README.md#optimization-and-checks)。本次不引入相邻预算的保留解或[额外相位精修](../polish/README.md)。
3. [内存适配](rebuild.py#L75-L93)将新解按三星和单星各组织为一页，只接受 `sphere/states` 下这两组。它把新解序列化为内存中的 JSON 字节，原[报告生成器](../propagation/wave_report.py#L123-L135)可直接读取。所有方法都经[稠密矩阵复评](../replay.py#L14-L86)，重算六人 SINR、逐星功率、保护站干扰和固定相位的价格上界。输出使用原主图的横轴、布局和刻度。
4. [额外核对](rebuild.py#L100-L133)逐行用六个 SINR 验证 CSV。图 2–11 取最小值，图 12 在同一个最弱用户设计上取六人 `log2(1 + SINR)` 之和。另从 SVG 读取数据标记的标题，按图核对横纵数值及重复次数。图 2–10 的第四个面板重绘三条 RIS 曲线，因此标记数会多于表格行数。

## 比较范围

[摘要](summary.json)的 `states` 为每个物理配置单列 SHA-256。将每条记录按键排序，用紧凑 JSON 重新编码后再计算摘要，所以分卷和键的先后不影响结果。相位、功率或系数、价格、六人指标、备选起点的得分和停止诊断都在比较范围内。没有另存一份完整设计。单点的实际控制量可从[对应主档](../propagation/sphere/states/)取出。

`files` 和 `sources` 检查文件原始字节，换行改变也会被检出。`exact` 要求本次 216 个状态、12 个输出文件和运行用的 18 个源码文件分别匹配。完整重算时，状态与输出跟主档比较，源码按同一次生成的摘要复查。快速检查时，源码也与本次存档版本比较。脚本在导入数值库前将常用线程数设为 1。不同平台和数值库可能改变局部迭代路径，甚至仅末位变化也会得到不同摘要。

如果有差异，[比较代码](rebuild.py#L172-L235)列出受影响的配置、文档和源码。持有新表时，它按图号、配置和方案配对，列出表格变动行数、部分例子和各数值列的最大绝对差。比较失败返回非零退出码。若六人端点不完整、固定相位的功率区间未通过或图表内部核验出错，脚本会提前停止。此时应先核实输入版本与[功率核验](../propagation/wave_solve.py#L21-L48)，再比较排名。

## 这次独立复算的结果

先向单独的空目录复制 18 个源文件，合计 107,591 字节，按 `--standalone` 执行。求解和制图用时约 216 秒，未读取已有的相位、数表或图。运行结束后再检查新输出，故[比较记录](comparison.json)中是 `check-run`。计算环境为 [Python 3.12.16、NumPy 2.3.5、SciPy 1.18.1](summary.json#L355-L359)。运行时间只作本次成本参考。

| 核对对象 | 覆盖范围 | 结果 |
|---|---|---|
| [求解状态](summary.json#L137-L354) | 三星 120 项，单星 96 项 | 216 个规范化摘要全部相同 |
| [功率与泄漏复评](summary.json#L30-L103) | 960 个三星端点，192 个单星端点 | 固定相位的功率步相对间隙均在 $1.63\times10^{-7}$ 以内 |
| [图表数值](summary.json#L104-L116) | 1,360 行，1,726 个标记标题 | 逐行六人指标和各图的数值标记集合通过核对 |
| [文件](summary.json#L15-L28) | 11 个 SVG 和 1 个 CSV，共 884,510 字节 | 12 个文件均与主档逐字节相同 |

例如[图 4，干扰限额为噪声的 0.12 倍](../propagation/curves.csv#L370-L377)，AP-AO 的最小 SINR 为 13.42315047，MR-S-TS 为 9.10214917，MR-TTS-TS 为 9.06596183。每种方法均以一整套可行的相位和发射方案评估六名用户，再取最小值。

**保留限制和异常。** 1,656 个相位起点中有 5 个未通过完整停止检查。M006 的三个 AP 起点均在其中。固定胜出相位做 14 轮价格修正后，该点的功率步相对间隙从 $5.81\times10^{-7}$ 降至 $8.05\times10^{-8}$。S079 和 S086 各有一个起点未通过，最终另有通过的起点。全部 1,152 个输出端点的功率检验通过。相位是有限起点搜索结果。额外精修仍能提高其中一些值。

运行中可见 [价格归一化](../power.py#L112-L114)的 `invalid value encountered in divide` 警告。可能触发的位置之一是[线性规划迭代](../power.py#L159-L178)，它在检查辅助目标是否为正之前就归一化了对偶边际。边际全零时会发生零除。辅助目标非正时随后的折半步骤不使用这组归一化结果。本次保留原实现和警告，未用无效价格填补终点。终点价格、功率与泄漏仍须通过独立复评，不能根据求解器退出状态直接接受。

## English

Run `python -B rebuild.py --out fresh` here to solve all 216 physical settings and render Figures 2–12. The program generates the CSV and all SVGs from the new states in memory, then opens the archive for comparison. Use the three commands above with `--copy-code`, `--standalone` and `--check-run` to separate generation and comparison physically. `python -B rebuild.py --quick` checks the published evidence with the Python standard library. It performs no optimization.

The source-only run matched all 216 canonical design digests and all 12 output files byte for byte. The figure labels cover 1,726 plotted points from 1,360 table rows. Figure 12 sums the six user rates at the minimum-SINR designs. The other ten charts plot linear minimum SINR. Figure 13 uses a separate timing protocol.

All 1,152 fixed-phase transmission checks passed. Five of 1,656 phase starts missed a stopping test. The price normalization also issued division warnings during intermediate steps. Every exported price and control still underwent a dense numerical replay. This verifies the specified local search and output generation on the recorded software stack. Library changes can affect both roundoff and the selected local solution.
