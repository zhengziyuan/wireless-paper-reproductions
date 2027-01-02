# 六篇论文，先看这几个问题

[8 页简明读本](Short-guide.pdf) · [所有仿真图](../replay/coverage/GALLERY.md) · [23 项原程序错误和修正](../reading/Findings.pdf) · [模型和推导](../reading/Derivations.zh.pdf)

## 多星多 RIS 图 4、5 里的 Refined 是什么？

**Original 是第一轮复算。Refined 是保留这个结果，再试几组反射相位、重新分配发射功率后，选出的最好可行方案。** 图 B 里空心点表示前者，实心点表示后者。两者都来自数值求解。原论文上的点只用于对照。

三颗卫星每颗平均功率上限 50 W。六个人里，信号最差的那个人能得到多高的信干噪比（SINR）？这里按信道统计量计算，数值越大越好。

拿图 4 的 0.08 档来说，受保护站允许的干扰是噪声的 8%。保持信道和这些限制不变，得到下表。

| 发射方法 | 第一轮复算 | 只从原方案接着算 | 还允许换起点 |
|---|---:|---:|---:|
| MR-S，按平均信道选方向 | 6.8759 | 7.3352 | 7.3352 |
| MR-TTS，按当前信道选方向 | 6.8922 | 7.1537 | 7.3015 |
| AP，自由调整发射波束 | 9.0593 | 9.0593 | 9.0593 |

两种 MR 都进步了。MR-S 从原方案接着算就有明显提高。MR-TTS 从同档 AP 的相位出发再试，算到了 7.3015。两者的排名变了。AP 的变化小到表中四位小数看不出来。

[看图 4 和图 5](../replay/origins/coop/polish-figures/README.md) · [看每个人的结果](scores.csv) · [看代码](../replay/origins/coop/polish/search.py) · [看公式和停止条件](../replay/origins/coop/polish/README.md)

## 怎么自己从头算？

[下载多星图 4、5 的独立计算包 · 约 41 KiB](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/start/fig45.zip)。里面只有代码、依赖清单、使用说明和许可。没有旧图、结果表、相位或波束。

用 Python 3.12，解压后进入 `fig45` 文件夹。运行下面两行就能算上面这个点。

```sh
python -m pip install -r requirements.txt
python -B solve45.py --out one
```

打开 `one/report.html` 看数字。要计算两张完整的图，再执行 `python -B solve45.py --all --out both`，打开 `both/report.html`。程序先从几何参数计算信道，求出每种方法的相位和发射方案，再画图。每次用新目录，前一次的结果会保留。

<details>
<summary>这次实际算了多少？怎样核对？</summary>

两张图各 12 档，每档 3 种方法，共 72 项。独立小包从头算了 152 条搜索路径、5,756 次试探。程序退出后才拿新结果和[已发布的记录](../replay/origins/coop/polish/cold.json)逐条比对。去掉起点来源的标记，72 项完整记录的摘要都相同。另核过新图的 144 个点和 72 行数值。

能满足功率与干扰限制，和已经充分优化，是两件事。72 个结果中有 60 个通过角度检查。图 4 的另 12 个保留原停止原因。换起点要多花计算时间，这些数值没有全局最优保证。不同软件或硬件上的末位、入选起点与迭代次数可能不同。

有完整仓库时，可以在仓库根目录用 `python -B start/solve45.py --all --out fresh` 重新求解。等它结束，再运行 `python -B replay/origins/coop/polish/cold_check.py --quick --records fresh/states` 核对全部轨迹。第二步单独运行只会核对已有记录。

[运行说明](RUN.md) · [打包程序](build.py) · [本次核验记录和文件摘要](checks.json) · [独立 MATLAB 复核](../replay/origins/coop/polish/check_polish.m)

</details>

## 其他图怎么读？

| 论文与例子 | 这次发现了什么 |
|---|---|
| [多星协作，图 11](../replay/origins/coop/spherical/pool/matched/README.md) | 一组位置上，三星与单星的最低 SINR 之比从 39.53 倍降到 19.66 倍。三星也提高了，单星提高得更多。 |
| [卫星热点，图 4b](../replay/origins/hotspot/continuation/README.md) | 同一批 1,000 次信道，100 轮后还有 776 次没达到停止条件。保持算法继续算，平均和速率从 23.2605 到 23.3037。从头联合调整可到 23.4209 bit/s/Hz。 |
| [卫星热点，图 10](../fig10/README.md) | 表 I 的 LoS 门限为 −3 dB。第 13 组的 200 mm 阵列、100 W 可让 15 人达到这个门限。共同上限约 1.15 dB，达不到[通用参数对照的 +3 dB](../replay/origins/hotspot/CASE13.md)。 |
| [可移动天线，图 12](../replay/origins/ma/LOADING.md) | 固定和移动两边都优化功率，50 组布局中移动阵列的平均和速率高出 2.88 bit/s/Hz。只优化一边的功率会影响判断。 |
| [可旋转阵列通感，图 3、5、7](../replay/origins/isac-kkt/receiving/final/README.md) | 每个信道都用同一套发射和旋转方案算两项指标。第 42 组中，平均速率略升，感知误差略降。个别信道仍要取舍。 |
| [滑动面通信，图 8](../replay/origins/mis/communication-theory/FOUR_CELLS.md) | 允许重新选择哪些人共用停点，四人中最弱者的线性信噪比从 0.10766 提到 0.13357。这里没有扣移动时间。 |
| [滑动面感知，图 4](../replay/origins/mis/peaks/README.md) | 只检查 60 × 60 个方向会漏掉窄峰。原来看似领先 2.63 dB 的方案，检查格点之间后反而落后约 4.13 dB。 |

[逐图计算记录](../replay/coverage/RECOMPUTED.zh.md) · [所有参数](../parameters/README.md) · [问题清单](../replay/ISSUES.zh.md) · [六篇算例](../quickstart/INSTRUCTIONS.md)

感知噪声暂按一个脉冲重复间隔理解，并保留另一种设置作对照。缺失的历史实测数据仍标明缺失。

## English

[Download the source-only solver](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/start/fig45.zip) to regenerate cooperative Figures 4 and 5. **Original** is the initial numerical solution. **Refined** keeps it as a candidate while testing further changes to the reflection phases and recomputing the transmitter controls, sometimes from additional starts. Both use the same channel statistics and physical limits. Run the two commands above to solve the example at 0.08 or follow [RUN.md](RUN.md) to solve all 72 method and limit combinations. [Numerical results](scores.csv) include all six users and stopping status.
