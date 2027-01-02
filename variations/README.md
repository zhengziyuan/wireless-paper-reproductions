# 六篇论文，自己改一个参数再算

[下载计算包 · 约 820 KiB](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/variations/six-trials.zip) · [使用说明](RUN.md) · [27 行结果表](results/scores.csv) · [离线中文结果](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/variations/results.html) · [两组补充试验](MORE.zh.md) · [完整复算图表](../replay/coverage/GALLERY.md)

每篇选一个容易检查的例子。改变参数之后，程序重新求解。压缩包里只有代码、必要的几何与信道输入、依赖清单、说明和许可。求解时不读取旧图、以前的结果表或已经求好的相位。默认算例、补充功率和中点共生成 [29 份求解记录](checks.json)。按 Python 的文件读取记录，求解进程打开图形文件和读取清单外的项目输入均为 0 次。后续精修会读本轮数值解，并保留起点。

## 先试多星多 RIS

解压进入 `wireless-variations`，用 Python 3.12 运行以下三行。

```sh
python -m pip install -r replay/requirements.txt
python -B variations/run.py coop --values 0.01 0.015 0.02 --output satellite
python -B variations/view.py satellite satellite.html
```

打开 `satellite.html`。0.015 处是额外求解的点，含义是受保护站允许的干扰为噪声的 1.5%。三颗卫星仍各限 50 W。该档单独求解时，六人的最低信干噪比为 **1.72695**。借用 0.02 档的反射相位，再按当前限额重算发射方案，得到 **1.74478**。图 4 原有的 12 个点之间共有 11 个中点，[全部算完后](MORE.zh.md)发现只有两档明显受益。

这里测试 AP 的跨档借用。要重算论文图 4、5 里三种方法的全部曲线，请用[专门的两图计算包](../angles/README.md)。

## 每篇能改什么？

把 `coop` 和它后面的三个数字换成表中对应的一组，每次另取输出目录。允许 1 到 5 个递增值。点论文名称能看到模型、公式和算法。

| 论文 | 示例输入 | 这个例子说明什么 |
|---|---|---|
| [卫星热点](hotspot.md) | `hotspot --values 50 77.5 100`，单位 W | 图 10 的 case 13，200 mm 阵列同时保护 15 人到 +1 dB 最低约需 77.16 W。100 W 可达到[表 I 的 LoS 门限 −3 dB](../fig10/README.md)，达不到 +3 dB。 |
| [多星多 RIS](coop.md) | `coop --values 0.01 0.015 0.02`，干扰与噪声之比 | 同样的功率和保护要求下，改变反射相位有时比单独优化发射端更有效。 |
| [可移动天线](ma.md) | `ma --values 9 22 30`，单位 dBm | 9 dBm 时，按长期分数选出了更好的位置，但在这两组布局的短期样本上，MRT 平均速率反而低了约 0.060 bit/s/Hz。 |
| [旋转阵列通感](isac.md) | `isac --values 1 10 37.5`，感知误差权重 | 权重为 10 时，两条信道的平均综合得分从 −0.533 升到 2.260。误差下降，平均速率也下降。 |
| [滑动面通信](comm.md) | `comm --values 42.5 60 72.5`，单位度 | 方位角半宽 60° 时，静止和滑动的最弱用户信噪比分别为 0.05234 和 0.13357。滑动方案的数值解与对称构造只差约 0.000000000042。 |
| [滑动面感知](sense.md) | `sense --values 25 27.5 30`，单位 dBm | 固定一套相位和九个停点，在 15 至 35 dBm 内兼顾两种噪声解释。相对可随条件切换的有限候选集，最坏差距从 1.527 降至 1.214 dB。[具体做法](robust.zh.md) |

### 还有两处值得看

[多星 11 个中点](MORE.zh.md)中，0.015 和 0.045 两档的信干噪比改善约 1%，其余差异小于比较阈值。

![11 个中间档的实际改变](figures/midpoints.svg)

[感知的第二组试验](MORE.zh.md#两类停止问题要分开看)里，28.75 和 32.5 dBm 在早期程序的噪声解释下，第一次算满 600 步仍没达标。对所有档位用方程和曲率再次检查，必要时换搜索方向。修正后 16 个单档方案都通过了局部检查，最大的分数变化约为 0.000401 dB。[看新的感知曲线](figures/fixed-loss.svg) · [复查控制和分数](power.json)

## 六篇都跑

```sh
python -B variations/run.py --output study
python -B variations/view.py study report.html
```

打开 `report.html` 看中文结果。默认共 27 行。每一行的 `direct` 是该档独立计算的结果，`best` 是在该档重新计分后，从允许的候选中选出的最好结果。选项包含原方案，所以选优指标不会变差。其他指标可能下降。两者所用的计算量也可能不同。

这些小实验用于分开看单个因素。完整论文图表使用各自的信道、采样数和计算预算。通感的两个信道不能代表全部 100 个信道，可移动天线的两组布局也不能代替 50 组布局。感知噪声按单个脉冲重复间隔理解仍是暂用假设，另一种解释同时保留。

<details>
<summary>怎样核对运行记录、原始数字和 MATLAB 结果？</summary>

[卫星热点](results/hotspot.json) · [多星多 RIS](results/coop.json) · [可移动天线](results/ma.json) · [旋转阵列通感](results/isac.json) · [滑动面通信](results/comm.json) · [滑动面感知](results/sense.json)

在完整仓库根目录可以用下面的命令核对已经发布的结果。这一步不启动优化器。上面解压的小包不带结果，请把结果目录替换成自己算出的目录。

```sh
python -B variations/run.py --check variations/results
python -B variations/test_variations.py variations/results
python -B variations/midpoints.py --check variations/scan
python -B variations/compare_echo.py variations/results variations/extra --check variations/cross.json
python -B variations/tighten_echo.py variations/results --check variations/tight-results.json
python -B variations/tighten_echo.py variations/extra --check variations/tight-extra.json
python -B variations/power_check.py variations/results variations/extra --check variations/power.json
python -B variations/trends.py variations/scan variations/results variations/extra variations/power.json --check variations/figures
```

MATLAB 根据保存的控制量和输入重算物理表现。它检验相同的方案，不会替代独立的求解过程。[默认结果](matlab/results.json) · [多星中点](matlab/scan.json) · [感知扩展功率](matlab/extra.json) · [感知方案交叉检验](matlab/cross.json) · [共同相位精度](matlab/tight.json) · [单档修正结果](matlab/power.json)

```matlab
addpath('variations')
a = verify_variations('variations/results');
b = verify_midpoints('variations/scan');
c = verify_variations('variations/extra');
d = verify_variations('variations/results','variations/extra','variations/cross.json');
e = verify_variations('variations/results','variations/tight-results.json');
f = verify_variations('variations/extra','variations/tight-extra.json');
g = verify_variations('variations/results','variations/extra','variations/power.json');
```

[源码包构建脚本](build.py) · [计算入口](run.py) · [允许的输入和检查器](audit_run.py) · [65 项故意改错测试](test_variations.py) · [本次运行摘要](checks.json)

</details>

## English

[Download the source package](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/variations/six-trials.zip) for user-selected parameter values in all six studies. Only code and initial numerical inputs are included, along with the license and instructions. Each trial solves the selected settings, scores complete candidates under the target constraints and records the contributing solutions. [Instructions](RUN.md#english) include single-study and full examples, the 11 additional interference limits, a frozen-control sensing comparison, and independent MATLAB evaluation. Each example isolates a particular question and has its own sample size. [Full studies by figure](../replay/coverage/GALLERY.md).
