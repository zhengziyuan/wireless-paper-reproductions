# 先改一个参数，看看会发生什么

这个小包包含六篇论文各一个可改参数的实验。输入只有代码、模型参数和固定的场景或信道。没有旧图、旧结果表或预先优化好的解。

## 1　最短的例子

用 Python 3.12，在解压后的 `wireless-variations` 目录中依次运行

```sh
python -m pip install -r replay/requirements.txt
python -B variations/run.py coop --values 0.01 0.015 0.02 --output satellite
python -B variations/view.py satellite satellite.html
```

打开 `satellite.html`。中间一行的 0.015 表示受保护站允许的干扰是噪声的 1.5%。程序会独立计算三个档位，再试试其他两档的反射相位能否帮助当前这档。每次按当前条件重算发射方案。

换一组更感兴趣的数，给输出选一个新目录即可。每次输入 1 到 5 个递增的值。只有一档时，不会有其他档的解可供比较。部分实验还会拿解析方案来比较。

| 输入的名字 | 改什么 | 可选范围 |
|---|---|---|
| `hotspot` | 卫星热点图 10 的总发射功率 | 10 到 500 W |
| `coop` | 多星图 4 的干扰限额除以噪声 | 0.01 到 0.12 |
| `ma` | 可移动天线的总发射功率 | 9 到 33 dBm |
| `isac` | 旋转阵列通感的感知误差权重 | 0.1 到 100 |
| `comm` | 滑动面通信的用户方位角半宽 | 20 到 85 度 |
| `sense` | 滑动面感知的发射功率 | 15 到 35 dBm |

## 2　把六篇都跑一遍

```sh
python -B variations/run.py --output study
python -B variations/view.py study report.html
python -B variations/run.py --check study
python -B variations/test_variations.py study
```

第一行实际调用求解器。第二行先核对结果再生成本地网页。第三行只检查数值记录与来源。最后一行用内存副本试改数字，测试检查器能否发现错误。后两行和查看网页都不会重新训练。每个输出目录都要新建，网页也用新名字。

- `study/scores.csv` 是汇总表。每个参数和方法一行。不同指标的单位见表头和网页。
- `study/<名字>.json` 保存发射设置、相位或位置、停止状态和可以核算的分项数字。随实验不同，内容会有差别。
- `study/inputs/` 只有各个求解进程实际允许使用的研究代码和数值输入。
- `study/index.json` 给出各份结果的校验值。校验值可以帮助定位意外改动，独立核算还要看模型和约束。

每个小例子用于检查一件事。可移动天线选了两组布局，通感选了两个信道。要看论文完整样本，请用[逐图记录](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/348bf572fa31214f598a78eb52a5963dff88cd02/replay/coverage/RECOMPUTED.zh.md)。

## 3　两个额外试验

**多星。** 计算图 4 原有 12 档之间的 11 个中点。每个中点比较两种分配计算机会的方法，直接在中点启动 9 次，或在中点及左右两边各启动 3 次，再重算发射端。两边实际算量不同。

```sh
python -B variations/midpoints.py --output scan
python -B variations/midpoints.py --check scan
```

**感知。** 在更多功率下提供可比较的方案，重评第一批已经选定的相位和九个停点。先完成上面的 `study`。

```sh
python -B variations/run.py sense --values 15 20 28.75 32.5 35 --output extra
python -B variations/compare_echo.py study extra --out cross.json
python -B variations/compare_echo.py study extra --check cross.json
```

**感知的额外精度检查。** 对已完成的两组计算，各自保留每个起点最后的相位和停点，再求一次平衡方程，检查有没有因为步长太小而提前停下的解。原记录及排名保持不变。这一步要求程序已验证两端的条件可以覆盖整个功率区间，对任意新输入不一定适用。

```sh
python -B variations/tighten_echo.py study --out tight-results.json
python -B variations/tighten_echo.py extra --out tight-extra.json
python -B variations/tighten_echo.py study --check tight-results.json
python -B variations/tighten_echo.py extra --check tight-extra.json
```

**单个功率的精度检查。** 下面先从已算完的两组单功率解出发，检查每组的停止情况。对未达标的解单独追加一轮原算法。对全部解另求平衡方程，需要时再用信赖域方法。保留所有实际算出的候选，重新比较先前的固定设置。

```sh
python -B variations/power_check.py study extra --out power.json
python -B variations/power_check.py study extra --check power.json
```

**生成两张补充图。** 先完成 `scan`、`study`、`extra` 和 `power.json`。第一张图看 11 个中间档，第二张图看第一组固定设置相对扩大后参照的差距。后一步只验证数值和画图，不启动求解器。

```sh
python -B variations/trends.py scan study extra power.json --out figures
python -B variations/trends.py scan study extra power.json --check figures
```

## 4　用 MATLAB 复核

只想跑 Python 时可以略过。若已生成相应目录，在 MATLAB R2022b 中从同一根目录运行

```matlab
addpath('variations')
a = verify_variations('study');
b = verify_midpoints('scan');
c = verify_variations('extra');
d = verify_variations('study','extra','cross.json');
% Optional. Run after the extra precision check.
e = verify_variations('study','tight-results.json');
f = verify_variations('extra','tight-extra.json');
% Optional. Include the extra single-power controls.
g = verify_variations('study','extra','power.json');
```

这些命令用另一种实现重新计算已保存方案的性能和约束。它们不会独立重复每次优化。不同系统上求解器选到的起点和末位数字可能不同。

## English

In Python 3.12, install the pinned dependencies. Run `python -B variations/run.py --output study` for all six numerical trials. For one study use its short name and up to five ascending `--values` within the ranges reported by `python -B variations/run.py --list`. Open `scores.csv` or use `python -B variations/view.py study report.html` for a local reading copy in Chinese. Each solve runs with a fresh directory of numerical inputs and code. Checks and reporting use the standard library. After the two sensing runs, the optional `tighten_echo.py` checks all terminal solutions at fixed stops without changing the original comparison. Run `power_check.py` for the separate single-power corrections, then `trends.py` to generate two charts. The MATLAB commands above independently evaluate the saved controls. [Study notes and equations](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/main/variations).
