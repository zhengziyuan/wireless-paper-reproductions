# A common aperture for the five-user ZF comparison

[中文原理与证明](DERIVATION.zh.md) · [Earlier geometric bound](../ORTHOGONAL.zh.md) · [Multiple starts](../MULTISTART.zh.md) · [Means and paired standard errors](means.csv)

**What this adds to Figure 7.** With perfect instantaneous CSI and equal power across the five streams, a geometry-only rule constructs one feasible six-antenna start. This study also estimates how much could still be gained by changing the array. All users must see the *same* six positions. The comparison with an analytical upper bound is limited to this model. Each of 100 layouts is reused for all 11 Rician factors. No digitized plot or stored scattering realization enters the new position optimizer.

![Comparison of feasible placements](selection.svg)

## 为什么只从一个阵形出发

- 固定 1 W 总功率。移动窗口为 $6\lambda\times4\lambda$，最小间距为 $\lambda/2$。两组各有 50 个用户布局，沿用图 7 的第一组与追加的第二组，扫描 −20 至 30 dB。
- [逐根构造](coordinate.py)在 $37\times25$ 个候选点中选择位置。设视距矩阵为 $A$，$d=N-M+1$。对 $dI+\kappa A^HA$ 做一次求逆，用秩一更新给同一位置集合内的所有可行替换打分。六次添加后，最多进行六轮交换。构造分数来自随机投影上界，只用于选择初值。
- 从这个阵形实际优化遍历和速率，再用高阶求积评分。另一条分支用[两个准则、各 32 个起点](../MULTISTART.zh.md)，按实际积分速率筛出两个再分别精修。两者计算过程和预算不同。

10 dB 的均值以 bit/s/Hz 表示。对每个布局先做差再求均值和标准误。合选指从本节单起点和多起点的两个最终结果中取高者。

| 设计或增量 | 布局 0–49 | 布局 50–99 |
| --- | ---: | ---: |
| 单起点加一次物理优化 | 32.96037 | 32.67427 |
| 多起点加两次物理优化 | 33.05547 | 32.77226 |
| 单起点相对每个准则一个起点的增量 | 0.51191 ± 0.13777 | 0.52838 ± 0.11959 |
| 合选相对原多起点的增量 | 0.05961 ± 0.02387 | 0.04547 ± 0.01921 |

按 $10^{-6}$ 的绝对差划分，1,100 个设置里单起点有 274 个更高、769 个更低、57 个接近。不要把额外合选的结果当作直接替换的效果。两组完整记录见[第一组](original.csv)和[第二组](additional.csv)。

### 交换次数不够的影响

原六轮试验共有 29,268 次小矩阵求逆和 24,475,736 个可行候选评分，1,073 个设置跑完一整轮没有移动。剩下 27 个重新从几何构造，逐项对比前六轮，再把上限增加至 64 轮。[延长试验](exchange_limit.py)里最迟在第 10 轮稳定，只有六个还会真的移动。全部连续优化后，布局 51 在 25 dB 下从 33.54886 升到 33.83826，比该档多起点的 33.72034 也高。其余 26 个变化都不到 $10^{-6}$。保留原图与[逐项改进表](exchange.csv)，以免把额外搜索计入六轮的成本。

## 孔径上界回答不同的问题

![Achieved rates compared with two upper bounds](gap.svg)

[C1–C5](DERIVATION.zh.md)以其他用户均值的线性组合逼近目标均值。对随机子空间投影，用复高斯的正交展开证明一阶随机序。速率关于均值误差能量是凹的，沿切线得到上界。C6 同时合并多个用户的方向项，按最小间距用六个不同小格的最大值并计入连续插值余量。C7 还给出网格选点和计算量。

比较两种上界时，分母选各自上界，分子是该上界减去同一组已知可行速率。前 50 个布局连同原先的八种阵形一起选取参照，后 50 个只用本次两种方法。参考下界用六轮结果。新界在 174 组收紧超过 $10^{-6}$ bit/s/Hz，剩余幅度在 1% 以内的设置从 825 个增至 832 个。全表最大相对间隙从 31.05% 降至 8.05%，两处最大值对应不同因子。例如布局 80、30 dB 的已知可行值为 18.94571，原界为 27.47892，新界为 19.58047。剩下的 3.24% 包含上界的放宽量与可能的求解损失。数值计算未作向外舍入。

## Rebuild and check

In this folder use the [repository environment](../../../../RUN.md) with one numerical thread and an unused directory. The first command can be split into disjoint half-open layout intervals using `--first` and `--stop`. The report joins the freshly solved controls to the existing earlier comparison tables. The deep pass raises the integration order for all 2,200 placements and both bounds.

```sh
python -B coordinate.py trial/states
python -B compare_designs.py --new trial --deep
python -B aperture_charts.py --new trial
python -B exchange_limit.py --new trial
```

To verify the archived calculations or rerun the extended exchange, use

```sh
python -B checks.py
python -B compare_designs.py
python -B aperture_charts.py
python -B exchange_limit.py --solve
```

The [numerical tests](tests.json) cover 1,764 tail identities and inequalities, 225 quadrature comparisons and 3,599 inverse-update scores. The [MATLAB implementation](check_design.m) uses Cholesky solves, explicitly enumerated subsets, different quadrature orders and all 32 user masks. Run `check_design()` for the six-round results or `check_design(0,100,[],[],'exchange-states.json')` for the fully stable designs. For an independent rebuild, pass `'trial/states'` as the fourth argument and `'trial/exchange-states.json'` as the optional fifth. In [the extended check](native/extended.json) all 1,100 states pass the discrete test. Both checks give maximum absolute discrepancies below $4.02\times10^{-11}$ in the reported rate and bound quantities. These values measure implementation agreement. They do not certify global optimality of the nonconvex antenna positions.
