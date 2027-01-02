# Reoptimizing a beam at its receiving setting

[Earlier 39,000 selections](../selected/README.md) · [Local extension](../extension/README.md) · [Methods](#重新代入接收参数) · [16 plots](charts/) · [Plot data](coordinates.csv) · [All settings](summary.csv) · [Another round of transfer and optimization](rounds/README.md)

**Why another solve?** A beam can improve the objective when reused at another power or sensing penalty, yet fail even a local stationarity test there. We make the earlier selection the incumbent and optimize at its actual destination. We keep the earlier plots, the price of this extra search and the unresolved cases.

| Stage, across 39,000 matched channel instances | Ordinary test passed | Visibility-branch test passed | Probe gain above $10^{-6}$ | Branch passed and gain at most $10^{-6}$ |
|---|---:|---:|---:|---:|
| Earlier selected design | 33,180 | 37,212 | 1,346 | 37,169 |
| After the new local solves and joint comparison | 33,991 | 38,346 | 489 | 38,344 |

The ordinary and branch diagnostics use a tolerance of $10^{-5}$. The latter allows nonnegative reactions from nearby visibility constraints. It includes a complementarity check. At a switching surface, branch feasibility is weaker than unrestricted optimality. A gain above $10^{-6}$ at either test radius counts as a positive probe. These overlapping columns should not be added. See [assessment.json](assessment.json).

**One matched example.** Setting 42 uses 30 dBm, exponent 2, sensing weight 10 and two rotating apertures. On 100 channels, mean utility increased from 7.127436 to 7.189257. The paired standard error of the change was 0.035526. Mean rate and normalized error for the new choice were 9.426544 and 0.223729. Both correspond to the same feasible design on each draw. Only 96 of these 100 reached the last column of the table. No extra channels were sampled.

![Weighted utility against transmit power for different rotation options](charts/received-02.svg)

## 重新代入接收参数

对同一个信道，记第 $i$ 个用户的信号功率和多流干扰为 $S_i,I_i$，接收噪声为 $\sigma^2$。将设计从功率 $P$ 改到 $P'$，定义 $a=P'/P$。预编码矩阵乘 $\sqrt a$，相位和旋转角保持不变。再换成接收档的感知权重 $\rho'$。此时

$$
R'=\sum_i\log_2\!\left(1+\frac{S_i}{I_i+\sigma^2/a}\right),
\qquad J'=R'-\rho' E.
$$

归一化方向图误差 $E=1-(p^\mathsf T d)^2/(\|p\|^2\|d\|^2)$ 保持不变，因为功率图 $p$ 整体乘 $a$，分子和分母都乘 $a^2$。实际目标照射量则乘 $a$，必须重新检查。若把噪声也乘 $a$，就会错误地抹去功率变化。即使只改变权重，原来满足 $\nabla R-\rho\nabla E$ 的切向分量很小，也不意味着 $\nabla R-\rho'\nabla E$ 仍然很小。

**先优化本档。** 在 39,000 个入选状态中，1,788 个未通过可见侧残差检查，另有 43 个虽通过，但规定的小扰动能把效用提高超过 $10^{-6}$。取并集 1,831 个，其中 1,657 个来自其他设置。对机械角逐坐标双向检查 $2\times10^{-7}$ rad 和 $0.01^\circ$。除原设计外，对规定扰动增益超过 $10^{-6}$ 的样本，把最好的有效扰动也作为一个起点。在功率球面、单位相位和机械限幅下作联合二阶更新，单起点最多 140 步。非掠射情形可以附加切向校正。在掩膜模型中，拟接受的小幅替换还用归一化后的高精度物理量复核。

3,177 个起点共接受 35,801 步，检查了 339,514 个试探，另有 117 次补充精修步。1 个起点达到主迭代上限。1,831 对样本中，1,659 对提高超过 $10^{-7}$，其中 1,635 对超过 $10^{-6}$。1,763 个末态通过可见侧判据，仍有 9 个的扰动增益超过 $10^{-6}$，合计 1,760 个同时通过两类检查。最小双精度差为 $-5.4\times10^{-12}$，只作舍入量解释。见[原始和新状态](checks/)以及 [MATLAB 的 3,662 个状态检查](native/)。

**再合并候选。** 加入此前 245 个局部精修结果，共 2,076 个新候选。只在同一信道编号、阵列维数一致且机械约束可容纳时迁移。115,638 次相容性比较中，114,194 次通过目标照射等条件。其他 1,444 次的未通过记录反映了这些条件，不能按缩放后的效用直接入选。末次选择改变 2,416 个标签，2,170 个效用提高超过 $10^{-7}$，606 个来自其他设置。278 个设置至少有一个样本获得实质改善。近似并列优先保留经本档复算确认的结果，跨档结果没有纯数值并列的替换权。

[全体数据](exchange/)另外检查了角域放宽、增加功率及改变权重时应满足的有限样本不等式，分别有 112,800、51,200 和 399,600 次比较。最大效用违反量小于 $2\times10^{-12}$。这反映同一批候选在不同问题内的相容性。新迁移本身还会产生待优化状态，所以把[后续轮次](rounds/README.md)单列。

## Run independently

Run in this directory under Python 3.12 using the repository dependencies and one BLAS thread. Each writing command expects a new output. To recreate the inputs from earlier stages see [the primary regeneration](../regeneration/README.md) and [the selection audit](../selected/README.md). The [245 extra local candidates](../extension/README.md) are held fixed during this study. For a separate export of starting controls regenerated from the channels, run `python -B scope.py --from-selected ../selected/new-choice-run --write new-starts` after the selection audit. That directory must contain the matching `selected-*.mat` and `draws-*.csv` for every setting.

```sh
python -B scope.py
python -B retune.py trial --first 0 --stop 1
python -B review_reception.py --deep
python -B transfer.py separate-exchange
python -B report_receive.py
```

The first command checks incoming states. The second resolves 40 placements. The next three verify recorded pairs, score every compatible candidate again, and reconstruct the 16 plots from the published complex arrays and tables. The two commands below repeat the receiving stage from the **distributed** `starts/` and extension records. `rebuild.py` copies its inputs from the 46 stored groups into `independent/starts/`. It does not use a separate `new-starts` export or redirect later rounds to `independent`.

```sh
python -B rebuild.py independent
python -B rebuild.py independent --present
```

The solve may be split with `--first` and `--stop`, using all 46 half-open groups exactly once. In MATLAB, `check_receivers()` evaluates all incoming and returned states and `check_exchange()` tests the power scaling and every adopted control. Protection of an angular sector or a minimum target illumination is a different problem. See the [sector experiment](../sector/README.md) and [service comparison](../service/README.md).

### What was rerun

All 46 groups were solved again from the 1,831 initial states. The 46 sets of inputs and 46 sets of solutions matched across runs. After the independent presentation and transfer pass, all 136 produced files agreed with the release calculation, including all 16 figures. JSON comparisons use parsed data. SVG and CSV comparisons use bytes, with the original rendering caption at comparison time. The distributed Figures 14–16 clarify that the angle limit is per Euler component, as documented in the [underlying rebuild](../regeneration/independent/README.md).

**Two separate follow-ups.** The 656 designs still flagged in this comparison separate into 587 incoming designs, six additional designs at their own setting and 63 locally attempted cases. We [solve again after transfer](rounds/README.md) for the first 593 and [inspect the visibility regions and target constraint](corners/README.md) for the remaining 63. The earlier arrays and the selection rule above remain available.


The [combined experiment](final/README.md) brings these controls together and checks the receiving conditions after every replacement. The same-side and two prescribed step tests pass for all 39,000 choices. The ordinary residual passes for 34,465.
