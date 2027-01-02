# Combined designs for Figures 2–17

[First selected designs](../../selected/README.md) · [Destination-specific solves](../README.md) · [Repeated transfers](../rounds/README.md) · [Angular boundary analysis](../corners/DERIVATION.zh.md) · [16 new figures](charts/) · [706 values](coordinates.csv) · [Paired changes](summary.csv)

Each of the 390 parameter settings has 100 channel realizations. For a given realization the same feasible beam, surface and mechanical angles yield the communication rate, normalized sensing error and utility. We keep all the preceding selections. Here we also allow improvements found by crossing a visibility boundary or starting exactly at a mechanical limit.

| Decisions out of 39,000 | Ordinary residual passed | Same visibility side passed | Probe gain above $10^{-6}$ | Side passed and gain at most $10^{-6}$ |
|---|---:|---:|---:|---:|
| Initial selection | 33,180 | 37,212 | 1,346 | 37,169 |
| After the first exchange | 33,991 | 38,346 | 489 | 38,344 |
| After eight more rounds | 34,460 | 38,939 | 7 | 38,937 |
| Combined | 34,465 | 39,000 | 0 | 39,000 |

The residual threshold is $10^{-5}$. The prescribed moves are positive and negative single-coordinate changes of $2\times10^{-7}$ radians or $0.01^\circ$, clipped to each Euler limit, with the other controls held fixed. A feasible increase must exceed $10^{-6}$ to be flagged. In the combined row, 1,973 states still record a positive probe increment below this threshold. The largest is about $8.76\times10^{-7}$ on setting 84, draw 32. The last column is an empirical diagnostic. It gives no guarantee over untested directions or global optimality. In particular, 4,535 designs fail the ordinary smooth test.

A [separate coupled rotation experiment](../coupled/README.md) tests those 4,535 cases with simultaneous changes to several angles. It retains 1,457 feasible gains above $10^{-7}$. Across all settings the largest improvement in mean utility was about $9.06\times10^{-7}$. That extra search is reported separately from the combined figures.

## Recompute

Use the [solver environment](../../../../RUN.md) from here. The first command checks the archived merge, its statistics and plots. `--physical` also reconstructs the proposed controls and receiving-setting evaluations in this stage, including the 69 adoptions. The initial selection and intervening stages have their own physical checks. This command does not reload all 39,000 complex designs.

`--solve fresh` solves the **merge stage only** and writes its tables and figures to a new directory. The inputs include `../corners/states.json` and `../corners/box.json`, the published `../rounds/assessment.json` and round updates, plus the preceding receiving and selection records. The command does not follow newly written output directories from other stages.

```sh
python -B settle.py
python -B settle.py --physical
python -B settle.py --solve fresh
```

The regression checks expect 63 corner cases and 14 box rechecks. They compare parsed JSON values and rendered text exactly. A different numerical stack may change the last digits or a near-tie decision. Check IDs, feasibility, residuals and utility differences separately, retaining the physical tolerances.

For the native check run `addpath('../rounds'); for k=1:4, checks{k}=check_round(k,pwd); end` here in MATLAB. All 69 adopted records were evaluated. The maximum absolute discrepancy in utility was below $3.16\times10^{-13}$. Results are in the `native.json` file of each round. This physical replay of newly selected controls complements the [earlier all-channel check](../../selected/README.md).

## 从 63 个难例到合并结果

**先保留两种一阶判据。** 普通判据检查功率球面、单位相位和机械转角范围内的光滑模型。当路径与正面法向的内积接近零时，可见侧判据还允许该侧的临界路径法向，并检查相应的乘子与余量之积。它回答的是在当前可见侧上有没有明显的一阶改善方向。它不能替代真实换侧试验，普通判据也无法刻画不连续的可见性变化。

**再合并控制。** 先处理 [63 个接触边界的问题](../corners/README.md)。49 个靠求可见性切换角和两侧重新搜索解决，14 个另从精确角限出发。每一次把这些控制纳入同信道候选，重新核对接收端的功率、速率、目标重叠和感知误差。在四轮中依次采用 60、6、2、1 条记录。最后三轮各多解一个新转入的问题。共涉及 66 个不同的设置与信道组合，较[八轮转用后](increment.csv)有 16 个效用提高超过 $10^{-7}$。

**四次近并列复核。** 第一轮只接受双精度效用差至少为 $-2\times10^{-12}$ 的本档候选。有四组略超出这个余量。用 [34 位十进制算术](../../extension/precision.py)对归一化后的控制重算，保持输入的双精度信道不变。仅当增量为正、可见侧残差严格下降且两次扰动检验均通过时才采用。[原始差值和复核结果](round-02/precision.csv)记录了双精度下约 $-5.40\times10^{-12}$ 至 $-2.53\times10^{-12}$ 的差，以及复核后 $1.31\times10^{-15}$ 至 $5.80\times10^{-14}$ 的微量正差。这是为了处理数值并列，不能当成物理性能提升。

### 代价和实际改变

对初次选出的 39,000 个状态，2,735 个曾有控制替换，2,502 个效用提高超过 $10^{-7}$，同一阈值下没有下降。分项也按绝对变化超过 $10^{-7}$ 统计，速率有 825 例下降，感知误差有 1,043 例上升。目标是 $U=R-\rho E$，两者允许取舍。设置 42 的平均效用由 7.12744 提高到 7.20461，配对差值标准误为 0.04014。设置 96 有一例增量达到 13.50074，该设置平均增量只有 0.15287，标准误 0.13588。不要把最大样本的增量当成典型收益。

**关闭反射面后的复核。** 对 65 个无反射面且基站可转的设置，另按[实际路径](../active/README.md)复测 6,500 个终态。删去两条无效路径后，有效角度试探中的换侧次数由 3,127 修正为 3,121。两种残差的通过数、规定扰动的增益和主图数值均不变。

### 扫参曲线如何核对

706 行作图数据涉及 318 个不同设置。图 17 另算的两个无反射面对照各有 36 个额外权重，合计 390 个设置。扩大角度盒或功率上限后，原方案仍是可行参照。只改变权重时，固定方案的 $R-\rho E$ 是一条直线。若所有设置都选到共同可行集的最优解，比较两个权重 $\rho_i,\rho_j$ 的交叉得分应有

$$
  U_i \ge U_j + (\rho_j-\rho_i)E_j.
$$

将两侧互换再相加可得 $(\rho_j-\rho_i)(E_i-E_j)\ge0$。这解释了为何更强调感知时，最优误差不会增大。即使只在有限候选集上选优，也要核对是否意外遗失可用的方案。[汇总](assessment.json)有 112,800 条角度、51,200 条功率和 399,600 条权重对照，最大效用违背分别为 $1.93\times10^{-12}$、$3.56\times10^{-15}$ 和 $8.57\times10^{-8}$ 以内。外来候选需要多出 $10^{-7}$ 才更换。不同设置共享随机样本，配对差以同一信道为单位。
