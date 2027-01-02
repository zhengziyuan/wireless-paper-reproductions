# 96 对 MR-TTS 架构的整数区间验证

[双侧严格区间](ratios.csv) · [胜负表](separation.csv) · [中文推导](DERIVATION.zh.md) · [双侧核验](ratios.py) · [排序记录](evidence.json) · [区间记录](bands.json) · [双精度优化对照](../README.md) · [English](#english)

**以六人的最低线性 SINR 为目标，三星胜 60 对，单星胜 36 对。** 比较的是双方各自从所有连续反射相位和非负匹配流功率中取得的最优值。任取一组较弱的局部解不必保持这种排序。验证从十进制几何和整数候选重新计算。角度优化器的停止条件、浮点求价的收敛情况、原稿中的纵坐标均不参与判定。

| 单星配置 | 低轨因子 0 dB | 低轨因子 20 dB |
| --- | --- | --- |
| 1.25°，6 × 8 | 三星胜 | 三星胜 |
| 1.25°，4 × 12 | 三星胜 | 三星胜 |
| 2.5°，6 × 8 | 单星胜 | 单星胜 |
| 2.5°，4 × 12 | 单星胜 | 三星胜 |

每格含保护站归一化干扰门限 0.01 至 0.12 共 12 档。两边总发射功率上限均为 150 W，三星时每星限 50 W。三星各用 4 × 4 阵列，单星阵列形状见表。地面 Rician 因子 10 dB，每人 25 个子面，逐单元距离相位，参考点增益不变。用户的命令在各星之间共享，数据流互相独立。配对改变了阵列和单星位置，不能把差异都归给卫星数量。

### 改变阵形后胜负反转

固定低轨因子 20 dB、保护门限 0.01、单星纬度 2.5°。三星配置均为 M035，单星只变阵形。下表给出可行值下端点和对方即使自由优化也无法超过的上端点。

| 单星与阵形 | 较优方可行下界 | 竞争方全域上界 | 保证差值 |
| --- | ---: | ---: | ---: |
| S050，6 × 8 | 单星 1.1445352934 | 三星 1.1193330270 | 0.0252022664 |
| S051，4 × 12 | 三星 1.0969981842 | 单星 1.0118078321 | 0.0851903522 |

M035 / S050 是全部 96 对中保证差值最小的一对，单星的最优值至少为三星的 1.0225154318 倍。

### 39.53 倍能否描述最优值的比值

[最初三个起点](../../../matched/finish/comparisons.csv)在 M045 / S088 给出约 39.53 倍。这个数字对那两组具体局部解仍有记录意义。在同一模型内，若两边都把各自的最低 SINR 优化到最佳，三星除以单星的比值满足下表。区间均向外显示，采用正常的线性单位。

| 保护门限与配置 | 三星最优值 | 单星最优值 | 最优值之比 |
| --- | --- | --- | --- |
| 0.11，M045 / S088 | [9.19166, 10.10385] | [0.46919, 0.47410] | [19.38764, 21.53454] |
| 0.12，M046 / S092 | [9.61005, 10.81628] | [0.48885, 0.49402] | [19.45315, 22.12566] |

**这批 96 组中最大的最优值之比必在 [19.45315, 22.12566] 内。** 因而可以排除 39.53。两组的比值区间仍然重叠，不能判定哪一组的最优比值更高。此处为刻意简化后的严格区间，另见[更紧的双精度估计](../README.md)。

## 复算与核验

使用 Python 3.12 标准库，从本目录运行。验证器共享上级 AP 项目的 [176 位区间算术](../../global/interval/dyadic.py)、[几何输入](../../global/interval/physical.py)和[配对网格](../../global/interval/grid.py)。不需要 NumPy、SciPy、原求解日志或原论文图。

```sh
python -B verify_mr.py --pilot
python -B verify_mr.py
python -B ratios.py
python -B test_mr.py
```

1. 第一条单独核对上面两对相反的胜负。
2. 第二条只检查判断胜负所需的方向。在全部 96 对中，先计算胜方的可行值与对方的上界，之后才比较归档 CSV，参考机器约 48 秒。
3. 第三条对每种架构都给出双侧界，依据双侧界推断排名，再逐表比较 [120 个独立设置](roles.csv)、[96 个比值](ratios.csv) 和[胜负检查表](separation.csv)，参考机器约 61 秒。
4. 最后一条做 144 次矩与二次型交叉核对、12 次单位圆检验，并验证 14 个损坏样例均会被拒绝。

若要完全跳过归档 CSV，写到一个尚不存在的文件和目录。

```sh
python -B verify_mr.py --write new-separation.csv
python -B ratios.py --write new-bands
```

### 哪些整数决定结果

- [第一组](witnesses/)有 60 个可行控制、84 个价格表和七份矩阵证书。两类见证数量不同，是因为一个三星配置可以同时与四个单星配置比较。在只判断胜负时，1,530 个矩阵证书检验和 29,088 条价格不等式已可覆盖 25,769,807,616 个顶点组合。保护站归一化干扰门限不同，其他参数相同时，共用一份以门限 0.01 的配置编号命名的矩阵文件。
- [补充组](extra/)含其余 60 个可行控制、36 个价格表及三份矩阵证书。两组一共核对 1,908 个矩阵和 29,952 条价格不等式，覆盖 25,769,809,920 个顶点组合。两个目录内的 `commands.json` 存反射命令和非负流平方系数，`prices.json` 存随顶点变化的接收用户价格。
- 共同分母为 $2^{176}$ 的整数端点包住路径、相位、协方差和四阶矩。候选命令在数学上严格满足单位模。可行性核验使用真实平均功率和保护站干扰，最小余量分别至少为 0.009999746407 W 和 0.000001999982 噪声单位。上界一侧放宽每星功率约束，保留保护站约束。
- `limit_cents` 是门限的 100 倍，`latitude_mdeg` 以千分之一度为单位。[胜负表](separation.csv)的 `gap_floor` 和 `ratio_floor` 分别是胜方减败方、胜方除败方的保证下界。[比值表](ratios.csv)的 `ratio_lower` 与 `ratio_upper` 则始终按三星除以单星计算。差值和比值在十进制显示前按完整精度各自向外取整，末位可以与直接用表内两列做运算的结果不同。

### 重新构造整数候选

仅这一步需要 NumPy 和[两种架构采用相同起点规则的求解档](../refinements/)。前两条命令取该批已求出的角度、非负平方系数，在本轮十进制几何中重新提出矩阵对角乘子和用户价格。即使浮点建议不同，下一条也必须独立通过全部整数检验。

```sh
python -B suggest.py --out new-witnesses
python -B complement.py --out new-extra
python -B ratios.py --witnesses new-witnesses --extra new-extra --write fresh-bands
```

若要从物理参数重求这批角度和功率，可先在上一级执行 `python -B refine.py --out fresh-extra`，随后在本目录给前两条生成命令都加上 `--records ../fresh-extra`。求解本身按[既有运行环境](../../../../README.md#run)使用 NumPy 和 SciPy。

### 结论边界

适用范围是给定的 MR-TTS 方向、十进制名义几何、平均功率和平均干扰约束。这里验证的严格不等式不自动延伸到 AP、MR-S、总速率最优值、任意纬度、某一次信道实现或安装误差。上一级浮点图中更紧的区间端点也不能由这些不等式自动转为严格区间端点。

## English

A Python standard-library checker verifies all 96 orderings of the optimized minimum linear SINR under MR-TTS. Three spacecraft win 60 pairs. One wins 36. In the closest pair the single-spacecraft design S050 achieves at least 1.1445352934, while M035 is at most 1.1193330270. For M045 versus S088 the optimal three-to-one ratio is in [19.38764, 21.53454]. These statements concern the specified decimal channel model with independent streams, common surface commands and average resource constraints.

Run `python -B ratios.py` for all two-sided certificates, `python -B verify_mr.py --pilot` for two contrasting aperture shapes, and `python -B test_mr.py` for targeted tests. The checker reconstructs the geometry using 176 fractional bits and verifies the residual of every matrix certificate. `python -B ratios.py --write new-bands` skips all regression tables. Optional candidate generation with NumPy is described above. The tighter floating-point endpoints in the parent study have their original numerical status.
