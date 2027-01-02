# Equal phase search budgets for the two satellite architectures

[Figure 11 · minimum SINR](figure-11.svg) · [Figure 12 · sum rate](figure-12.svg) · [192 pairs](comparisons.csv) · [Work per design](effort.csv) · [MATLAB](native.json) · [中文结果](#谁的最弱用户更强)

The larger [shared search](../README.md) includes an extra statistical matching strategy for the three-satellite system. Its 96 initial and 132 final offers per role compare with 60 and 84 for the single satellite, in this part of the study. Can this difference explain the ordering of the two architectures?

Here every design receives the same number of candidate slots and the same refinement caps. A slot is a candidate command, so numerically coincident commands may be counted separately. Ten physical configurations each have twelve interference allowances from 0.01 through 0.12. Each architecture has 48 transmit elements and 150 W in total. There are two low-orbit Rician factors and four combinations of single-satellite array shape and latitude. The same three-satellite solution can enter several comparisons. These are parameter combinations, not independent statistical replications.

1. Allow AP and MR-TTS on both sides. At each allowance take the two three-start winners from each of two propagation models, plus the first MR-TTS winner from the finite-distance model. This gives $12\times5=60$ candidate commands within each physical configuration. All 60 are priced again using its own individual element distances and target budget.
2. For each allowance and method, improve the best command with at most 150 accepted steps and 300 trials. The 24 results join the 60 existing candidates. Solve power for all 84 at every allowance for both methods. The first 60 results must agree exactly with the initial pricing pass in the same run.
3. Check six individual SINRs, resource costs and power bounds from each of the 240 local and 240 selected designs. The two figures share the same settings and physical controls. CPU time, linear-algebra costs and actual numbers of steps can differ.

Run from the **parent** directory with [the solver environment](../../../../../RUN.md). The first command reads the same three-start and first-refresh inputs on both sides. It has no dependency on the larger search winners. The report also reads those winners to compare the two experiments. Omit `--new` to verify the archive.

```sh
python -B matched.py fair-fresh
python -B matched_report.py --new fair-fresh
python -B matched_report.py
```

Use `--first i --stop j` for a subset of groups in the first command. The report requires all ten. For a newly generated set of first refreshes, use `--inputs fresh` to point to the parent of `first/states`. Run `check_exact('matched')` from the [MATLAB directory](../../MATLAB.md) for an independent endpoint calculation.

## 谁的最弱用户更强

| 单星纬度 | 三星高于单星 | 最低 SINR 比值中位数 | 比值范围 | 三星和速率更高 |
|---|---:|---:|---:|---:|
| $1.25^\circ$ | 96 / 96 | 4.498 | 1.977–19.683 | 96 / 96 |
| $2.5^\circ$ | 12 / 96 | 0.791 | 0.460–1.331 | 12 / 96 |

三星与单星的比值 $r$ 按**线性域**最低 SINR 计算。设入选设计的数值分别为 $L_M,L_S$，定相位的价格上界在各自有限集合内取最大得到 $U_M,U_S$。保守地把每条流的功率统一乘 $\alpha=1-10^{-7}$，有用信号与内部干扰同步缩放，外部项不变，原 SINR 至少保留 $\alpha$ 倍。两个有限指令集各自的最优值之比在数值误差允许范围内满足

$$
  \frac{\alpha L_M}{U_S} \le r^\star \le \frac{U_M}{\alpha L_S}.
$$

表中胜负按这个区间与 1 的关系判定。它没有覆盖更换相位集合、传播假设或硬件后的不确定性。

**影响最大的一个单星分母。** M045 与 S088 在门限 0.11、低轨因子 20 dB、快匹配下，三起点两阶段给出 39.52783 倍。双方重新搜索后分别达到 9.227843 与 0.469286，相除得到 19.66357 倍。有限集合的上下界给出约 19.6635689 至 19.6635729。和速率比值为 6.04276。这个例子中三星用了 50 次相位试算，单星用了 6 次，提前停止规则相同。

**代价与局限。** 首次与末次分别重算 14,400 和 20,160 个定相位问题。局部搜索共试算 5,769 次，接受 4,628 次，222 组达到梯度判据。转用别组相位后 201 组仍达到适用的判据。240 组的有限集合归一化间隙至多 $2.56\times10^{-13}$。MATLAB 从指令和发射系数复核全部 480 个状态，逐用户 SINR 差小于 $2.56\times10^{-10}$。另对其余 39 组做[相同上限的角度精修](finish/README.md)后，240 组全通过适用要求。与允许三星多用一类候选的结果相比，最大最低 SINR 差为 $1.21\times10^{-12}$ 以内，192 对无一翻转。结论限于给出的几何、信道和搜索协议。
