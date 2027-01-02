# 图 10 的可行下界和排除上界

[100 W 完整表](fig10.csv) · [保留的显示精度表](../figures/fig10.csv) · [图 10](../figures/fig10.svg) · [区间求解](../protected_frontier.py) · [早期功率扫描的修订图](protection-bounds.svg)

这里更正本次开源重建中的两个输出问题。原计算用完整区间判断准入，图 10 的可行性分类、速率与相位选择均未变。保留的 62 阶段冷启动记录仍对应当时的显示格式。

**表格舍入。** 较早的 CSV 统一保留 11 位有效数字。卫星因子 10 dB、5 名热点用户、100 W 时，六行表格的上下限都显示为 1.1246894028，实际还有约 $9.03\times10^{-11}$ 的间隙。这是两种服务要求乘三种通信方法的重复引用，只有一个保护问题。上下界的原始数据来自 [0 dB](../common-limit-0.json)、[10 dB](../common-limit-10.json) 和 [20 dB](../common-limit-20.json) 下的统计估计。

新表全部 108 行按二进制双精度记录的精确十进制展开写出 `target`、`lower`、`upper`，另保留区间宽度与保护检查的最小余量。重读时逐字段检查，拒绝把两端再截成同一个值。多出的位数用于保持存档数值，不能解释为物理测量精度，也不保证求解器的末位有效。速率与抽样误差沿用相同显示精度。

**曲线措辞。** 早期功率扫描绘制可行下界。目标高于可行下界，单凭这个事实还不能排除。设 $\gamma^\star$ 为只服务保护用户时可达到的最佳最弱功率比，本次数值求解给出 $L\le\gamma^\star\le U$。要求 $\tau\le L$ 时可通过，$\tau>U$ 时排除，$L<\tau\le U$ 保持未决。修订图按原数值重新计算坐标，并在图下注明上界的作用。无限功率点描述忽略热噪声的极限。

![按保护波束可行下界重算的功率对照，判定排除时另查上界](protection-bounds.svg)

## Replay

From this directory, run `python -B rebuild_limits.py` to validate the exact endpoints, reject rounded inputs and reconstruct the corrected power plot. Use `--output new-results` for a new directory. This command recomputes the plotted coordinates from the numerical records. It does not read any archived SVG to create the graph.

For another calculation with the same table layout, pass `--input` with a directory containing `common-limit-0.json`, `common-limit-10.json`, `common-limit-20.json` and `figures/fig10.csv`, together with `--output`. This exports only the revised 100 W table. The plot shows a separate power sweep.
