# What the target-domain search changed

[Guide](README.md) · [Mathematical details](METHOD.md) · [All 390 settings](settings.csv) · [All plotting coordinates](axes.csv)

## A paired comparison at 30 dBm

At $b=2$, the primary candidate comparison raised mean utility for dual rotation from 3.9794 to 6.6967. Searching locally from those choices added **0.2734 ± 0.0955** on the same 100 channels. The latter uncertainty is one standard error of the paired differences. Ninety channels changed source. The other ten retained their independent result through this extra optimization stage.

Each row below uses two users, a 2 × 2 base station, $\rho=10$ and a 6 × 6 RIS when present. A fixed RIS still optimizes its phases. The absent-RIS control disables both reflected paths. The last column adds a second finite comparison across compatible settings after local optimization. Absolute utility can be negative because of the weighted sensing penalty.

| b | BS / RIS | Transfers | Objective stops | Inherited U | Refined U | Gain ± paired SE | Rescanned U |
|---:|---|---:|---:|---:|---:|---:|---:|
| 0 | Rotate / rotate | 82 | 81 | 5.8170 | 5.9348 | 0.1178 ± 0.0387 | 6.0138 |
| 0 | Rotate / fixed | 66 | 66 | 4.0938 | 4.1325 | 0.0386 ± 0.0139 | 4.1436 |
| 0 | Rotate / absent | 63 | 63 | 0.0768 | 0.1185 | 0.0417 ± 0.0143 | 0.1196 |
| 0 | Fixed / rotate | 52 | 51 | 2.9239 | 3.0104 | 0.0865 ± 0.0224 | 3.0274 |
| 0 | Fixed / fixed | 17 | 17 | 1.3291 | 1.3301 | 0.0009 ± 0.0005 | 1.3301 |
| 0 | Fixed / absent | 5 | 4 | −1.7142 | −1.7138 | 0.0004 ± 0.0004 | −1.7138 |
| 2 | Rotate / rotate | 90 | 88 | 6.6967 | 6.9701 | 0.2734 ± 0.0955 | 7.0178 |
| 2 | Rotate / fixed | 80 | 79 | 2.7620 | 2.9165 | 0.1545 ± 0.0371 | 2.9298 |
| 2 | Rotate / absent | 73 | 73 | 0.5239 | 0.5825 | 0.0585 ± 0.0200 | 0.6022 |
| 2 | Fixed / rotate | 67 | 64 | 1.0793 | 1.1847 | 0.1054 ± 0.0396 | 1.2088 |
| 2 | Fixed / fixed | 28 | 27 | −2.4013 | −2.3753 | 0.0259 ± 0.0159 | −2.3743 |
| 2 | Fixed / absent | 10 | 8 | −4.3931 | −4.3926 | 0.0005 ± 0.0005 | −4.3926 |

Values are rounded after subtraction. For directional elements, the refined dual-rotation solution has mean rate 9.3097 bit/s/Hz and NMSE 0.2340. The final comparison changes them to 9.2185 and 0.2201. The utility rises even though the rate falls. The selected design for a channel supplies all three metrics together.

Allowing the RIS to rotate when the BS can already turn gives a paired utility advantage of 4.0536 ± 0.2857 after the extra search at $b=2$. Dual rotation is higher on 89 draws, lower on zero and tied to $10^{-8}$ on 11. The gap after the second comparison is 4.0880 ± 0.2853. For $b=0$ the corresponding gaps are 1.8023 ± 0.2443 and 1.8702 ± 0.2449. See [all paired channel differences](pairs.csv) and [the second comparison](rescan-pairs.csv). Both estimates include the benefits of using candidates from other settings.

## Benefit across sweeps

Each cell is the utility increase averaged equally over the settings on that axis and all 100 channels per setting. Unchanged own-setting designs contribute zero. The four columns use $\rho=10$. Axes can share a physical setting. Do not add their counts as if they were separate trials.

| BS / RIS | Power, b = 0 | Power, b = 2 | Antennas | Users |
|---|---:|---:|---:|---:|
| Rotate / rotate | 0.11165 | 0.27208 | 0.16321 | 0.49017 |
| Rotate / fixed | 0.03706 | 0.14497 | 0.08551 | 0.04277 |
| Rotate / absent | 0.04174 | 0.05197 | 0.06183 | 0.00124 |
| Fixed / rotate | 0.09116 | 0.11245 | 0.07226 | 0.14769 |
| Fixed / fixed | 0.00120 | 0.02707 | 0 | 0 |
| Fixed / absent | 0.00123 | 0.00037 | 0 | 0 |

In the aperture and user sweeps, the last two schemes have no alternate compatible start. Their zeros record an absence of transfer. In the user sweep with dual rotation, 93 of 500 channel-setting pairs changed source and 61 of those passed the stopping test. The gain among the 93 was 2.6353. Check [the method table](methods.csv) for all denominators, including the angle-limit and weight sweeps.

![Paired mean gain for each operating condition and scheme](charts/gain.svg)

Across the 17,400 distinct target-channel pairs with $\rho=10$, 5,441 received a transferred start. The conditional utility increase was 0.42057. Including every unchanged case, the mean increase was 0.13151. The unrestricted 39,000-pair average of 0.72477 mixes objectives from $\rho=0.1$ to 1000. It is strongly affected by the high-penalty cases.

Among all 16,210 transferred starts the median gain was 0.01318. The 90th and 99th percentiles were 1.5260 and 39.7611. The maximum was 546.2192. Of the 14,470 starts with a source stop, 14,136 stopped again at their destination. A source stop describes the original objective only. A receiver can change the power, the error weight and the legal rotation limits together.

![Mutually exclusive input changes and conditional gain distributions](charts/subsets.svg)


## Stop conditions and physical feasibility

The 16,210 passes used 1,077,750 attempted steps and 1,907,202 line trials. The median pass used 26 steps, while the 90th percentile was 194. The solver recorded 55,199 restricted angle searches, 684 unsuccessful searches and 2,473 discarded curvature pairs. Two endpoint comparisons triggered the round-off safeguard. The most negative attempted change was $-8.88\times10^{-16}$. Both retained the actual inherited arrays. No retained score fell below the prior objective.

| Outcome | Count | Maximum residual at most 0.01 after the pass |
|---|---:|---:|
| Objective stop | 15,609 | 3,845 |
| Step limit or early stall | 601 | 159 |
| Total | 16,210 | 4,004 |

Of the 601 misses, 393 reached the step limit and 208 stopped early after repeated failures. Every one remains in the results. The largest of the three residuals had median 1.10925 before and 0.03679 afterwards. This maximum fell on 14,489 cases and rose on 1,356 by more than $10^{-8}$. The residuals measure the power-constrained beam gradient, RMS phase derivative and projected orientation gradient on different scales. The simultaneous 0.01 threshold illustrates the distinction between stopping and small gradients. It has no role in accepting a design.

![Residual quantiles and simultaneous threshold counts](charts/derivatives.svg)

The largest absolute error against the power budget was $1.78\times10^{-15}$ W or less. The largest unit-modulus deviation was below $2.23\times10^{-16}$. No reported angle left its box. The smallest positive directional overlap was $1.00000036\times10^{-14}$, barely above the numerical floor. Feasibility at that boundary provides very little assurance of useful illumination. Separate rate and NMSE values are essential.

## Why compare once more?

If both the narrow and the wide rotation boxes receive independent extra searches, the narrow box can improve more. Likewise, searching each weight separately can change which beams are available at that weight. Across the transferred and unchanged cases, the direct extra pass produced the following order exceptions. The tolerance is $10^{-8}$.

| Expected order | Channel comparisons | Exceptions after local search | Exceptions in means |
|---|---:|---:|---:|
| Higher power preserves or raises utility | 12,000 | 14 | 0 / 120 |
| Wider rotation limits preserve or raise utility | 112,800 | 1,591 | 0 / 1,128 |
| Higher power and wider limits preserve or raise utility | 39,200 | 26 | 0 / 392 |
| Higher sensing weight preserves or reduces rate | 399,600 | 3,711 | 47 / 3,996 |
| Higher sensing weight preserves or reduces NMSE | 399,600 | 2,122 | 14 / 3,996 |

The second comparison checked 1,086,151 additional candidate-channel pairs. Of those, 1,396 failed the destination overlap guard and were ineligible. All five order checks pass after comparing a common bank again. The resulting 5,397 improvements above $10^{-8}$ have a mean contribution of 0.12903 over all 39,000 targets, including unchanged cases. At weight 10 the contribution is 0.02423 over 17,400 targets. Multiple comparisons reuse the same channels.

![Ordered constraints and second-comparison diagnostics](charts/order.svg)

A different newly refined setting supplied **7,121** winning designs after the second comparison, including 918 power changes. A changed winner need not give a measurable improvement over the same-target search, so this number exceeds 5,397. The [physical records](fields/) cover all 7,121 new transfers. Their median maximum residual was 0.13885, with 1,242 at or below 0.01. The source's stopping criterion does not transfer to its new setting. No further search is included in this comparison.

![Mean utility with the additional eligible solutions](charts/rescan.svg)

![Direct and shared weight tradeoffs](charts/weight.svg)

## Independent numerical checks

Base MATLAB R2022b independently reconstructs element coordinates, two-path channels, interference, direction powers, score, constraint errors and three derivative residuals. Each absolute discrepancy is divided by the larger of 1 and the magnitude of the corresponding Python reference. The public files retain separate results for the two experiments.

| Check | States | Max scaled physical difference | Max scaled residual difference |
|---|---:|---:|---:|
| [Before and after local search](native.json) | 32,420 | < 2.97 × 10⁻¹² | < 9.98 × 10⁻⁹ |
| [Further use at another setting](rescan-native.json) | 7,121 | < 1.73 × 10⁻¹² | < 1.58 × 10⁻⁸ |

The separate [release-only MATLAB check](review_transfers.m) recomputed all 16,210 received scores with a largest discrepancy of $6.83\times10^{-13}$ or less. Its 1,086,151 candidate comparisons produced zero maximum gap against the stored winners and a largest mean difference below $2.28\times10^{-13}$. The [independent Python examples](test_polish_origin.py) checked 732 before and after states, with a largest scaled scalar-score error below $1.70\times10^{-13}$. A newly optimized public example also passed a two-state MATLAB check.

State counts include the same channel under many settings. They measure audit coverage. The archived primary study and this supplement contain no new observations of field performance.

## 中文结果摘要

以双端旋转、30 dBm、方向性指数 2、权重 10 为例，首次复用后的效用为 6.6967。从接收设计继续搜索后为 6.9701，净提升 0.2734，配对标准误 0.0955。此时和速率为 9.3097 bit/s/Hz，NMSE 为 0.2340。把新得到的方案也放回相容的同信道候选集合后，效用为 7.0178，和速率降到 9.2185，NMSE 进一步降到 0.2201。更好的加权目标可能来自通信与感知之间的新取舍。

固定权重 10 后共有 17,400 个配置与信道组合，其中 5,441 项换用其他设置的方案。这部分平均增加 0.42057。按完整样本计入其余零改变量，平均净增 0.13151。再次比较全部候选后再增 0.02423。把多个不同权重下的原始效用直接混合会放大高权重对均值的影响。

完整的 16,210 次追加优化中，15,558 次提升超过 $10^{-8}$，2 次因舍入损失保留起点。最大分量残差的中位数从 1.10925 降至 0.03679。15,609 次满足目标变化停止，但其中只有 3,845 次的三项残差都不大于 0.01。这个阈值用于展示残差分布，没有作为筛选条件。用满预算或连续失败的 601 项全部保留。

对不同接收设置分别优化，仍可在同一信道上出现可转范围变大、效用却下降的现象，共记录 1,591 次。感知权重扫描的均值也有 47 处和速率次序和 14 处 NMSE 次序例外。重新比较同一批合法候选后，这些例外全部消失。第二次比较只增加打分工作，若跨设置再次换解，其接收端驻点性质仍需另行检查。完整的 7,121 个新增跨设置设计都保存了物理量和接收端残差。
