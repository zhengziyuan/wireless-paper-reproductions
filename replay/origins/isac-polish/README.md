# Joint refinement after an ISAC design transfer

[Primary study](../isac/README.md) · [Combined Figs. 2–17](../isac-kkt/receiving/final/README.md) · [First joint selection](../isac-kkt/README.md) · [First transfer](../isac/REVISED.md) · [Results](RESULTS.md) · [Method](METHOD.md) · [Run and inspect the data](RUN.md)

**What changes if a transferred design gets its own search?** At 30 dBm with two directional rotating arrays, two users and sensing weight 10, the inherited mean utility was 6.697. Starting the same solver at each received design raised it to 6.970. A further comparison across compatible settings gave 7.018. These are three different computational budgets on the same 100 channels. The [fourth-stage comparison](../isac/FINAL.md) shows the last of these three budgets, before the coupled second-order search and subsequent receiving-setting refinements.

![Utility at 30 dBm before and after the new optimization](charts/receiver.svg)

## Where the extra work goes

| Stage | What the study does | How to use it |
|---|---|---|
| Independent | Solve each setting on its own channels, including the original joint pass | [Equal policy comparison](../isac/README.md) |
| Inherited | Pick the best compatible primary candidate on each channel, rescaling the beam if power changes | [First transfer](../isac/REVISED.md) |
| Refined | Search from each of 16,210 received solutions for up to 360 additional joint steps | [Net gain, rate, NMSE and stop counts](axes.csv) |
| Rescanned | Test all eligible refined solutions as extra candidates on their original channel | [Input to the coupled study](../isac/FINAL.md) · [Finite comparison](rescan-axes.csv) |

There are 390 distinct physical settings and 39,000 target-channel pairs. The 22,790 own-setting choices receive no additional solver work. They remain in every mean. Across the transferred starts, 15,558 improve by more than $10^{-8}$, 15,609 meet the objective-change criterion, 393 reach the step limit and 208 stop early after repeated search failures. All final physical scores are at least their inherited values. The [residual diagnostics](charts/derivatives.svg) explain why a small objective change still leaves room for caution.

The second comparison is a separate sensitivity check. It improves 5,397 scores by more than $10^{-8}$ and includes [7,121 newly transferred solutions](rescan-fields.json) checked again in [MATLAB](rescan-native.json). Finite searches at a narrow and a wide angle limit can produce different gains. This can reverse the expected ordering of the two utilities. Comparing all available designs again restores the finite candidate ordering. There is no additional gradient step in that final comparison, and no proof of global optimality.

## 中文导读

首次复用的候选是在相同信道和相容约束下选出的已有方案。功率、感知权重或可转范围改变后，这个可行方案在目标设置下仍可能有提升空间。本补充实验从每个真实替换出发再做一次联合优化，完整保留前后值和停止记录，保留[首次复用的 16 张图](../isac/REVISED.md)，并为[第四阶段比较](../isac/FINAL.md)另出 16 张图。后续联合二阶搜索和接收档补算见[合并主图](../isac-kkt/receiving/final/README.md)。

在 30 dBm、两名用户、方向性指数 2、感知权重 10、双端都可转时，100 个信道中有 90 个接收了其他设置的设计。平均效用从 6.697 增至 6.970，将新解再作为候选放回同信道比较后为 7.018。所有方案都采用相同的追加搜索规则。由于各自替换次数不同，总计算量也不同。比较原有架构的独立求解表现时，请同时查看[独立对照](../isac/README.md)。

全部 16,210 次追加求解中，15,609 次满足目标变化停止，393 次用满预算，208 次提前停滞。按三项残差均不超过 0.01 的描述性标准，符合项从 1,739 增至 4,004。每个设计都保留了完整的三类残差。较小的效用变化并不保证已经达到驻点。MATLAB 对 32,420 个前后状态进行了独立物理复算。第二次比较中另有 7,121 个新解跨设置复用，也全部进行了独立物理复算。各次检查共用同组信道。

[完整结果](RESULTS.md)给出各方案增益、转角与功率一致性检验和速率与 NMSE 的取舍。[重算说明](RUN.md)列出了从单个复波束到全量复算的方法。

## Inspect the results

| Question | Figure | Numbers |
|---|---|---|
| Which kind of transfer benefits most? | [Input and stop groups](charts/subsets.svg) | [Diagnostic summary](summary.json) |
| How large are the remaining gradients? | [Three residuals](charts/derivatives.svg) | [All transferred starts](scores/) |
| Which schemes improve at weight 10? | [Power, array size, users and angles](charts/gain.svg) | [Per method](methods.csv) |
| What happens to the rate and NMSE tradeoff? | [37 weights](charts/weight.svg) | [Direct search](axes.csv), [rescan](rescan-axes.csv) |
| When does a wider feasible box seem worse? | [Order violations](charts/order.svg) | [Paired checks](rescan.json) |
| How does the second comparison change the sweep? | [Utility after rescoring](charts/rescan.svg) | [Winning design IDs](rescan-sources.csv) |

## Start with a public beam

~~~sh
python -B test_polish_origin.py --deep
python -B run_refinement.py example 42 --exchange sample.mat
~~~

~~~matlab
audit = review_transfers();
live = verify_states('sample.mat');
~~~

Use the sibling primary study from the same checkout. The [full instructions](RUN.md) include fresh 39,000-target reproduction, new MATLAB exchanges and a chart-only path. None of the seven supplementary charts reads a paper ordinate.
