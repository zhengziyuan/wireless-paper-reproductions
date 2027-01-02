# Rechecking a transferred solution at its destination

[Incoming bank](../README.md) · [Eight rounds](rounds.csv) · [Against the first selection](main.csv) · [Paired changes since the previous step](summary.csv) · [63 residual cases](remaining.csv) · [Boundary search](../corners/README.md) · [Combined results](../final/README.md)

After a first local optimization and exchange, 656 decisions still miss at least one local test. Among the 593 rechecked here, 587 came from other settings and six came from the extra local search at the same setting. The other 63 had already received the local destination solve. We deal with these groups separately, so an apparent gain from a change of operating point is distinguishable from a change of visibility region.

## Reproduction

Use the [project environment](../../../../RUN.md) from this directory. The first check rebuilds the counts and 706 chart coordinates. The second also reconstructs the channel of each update and re-evaluates the proposed exchanges. The solver reads the preceding experiment and needs an unused path. That path receives the individual rounds.

```sh
python -B summary_rounds.py
python -B summary_rounds.py --physical
python -B exchange_loop.py fresh
```

`exchange_loop.py fresh` starts from the distributed `../exchange/` and its associated inputs. Later rounds read the new updates in `fresh`. The two `summary_rounds.py` checks still read the original rounds, including each original `native.json`. They do not export a new study summary from `fresh`. For new MATLAB checks use `check_round(k,fullfile(pwd,'fresh'))` for each completed round. The expected initial count of 593 and exact replay comparisons are regression checks on this experiment. If a numerical library changes a near tie, inspect the affected row and its physical margins before interpreting a file difference.

The [MATLAB check](check_round.m) reads the complex control tuple behind each transfer and rebuilds the physical quantities at the receiving setting. Use `for k=1:8, checks{k}=check_round(k); end` here. All 1,460 updates were checked. The maximum absolute utility discrepancy across these checks was below $4.37\times10^{-13}$. Each round carries its own `native.json`.

## 为什么一个更高分的方案还要再优化

给定同一组信道，记速率为 $R$、归一化感知误差为 $E$，效用为 $U=R-\rho E$。源方案在权重 $\rho$ 下的切向导数即便为零，换到 $\rho'$ 后多出 $-(\rho'-\rho)\,\mathrm dE$。另一种情形是放宽机械转角，原来在限位处不允许的方向现在可以走了。因此跨设置转用是候选生成办法，还需要在实际采用它的地方复查。

- 只在物理兼容且随机样本相同的设置间转用。功率比为 $a$ 时波束乘 $\sqrt a$，噪声保持不变。重算所有接收分量和目标重叠，并用接收端的权重计分。
- 首轮处理 587 个外档传入与 6 个本档额外候选。后续只处理上一轮转入后未通过的状态。都在本档联合优化。重新评分期间保持上一轮数表固定。相同样本中，外来候选必须同时超过旧值和本档精修值 $10^{-7}$ 以上才接纳。本档数值近并列允许 $10^{-8}$ 的核算余量。
- 检查波束、相位、可见侧转角和临界法向乘子的互补余量。目标重叠另作可行性检查。另从各自由角坐标试探正负 $2\times10^{-7}$ 弧度和 $0.01^\circ$。任一可行试探增益超过 $10^{-6}$ 即标记。若外来候选再次未通过，将它列入下一轮。上限 12 轮。停止条件只检查本轮新转入的状态。

| 轮次 | 本档求解 | 采用记录 | 下一轮需重算 | 尚未同时达标 |
|---:|---:|---:|---:|---:|
| 1 | 593 | 804 | 234 | 297 |
| 2 | 234 | 348 | 115 | 178 |
| 3 | 115 | 166 | 51 | 114 |
| 4 | 51 | 76 | 26 | 89 |
| 5 | 26 | 39 | 13 | 76 |
| 6 | 13 | 19 | 6 | 69 |
| 7 | 6 | 7 | 1 | 64 |
| 8 | 1 | 1 | 0 | 63 |

1,039 次本档求解用了 1,923 个起点、17,906 个接受步。对 57,388 次跨设置或本档评分机会，57,250 次符合准入条件。共 1,460 条更新，涉及 981 个不同的设置与样本组合。相对上一阶段有 955 个效用提高超过 $10^{-7}$，相对首次选择有 2,495 个。这里的分母是 39,000 个信道与参数组合。重复使用同一随机信道时，不能将其当作多个独立信道。

第八轮没有需要再次处理的转入记录。此时有 38,939 个状态满足可见侧一阶要求，7 个存在超过阈值的试探收益，由于两项检查有交集，合计 38,937 个状态同时通过。余下的 63 个均属于原来就在本档精修过的那一组。它们完整保留在[未通过清单](remaining.csv)，随后单独检查机械限位与可见性变化。
