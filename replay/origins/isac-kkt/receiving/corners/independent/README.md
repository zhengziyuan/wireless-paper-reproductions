# 通感转角独立核验 · Independent angular audit

[209 条原记录](controls.csv) · [3,852 次试探](probes.csv) · [266 个线性证书](linear.csv) · [七个补充控制](seven.csv) · [方法与适用范围](METHODS.zh.md) · [交叉核对](replay.json)

**原有通过判定全部复现，但两种单轴试探会漏掉多轴协同增益。** MATLAB 重新构造场、导数和法向，NumPy 另从接收端逐项验算。63 个边界难例在局部搜索和限位复查后均通过原同侧与有限试探标准，其中只有 5 个通过普通残差。沿线性模型指明的联合方向另作小步试验，在其中 7 个找到可行且效用更高的控制。额外搜索不计入原预算，[原始图和选解](../../final/README.md)不变。

The archived classifications agree, including the two finite probes. A further coupled-angle search found **seven feasible improvements** over designs that passed the prescribed tests. Six gains exceed $10^{-6}$. These are small changes on deliberately selected cases. The original 39,000 results and figures remain unchanged. The [direct-path sensitivity study](../../active/README.md) separately removes the unused bridge rays when RIS is disabled. Here both columns remain in the original visibility tests.

| 样本单位 / population | 条目 | 普通 / ordinary | 同侧且两项试探 / clear |
|---|---:|---:|---:|
| 进入角域试验 / input | 63 | 0 | 0 |
| 首次局部解 / local | 63 | 5 | 49 |
| 仅限位复查 / limit recheck | 14 | 0 | 14 |
| 用限位结果替换对应键 / merged local | 63 | 5 | 63 |
| 合并四轮每个目的键的最后更新 / latest updates | 66 | 5 | 66 |

209 条阶段记录为 63 个输入、63 个首次局部解、14 个限位复查与四轮依次入选的 60、6、2、1 条。表内的合并行使用原有记录，设置与信道组合可以重复出现。原协议要求同侧残差至多 $10^{-5}$，在两种尺度上逐轴正负试探的可行增量均至多 $10^{-6}$。通过不代表在所有方向上达到驻点。

## 额外试验 · Additional search

[原 63 个输入](../models.csv)的三种线性模型中，分别有 29、35、50 个最优增量低于 $10^{-8}$。用可行方向和非负价格夹逼，原 266 个线性问题均可判别。合并局部结果后，补齐半径内可能生效的约束、恢复零指数可见性保护带，仍有 [7 个下界高于阈值](guard.csv)。这 7 个控制都进入了各自最后的合并记录。

[98 次额外试探](coupled.csv)中，先固定波束、相位和平面内旋角，仅调整面板法向。7 项都能提高效用，但电子控制残差随之上升。[第一次校正](correction.csv)中 5 项通过，另外 2 项改用[带半径约束的牛顿步](bounded.csv)后通过。最终结果如下。表中效用差使用十进制重算，单位为 $10^{-6}$。

| 设置 ID | 信道 | 效用增量 × $10^6$ | 同侧残差 |
|---:|---:|---:|---:|
| 0 | 80 | 1.24566 | 2.35e-7 |
| 6 | 80 | 0.90712 | 1.13e-7 |
| 74 | 49 | 5.63425 | 3.89e-8 |
| 84 | 32 | 5.21428 | 3.05e-7 |
| 85 | 32 | 7.53363 | 4.92e-8 |
| 86 | 19 | 8.93793 | 7.75e-8 |
| 86 | 32 | 7.53363 | 4.92e-8 |

The original rate, normalized sensing error and utility can all be compared with their [supplementary values](seven.csv). All seven pass the same-side and two-probe checks. None passes the ordinary residual. The largest scaled displacement is below $9.22\times10^{-5}$. The updated linearized visibility guard makes a material difference to the certificate. Two of seven original E2 bounds fall below $10^{-8}$ on the new controls, compared with seven of seven after restoring the guard. These are bounds on linear models only.

## 复核命令 · Run here

Use the [repository environment](../../../../../RUN.md) with Python, NumPy and SciPy. The full recorded check needs no MATLAB, optimizer solve or external data. Keep the earlier public [channel draws](../../../../isac/draws/), destination controls and stage tables in their original locations.

~~~sh
python -B verify_all.py
~~~

For the original boundary audit only, run `python -B proof_check.py` and `python -B guard_check.py`. For an independent native calculation, issue the following from this directory with fresh output names. The MATLAB calls were tested on R2022b.

~~~sh
python -B angle_inputs.py angles.mat
matlab -batch "audit_controls('angles.mat','evidence.mat')"
python -B angle_review.py evidence.mat new-run
python -B proof_check.py new-run
matlab -batch "check_correction('angles.mat','native-extra')"
python -B after.py --native native-extra/additional-fields.mat --new new-certificates
python -B after.py --check new-certificates
~~~

The exchange uses raw channel variates and controls, with no archived gradients or scores. The initial 209 rows and 16 extra controls are evaluated separately. The last MATLAB call tests 7 angular moves, 7 first corrections and 2 shifted solutions. Keep the two unsuccessful first corrections for comparison. Calculations can vary slightly with arithmetic libraries, particularly on nearly tangent rays.

如需独立重建各补充阶段，用以下命令。每条命令读取本目录**已存的上游输入**，写入单独的新目录，便于定位差异。它们不会自动将前一条命令的新输出交给下一条。重复运行时换用新目录名。省略 `--new` 则检查发布表，末条也可独立使用 NumPy 场导数重算。

~~~sh
python -B guard_check.py --new new-guard
python -B direction_probe.py --new new-probes
python -B correction.py --new new-correction
python -B bounded.py --new new-bounded
python -B after.py --new new-python-certificates
~~~

Each command rebuilds one stage using the **distributed upstream records**, leaving earlier data intact. Use `--check` with that command's output directory to verify its new files. For background, see [E2 and the additional search](METHODS.zh.md).
