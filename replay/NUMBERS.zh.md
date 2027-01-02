# 六篇论文的数值对照

[版本与方法](VERSIONS.zh.md) · [计算代码](compare_versions.py) · [核对表格](value_table.py) · [完整精度 CSV](values.csv) · [逐项问题](ISSUES.zh.md) · [图与数据](coverage/GALLERY.md)

**左右两列改了哪些条件？** 各节先列出实验设置，再对照 A 和 B。输入与筛选条件见[复算脚本](compare_versions.py)。A 和 B 可以是算法、控制策略、物理模型或不同的计算预算。A 不一定代表论文读数，B 也不一定更好。

- **差值**按 B 减 A 计算。线性信噪比没有单位。标 dB 的差值表示分贝变化。误差、残差或上界变小的含义与速率增大不同。
- **配对**列给出配对样本数，**标准误**来自同一输入下的配对差值。空白处没有提供相应的数值。各档设置、信号处理方案和相同几何下的六位用户不能当成独立样本。
- **精度**按未舍入的两端计算差值，再将三列各自保留七位有效数字。相减后的末位可能与表中差值不同，详见 CSV。数值很接近时还应检查可行性余量和跨语言复算误差。

在仓库根目录运行 `python -B replay/value_table.py` 可从数表重新计算比较项，核对 CSV 和本文。给出 `--output fresh-values` 则把新表另存到新目录。两条命令都只需要 Python 3.12 标准库。

## 卫星热点覆盖

[图 4b 的四项配对](origins/hotspot/qrcontrast/README.md)使用相同的 1,000 组信道。前两行对照相位候选的筛选条件，第三行另含数值尺度的差别。联合更新和交替优化的预算也不同。图 10 的 +3 dB 对照把[和速率策略与最低服务策略](origins/hotspot/fairness/README.md)放在一起，最差均值指先按用户求平均，再取六人中的最小值。

| 图 | 指标 | A → B | A | B | 差值 | 配对 | 标准误 |
|---|---|---|---:|---:|---:|---:|---:|
| 4b | sum rate (bit/s/Hz) | affine_strict100 → affine_domain100 | 20.077 | 22.01869 | +1.94169 | 1000 | 0.06550106 |
| 4b | sum rate (bit/s/Hz) | strict100 → domain100 | 22.00166 | 22.01869 | +0.01702646 | 1000 | 0.004224658 |
| 4b | sum rate (bit/s/Hz) | scaled100 → domain100 | 22.00277 | 22.01869 | +0.01591443 | 1000 | 0.004213521 |
| 4b | sum rate (bit/s/Hz) | AO100 → Joint600 | 23.26052 | 23.42091 | +0.1603963 | 1000 | 0.02793407 |
| 10 | sum rate (bit/s/Hz) | Sum, alternating → Together, optimized | 3.727966 | 1.403349 | −2.324617 | 1000 | 0.01173307 |
| 10 | worst mean (bit/s/Hz) | Sum, alternating → Together, optimized | 0 | 0.2336446 | +0.2336446 |  |  |
| 10 | sum rate (bit/s/Hz) | Sum, alternating → Slots, switch phases | 3.727966 | 3.718476 | −0.009489948 | 1000 | 0.009316052 |
| 10 | worst mean (bit/s/Hz) | Sum, alternating → Slots, switch phases | 0 | 0.6176464 | +0.6176464 |  |  |

## 多星多 RIS

图 4、5 的百分数取每种方法在 12 个门限下相对增益的中位数，基准增益为零。[精修](origins/coop/polish/README.md)只要优于原解就可以保留。超过起点上界的计数另需严格的差额。图 11 比较三星 M045 与单星 S088 的最低线性 SINR，指双方各自求解后相除。前后两条 MR 比值对应[平衡搜索](origins/coop/spherical/pool/matched/README.md)和[追加精修](origins/coop/spherical/pool/matched/finish/README.md)。这些是已找到的值，双方最优值之比另有[全相位区间](origins/coop/spherical/pool/finish/matching-bound/interval/README.md)。最后一行是按相对收益选出的单星案例。

| 图 | 指标 | A → B | A | B | 差值 | 配对 | 标准误 |
|---|---|---|---:|---:|---:|---:|---:|
| 4 | MR-S-TS paired gain (%) | reference → refined | 0 | 5.424705 | +5.424705 |  |  |
| 4 | MR-TTS-TS paired gain (%) | reference → refined | 0 | 5.261358 | +5.261358 |  |  |
| 5 | MR-S-TS paired gain (%) | reference → refined | 0 | 0.02704768 | +0.02704768 |  |  |
| 5 | MR-TTS-TS paired gain (%) | reference → refined | 0 | 0.04772442 | +0.04772442 |  |  |
| 4 | min SINR at 0.12 | AP-AO → AP-AO refined | 13.42315 | 13.42315 | +3.4322e−08 |  |  |
| 4 | min SINR at 0.12 | MR-S-TS → MR-S-TS refined | 9.102149 | 9.72358 | +0.6214304 |  |  |
| 4 | min SINR at 0.12 | MR-TTS-TS → MR-TTS-TS refined | 9.065962 | 9.623843 | +0.5578812 |  |  |
| 4+5 | past all starting caps (cases) | starting phases → refined phases | 0 | 51 | +51 |  |  |
| 11 | S088 minimum SINR | two stages → matched search | 0.2202079 | 0.4692862 | +0.2490783 |  |  |
| 11 | M045 minimum SINR | two stages → matched search | 8.704341 | 9.227843 | +0.5235022 |  |  |
| 11 | multi / single | two stages → matched search | 39.52783 | 19.66357 | −19.86426 |  |  |
| 9 | M096 AP minimum SINR | shared commands → final refinement | 5.682065 | 5.694014 | +0.01194877 |  |  |
| 11 | AP-Joint M045 / S088 | three starts → matched finish | 4.573668 | 4.619483 | +0.04581439 |  |  |
| 11 | MR-TTS-Joint M045 / S088 | three starts → matched finish | 39.52783 | 19.66357 | −19.86426 |  |  |
| 11 | MR-TTS minimum SINR, S007 | matched → also search signs | 2.710455 | 3.051493 | +0.341038 |  |  |

## 双时间尺度可移动阵列

图 11、12 采用 [p-6-30 的四组功率匹配方式](origins/ma/LOADING.md)。若左、右使用不同功率算法，移动带来的作用不能单独分离。图 7 中 [L0 和 Lstar](origins/ma/inverse/README.md)是统计下界，比较 Lstar 与实际速率时，还包含由取期望顺序带来的差。相同布局下的多起点和[共享孔径](origins/ma/inverse/aperture/README.md)分别报告。布局 51 是单个例子。

| 图 | 指标 | A → B | A | B | 差值 | 配对 | 标准误 |
|---|---|---|---:|---:|---:|---:|---:|
| 11-12 | MRT rate (bit/s/Hz) | fixed amplitude → mobile proportional | 11.91155 | 12.47766 | +0.5661165 | 50 | 0.2375525 |
| 11-12 | MRT rate (bit/s/Hz) | fixed selected → mobile proportional | 12.67599 | 12.47766 | −0.198323 | 50 | 0.2544614 |
| 11-12 | MRT rate (bit/s/Hz) | fixed proportional → mobile proportional | 5.901246 | 12.47766 | +6.576417 | 50 | 0.2531013 |
| 11-12 | MRT rate (bit/s/Hz) | fixed selected → mobile selected | 12.67599 | 15.55682 | +2.880833 | 50 | 0.1817426 |
| 7 | ZF at 30 dB (bit/s/Hz) | L0 → Lstar | 21.29041 | 33.785 | +12.4946 | 50 | 0.05182456 |
| 7 | ZF at 30 dB (bit/s/Hz) | Lstar → original | 33.785 | 33.78766 | +0.002658067 | 50 | 0.0005692634 |
| 7 | ZF at 30 dB (bit/s/Hz) | original → rate | 33.78766 | 33.78832 | +0.0006551591 | 50 | 0.0004761237 |
| 7 | ZF at 10 dB (bit/s/Hz) | original → 32 starts per criterion | 32.5965 | 33.05547 | +0.4589683 | 50 | 0.0962919 |
| 7 | ZF at 10 dB (bit/s/Hz) | portfolio → 32 starts per criterion | 32.88605 | 33.05547 | +0.1694132 | 50 | 0.04850849 |
| 7 | ZF at 10 dB (bit/s/Hz) | multi → multi + single | 33.05547 | 33.11507 | +0.05960928 | 50 | 0.02387297 |
| 7 | ZF at 25 dB, layout 51 | six rounds → stable grid | 33.54886 | 33.83826 | +0.2893934 |  |  |

## 可旋转阵列通感

先看[设置 42](origins/isac-kkt/README.md)的同一组 100 个信道。前七行从前次筛选起，比较本档二阶调整、复用及[合并版](origins/isac-kkt/receiving/final/README.md)。同时报告速率和 NMSE，误差越小越好。可见性行是诊断次数。额外起点和多轴更新使用独立预算。最后六行是[桥径约定](origins/isac-kkt/bridge/README.md)的独立对照，用相同指令、只补偿相位、两边各自求解，分别检验三种问题。

| 图 | 指标 | A → B | A | B | 差值 | 配对 | 标准误 |
|---|---|---|---:|---:|---:|---:|---:|
| 3 | utility | prior selection → local Newton | 7.017759 | 7.030316 | +0.01255716 | 100 | 0.004870182 |
| 3 | utility | prior selection → Newton + reuse | 7.017759 | 7.127436 | +0.1096768 | 100 | 0.04986119 |
| 5 | rate | prior selection → Newton + reuse | 9.218545 | 9.413867 | +0.1953219 | 100 | 0.1149496 |
| 7 | nmse | prior selection → Newton + reuse | 0.2200786 | 0.2286431 | +0.008564515 | 100 | 0.008901945 |
| 3 | utility | Newton + reuse → combined | 7.127436 | 7.204614 | +0.07717805 | 100 | 0.04014032 |
| 5 | rate | Newton + reuse → combined | 9.413867 | 9.440072 | +0.02620488 | 100 | 0.0332935 |
| 7 | nmse | Newton + reuse → combined | 0.2286431 | 0.2235458 | −0.005097316 | 100 | 0.004966142 |
| 2-16 | changed visibility (moves) | all directions → physical rays | 3127 | 3121 | −6 |  |  |
| 2 | utility, setting 2 | combined → physical start | −1.844997 | −1.749045 | +0.09595207 | 100 | 0.02401305 |
| 8 | utility, setting 62 | combined → physical start | 2.079255 | 2.220295 | +0.1410402 | 100 | 0.0399485 |
| 8 | utility, setting 72 | combined → coupled rotation | 9.39714 | 9.39714 | +9.061447e−07 | 100 | 1.523339e−07 |
| 2 | 30 dBm utility, b=0 | H → T, reuse H control | 4.818094 | −1.256906 | −6.075 | 100 | 0.4046092 |
| 2 | 30 dBm utility, b=0 | H → T, phase fit | 4.818094 | 4.722953 | −0.09514097 | 100 | 0.04596822 |
| 2 | 30 dBm utility, b=0 | H → T, separate starts | 4.818094 | 5.144216 | +0.3261221 | 100 | 0.1845931 |
| 3 | 30 dBm utility, b=2 | H → T, reuse H control | 4.142885 | −0.8595513 | −5.002436 | 100 | 0.4634814 |
| 3 | 30 dBm utility, b=2 | H → T, phase fit | 4.142885 | 4.136244 | −0.0066408 | 100 | 0.004532555 |
| 3 | 30 dBm utility, b=2 | H → T, separate starts | 4.142885 | 4.118277 | −0.02460833 | 100 | 0.1716728 |

## 滑动超表面通信

图 8 先固定[指定分组](origins/mis/communication-theory/FOUR_CELLS.md)，再允许自由分配。图 10 的 72 项行程对照中，一个计数相对于已求得的静止对照，另一个相对于静止上界。[固定相位与联合设计](origins/mis/travel/joint/interval/README.md)的数字统计严格超过对照上界的设置个数。最后一行只看 12 步预算的一个点。

| 图 | 指标 | A → B | A | B | 差值 | 配对 | 标准误 |
|---|---|---|---:|---:|---:|---:|---:|
| 8 | minimum linear SNR | static optimum → prescribed grouping | 0.05234072 | 0.1076593 | +0.05531857 |  |  |
| 8 | minimum linear SNR | prescribed grouping → free assignment | 0.1076593 | 0.1335652 | +0.02590593 |  |  |
| 10 | above static compare (of 72) | one trip → four trips | 16 | 59 | +43 |  |  |
| 10 | above static ceiling (of 72) | one trip → four trips | 5 | 50 | +45 |  |  |
| 9 | above stationary upper bound, one trip | fixed phases → joint design | 138 | 582 | +444 |  |  |
| 10 | above stationary upper bound, one trip | fixed phases → joint design | 5 | 41 | +36 |  |  |
| 11 | above stationary upper bound, one trip | fixed phases → joint design | 18 | 45 | +27 |  |  |
| 10 | worst SNR at 12 steps | fixed phases → joint design | 11.36974 | 31.47842 | +20.10868 |  |  |

## 滑动超表面感知

先按各自信号标度比较[公共相移](origins/mis/sensing-theory/README.md)。图 4 用同一方法分别在稀网格、密网格和连续角域评价两个相位设计。表内 lower 和 upper 行各自相减，给出端点的变化。要估计连续目标的差值区间，须用 B 的下界减 A 的上界、B 的上界减 A 的下界，保守取 [−4.131881, −4.131026] dB，见[角域核对](origins/mis/peaks/mesh-contrast.csv)。全量精修的两行各用 6,000 个起点。图 16 六目标的三行是[全域上界收紧](origins/mis/illumination/ceiling/priced/README.md)，数值下降表示排除了更高的假想成绩。最后两行分别检验入射相位、滑动层公共相移。

| 图 | 指标 | A → B | A | B | 差值 | 配对 | 标准误 |
|---|---|---|---:|---:|---:|---:|---:|
| 7-16 | single_PRI SINR (dB) | rounded design → common phase | 0.8050065 | 4.645762 | +3.840756 |  |  |
| 7-16 | archive SINR (dB) | rounded design → common phase | 13.31208 | 16.81549 | +3.503407 |  |  |
| 4 | peak ratio, grid (dB) | continuous search → grid search | 33.12869 | 35.75754 | +2.62885 |  |  |
| 4 | peak ratio, dense (dB) | continuous search → grid search | 33.12869 | 33.09902 | −0.02967111 |  |  |
| 4 | peak ratio, lower (dB) | continuous search → grid search | 33.12869 | 28.99681 | −4.131881 |  |  |
| 4 | peak ratio, upper (dB) | continuous search → grid search | 33.12869 | 28.99766 | −4.131026 |  |  |
| 7-16 | single best SINR (dB) | initial screen → full refinement | 17.94522 | 18.08847 | +0.1432495 |  |  |
| 7-16 | archive best SINR (dB) | initial screen → full refinement | 36.31542 | 37.06166 | +0.7462424 |  |  |
| 16 | MIS upper bound, archived gain, 6 targets, planar (linear) | geometric ceiling → interference-aware ceiling | 223.8706 | 115.942 | −107.9286 |  |  |
| 16 | MIS upper bound, archived gain, 6 targets, phase (linear) | geometric ceiling → interference-aware ceiling | 225.8996 | 117.071 | −108.8286 |  |  |
| 16 | MIS upper bound, archived gain, 6 targets, spread (linear) | geometric ceiling → interference-aware ceiling | 226.3795 | 117.4 | −108.9795 |  |  |
| 16 | 1-bit SINR at one target (dB) | program incidence → two-leg path | 19.42823 | 18.34642 | −1.081807 |  |  |
| 16 | MIS at four targets (dB), single PRI | original phase pair → offset search | 1.344144 | 2.929709 | +1.585564 |  |  |
