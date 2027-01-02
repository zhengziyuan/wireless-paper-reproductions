# 三次精修都检查，迭代用尽后还有多少收益

[研究对象](../REFINED.zh.md) · [功率方程与真实角导数](DERIVATION.zh.md) · [逐次起点](starts.csv) · [按设置汇总](cases.csv) · [96 对架构](architecture.csv) · [English](#english)

## 结果

**100 次预算停止中，54 次在返回时已通过角度与功率检查。另 46 次接续后全部通过。** 360 个起点在原预算下有 314 个通过，接续后的 360 个都通过。比较每个设置三次搜索所得的最好留余量分数，120 个设置中最大增量小于 $3.991\times10^{-12}$，最弱用户编号均未变。因而多跑迭代主要补齐了单条轨迹的局部一阶证据。图 11、12 这批架构比较中，原先的三起点择优已经很有效。

![三个初始退出码下各起点的角梯度](stops.svg)

| 第一次退出状态 | 起点数 | 初始通过 | 接续后通过 |
| --- | ---: | ---: | ---: |
| 0，求解器成功 | 258 | 258 | 258 |
| 1，触及预算 | 100 | 54 | 100 |
| 2，其他退出 | 2 | 2 | 2 |

[分项统计](statistics.json)中，46 次追加分布在 29 个设置。44 次返回成功码，另有 2 次以其他代码退出，均按实际返回角重新验算。初始最大梯度分量为 $5.458\times10^{-5}$，接续后所有起点的最大值为 $4.915\times10^{-8}$。本机重放的 360 条记录在掩码、退出码、步数、调用数和最佳名义分数上与旧记录一致，120 组总冠军的相位、功率与名义值也完全吻合。

两个具体设置可以解释为什么不能只看退出码。

- **S051，三次都在第 130 步停下。** 掩码 16 的留余量最低 SINR 从 1.004166163179926 提到 1.004166687385087，是全部起点中最大的单次改善，约 $5.242\times10^{-7}$。但同设置下掩码 0 原先就有 1.004166687381108，接续后选到的最好值为 1.004166687385098。三选一后只差约 $3.990\times10^{-12}$。最弱者仍是用户 4，但另两人也在最低值的 $10^{-9}$ 以内。
- **S094，先前唯一轻微越过阈值的总冠军。** 原掩码 8 是按未缩放名义成绩选中的，初始角梯度无穷范数 $6.2093\times10^{-8}$。接续 5 步后，实际返回角降至 $1.9734\times10^{-8}$，该次最高名义试探角为 $2.4483\times10^{-8}$ 以内。按留余量成绩选优时，同组的掩码 0 在第一轮已略高，接续后掩码 16 最好，整组最低 SINR 只增加约 $1.10\times10^{-13}$。此类微小差异不足以推荐特定掩码。

## 先区分历史记录与新重放

[先前的符号筛选](../sign_search.py)逐设置记录三次求解的初值、返回分数、最佳试探分数、步数、函数调用数和退出码。360 次中有 100 次为预算停止，另外 2 次返回其他非成功码。每个设置只存下三次搜索中总冠军的完整角度和功率，且总冠军可能来自一次未被线搜索采用的试探。**其余旧终点的角度和功率无法从几个分数反推。**

本实验先从[设计参数](../../../../../updated/clean_model.py)与[逐单元距离](../../../../dense_links.py)重放同一搜索，保存本次每个求解器返回角以及该次记录最高分的角度。两组角逐位相同时共用一份记录。完成接续后才引入历史资料，检验与旧分数、旧总冠军相位及功率的一致程度。即使分数和退出码完全一样，重放角度也有独立的来源。[旧价格界和旧赢家](../README.md)保持原样。

每个用户有 25 个连续弧度角，同一用户在各星上共用一组指令。三星各用 $4\times4$ 阵列，每星上限 50 W。单星位置为 1.25° 或 2.5°，阵列为 $6\times8$ 或 $4\times12$，上限 150 W。两边均采用地面 Rician 因子 10 dB，低轨因子 0 或 20 dB，保护站干扰门限从 0.01 至 0.12，按接收机热噪声归一化。共 24 个三星设置和 96 个单星设置。配对中同一个三星设置复用四次，96 对不构成 96 组独立随机样本。

## 怎样判定需要接续

1. **同预算重放。** 每个设置先逐一给 64 种正负符号定价，按最低线性 SINR 排序，选前三名。每次 L-BFGS-B 的迭代、函数调用、单步线搜索与记忆长度设置分别为 130、360、40、16，`ftol=1e-15`，`gtol=1e-10`。每次重新求功率。符号只决定起点，随后全部 150 个相位可自由移动。每个起点的最高名义试探值单独保存。
2. **物理复评。** 逐一在实际返回角和不同的记录最佳角重解功率，核验六个用户、各星瓦数、保护站泄漏与全部候选流的价格。用增广方程和迹微分独立计算真实角梯度。两种梯度的最大绝对分量均须不超过 $5\times10^{-8}$ 每弧度，还要通过[功率和数值稳定性检查](DERIVATION.zh.md)。仅看退出码会混淆迭代上限、函数平台与角度驻点。
3. **有条件接续。** 每次初始搜索留下的不同命令中，只有未同时满足上述检查的才原角重启一次。清空拟牛顿记忆，将迭代、函数调用、每步线搜索与记忆长度设置为 520、1440、40、32，`ftol=0`，`gtol=2e-9`。这个梯度参数比第一轮内部参数宽，仍比统一复评门槛小 25 倍。关闭相对改善阈值也无法消除零改善或线搜索失败。该对照检验的是**增加预算并调整停止设置**的实际作用，不能把差异全归因于迭代次数。
4. **保留退路。** 比较留出 $10^{-7}$ 功率余量后的最低线性 SINR。先在每个设置内比较符号起点得到的控制，再与以前的三个家族合并。同分时沿用先列出的控制。额外报告通过一阶检验的最好符号控制及其代价。方向导数试探不参与排名。候选筛选不读取原论文纵坐标、架构胜负或历史解。

函数调用数按实际执行计，求解器可能为完成一次线搜索越过调用参数。两个阶段均保存求解器报告的分数、按实际返回角重算的分数和所有试探中的最佳名义分数。实际返回角和记录最佳角进入留余量复评，不会在所有中间试探中重新按余量成绩挑选。

[逐次记录](starts.csv)中的两个异常退出为 M046 掩码 8 和 S035 掩码 0，接续阶段是 S082 掩码 8 和 S091 掩码 16。四个角梯度最大分量均小于 $4.89\times10^{-9}$，没有把求解库的异常码改写成成功码。各个起点在接续并允许回退后保留的控制也都通过了角度和价格检查。单起点口径下 11 个增量高于 $10^{-8}$。切换到每设置三选一后，所有增量均低于 $10^{-10}$，96 对架构的实算比值变化不超过 $4.343\times10^{-12}$，没有翻转。三星最宽的全相位浮点相对上界间隙依然约 10.18%，单星约 0.851%。本次结果支持这批三起点选择对续算预算不敏感，仍不能由此证明已经找到全局最优。

## 交叉复算和开销

Python 对 421 个初始控制、71 个接续控制和 120 个重新定价的旧赢家做了 612 次独立检查。按记录计数，历史赢家与新重放中重合的角度仍分别检查。所有功率基都通过数值条件，24 条记录有多项绑定资源。重建梯度与原梯度的最大逐分量差小于 $3.87\times10^{-15}$。两条方向上的 1,224 项差分检验无数值活跃集合变化，较小步长的中心斜率与解析值最大差约 $1.54\times10^{-10}$。把步长减半后误差在个别位置反而变大，详见[差分表](probes.csv)。

[MATLAB 复核](native.json)重新建立了 492 条重放和接续控制的几何与功率方程。2,952 项用户 SINR 与 Python 的最大绝对差约 $2.46\times10^{-10}$，角梯度无穷范数最大差约 $3.11\times10^{-9}$，零个梯度过线判定分歧。未留余量时归一化资源最大超额约 $4.62\times10^{-11}$。留出共同余量后，各星最小余量超过 $4.99\times10^{-6}$ W，保护站最小余量超过 $9.99\times10^{-10}$ 个接收噪声单位。**三选一后的最大增量远小于跨语言逐用户计算的最大偏差**，这些末位差异不宜解读成实际可辨的服务改善。

| 环节 | 实际迭代步数 | 固定角功率定价调用 | 本机耗时 |
| --- | ---: | ---: | ---: |
| 初始重放 | 27,328 | 39,817 | 40.62 秒 |
| 接续 | 2,160 | 2,949 | 4.74 秒 |
| 重算表图和定向扰动 | 0 | 13,308 | 21.24 秒 |
| 再核验一次表图 | 0 | 13,308 | 21.17 秒 |
| MATLAB 几何与功率复算 | 独立牛顿方程 | 492 条控制与 48 次双侧抽测 | 43.20 秒 |

初始定价含每组 64 个符号、3 次初始扰动核对、一次总冠军回代、31,236 次求解器调用和 421 次命令冻结。接续含 46 次种子重新定价、2,832 次求解器调用和 71 次命令冻结。短测试独立运行约 1.32 秒。耗时采用含程序启动的墙钟时间，各 Python 阶段均附带六项短测试，调用总数仅统计表内研究步骤。三星和单星分别采用通用价格求解和正矩阵特征值法，一次定价的代价并不相同。

## 复现和检查

保留完整的 `origins/coop` 目录。在本目录用 Python 3.12.16、NumPy 2.3.5、SciPy 1.18.1 运行。建议将 OpenBLAS、MKL 和 OpenMP 线程数都设为 1，避免并行归约次序影响接近机器精度的分支。第一条为六项短测试，第二条检查已发布命令、重算全部 64 选 3、方向导数与图表，不做外层最优化。

```sh
python -B test_sign_resume.py
python -B analyze_stop.py
```

从头重放与接续时指定新目录，下面各行共用该目录。前两步无需历史结果，第三步才读取原有菜单、配对关系与上下界，最后一步从新控制重新核验新表。

```sh
python -B freeze_sign.py freeze --out fresh
python -B freeze_sign.py extra --out fresh
python -B analyze_stop.py --root fresh --save
python -B analyze_stop.py --root fresh
```

也可逐段为前两步指定 `--start 0 --stop 24` 与 `--start 24 --stop 120`。索引从 0 开始，右端排除，边界须为 8 的倍数。顺序依次为 M035–M046、M055–M066、S000–S095。程序拒绝覆盖已存在的输出。优化器版本、线性代数库和 CPU 指令可能改变迭代轨迹，尤其影响同分候选之间的选择。请用本机新结果的 `--save` 输出做核验，另对照 `starts.csv` 中的历史分数列。

在本目录用基础 MATLAB 运行[独立复算](check_sign_resume.m)。默认检查本目录内的冻结和接续角，第二行用于刚生成的目录。通过[几何入口](../../../../check_exact.m)重建每条三维链路，独立建立二阶与四阶矩、重解活跃功率方程、检查未用流价格、评估所有角导数，并抽取同基差分。

```matlab
check_sign_resume()
check_sign_resume('fresh')
```

## 查表

- 每个 `freeze-*.json` 包含八个物理设置和三次搜索的完整保留控制。`extra-*.json` 只记录实际追加的搜索，空数组表示原测试已经通过。命令编号如 `r08` 表示符号掩码 8 的返回角，`b08` 为同次不同的最高名义分试探角。`r08-b08` 为从 `r08` 接续后的最佳试探角。若试探角与返回角相同，`trial` 为空，统一引用相应的 `r` 记录。
- [逐次记录](starts.csv)按设置和初筛名次排列。`old_*` 是历史分数与日志，`reported` 是新求解器报告，`returned` 与 `post_returned` 均按返回角重算。`post_*` 跟踪原返回角这一条支路，无须接续时沿用。`kept` 可在本起点的返回角、最佳试探角及两者接续结果之间择优。`qualified` 表示通过全部判据的最好符号控制，`qualified_loss` 为采用它损失的留余量最低 SINR。
- [每次追加](extensions.csv)的 `seed` 指向实际重启的命令。`returned_delta` 是名义分数变化。`kept_delta` 为本种子允许回退后的留余量变化。`nominal_floor_delta` 用本次新命令的近满载可行分数减去种子固定角的功率上界。
- [物理与导数](controls.csv)含六个留余量 SINR，用户编号从 1 开始。名义值 `beta`、直接回代值 `physical`、原价格界 `bound` 与独立价格界 `dual` 处于同一固定角度。`grad`、`legacy` 是增广方程和原求解器的角梯度无穷范数。`old-sign` 是在旧赢家角度重新定价的检查行。旧功率的直接回代另列于设置表。`axis` 按用户优先从 0 至 149 编号。[两方向、两尺度](probes.csv)中的 `switched` 标记数值活跃集是否发生改变。
- [逐设置](cases.csv)的 `replay_*` 对应最高名义分试探。`before_lower` 与 `after_lower` 比较符号搜索在两种预算下保留的留余量分数，`pre_lower` 与 `lower` 都允许回退到旧的 `pool`、`matched` 和 `signed` 三个家族。`weakest` 与 `rate` 属于最终合并结果，`after_weakest` 与 `after_rate` 属于接续符号结果。若多人的 SINR 近乎相等，编号变化很容易由极小的功率余量引起。
- [架构表](architecture.csv)取三星除以单星。`baseline`、`extended`、`retained` 依次对应上述符号重放、符号接续、合并回退三种结果。连续相位全局最优值的比值区间分两组给出。浮点区间使用新回退下界和[原全域上界](../signs.csv)，整数区间与胜负直接引用[独立证明](../interval/README.md)，与本次局部求解无关。两个实际可行值的比值不必落在两项全局最优之比的区间内。

## English

This audit concerns the minimum linear SINR of six independent MR-TTS users, with one common 25-angle vector per user across spacecraft. The original search saved one winning control per setting and three scalar optimization logs. Only a fresh run can supply angle vectors for every return. The two optimizer phases never read the older score tables.

Of the 100 runs stopped by the original budget, 54 passed the physical and angular checks at return. Extending the other 46 brought the total from 314 to all 360 passing. The largest gain for one start was about $5.24\times10^{-7}$. After selection among three starts it was below $4\times10^{-12}$ across the 120 settings, smaller than the maximum per-user cross-language discrepancy. The identity of the weakest user after that selection did not change.

Run `python -B test_sign_resume.py` for six short tests and `python -B analyze_stop.py` to validate the archived commands. To regenerate, run the four commands above using a fresh directory. The first pass screens 64 sign choices and refines three per physical setting. The second pass reprices and restarts only controls missing the numerical stationarity and power tests. The reporting stage compares the old scores, recomputes all historical fallback controls, and reports the cost of asking for an eligible stationary alternative. MATLAB's `check_sign_resume()` uses the physical input grid and the saved commands. Its optional argument selects another data folder.

All displayed service comparisons use a power factor of $1-10^{-7}$, with six per-user SINRs, rates in bit/s/Hz, satellite powers in watts, and leakage relative to receiver noise. A small angle gradient diagnoses a local first-order condition. Bounds on the best continuous-phase values require separate arguments. The rigorous architecture ordering comes from the [independent interval calculation](../interval/README.md).
