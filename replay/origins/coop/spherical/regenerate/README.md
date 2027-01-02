# 由几何参数重算合作卫星图 2–12 和全路径球面波对照

[计算入口](chain.py) · [数值阶段](stages.py) · [末轮复核](final_angles.py) · [相位上界](bounds.py) · [MR 双侧界](ratio_stage.py) · [交叉检查](check_run.py) · [负测](negative.py) · [English](#english)

本目录把原先分段使用的程序串到同一份新计算上。模型依据与增量结果见[球面波推导](../DERIVATION.zh.md)、[本档修正](../pool/finish/README.md)和[匹配搜索预算的比较](../pool/matched/finish/README.md)。输入为代码中给定的几何、传播、功率和随机种子规则。图 13 的处理时间请用[单独的 10/9 dB 基准](../../clock9/README.md)测量。本实验没有从图上采样，也无需在新主线中导入先前求得的波束或相位。

## 实际复算记录

[全链记录与文件摘要](summary.json)覆盖主线、AP、独立重复报价、匹配波束搜索及双侧区间。使用 Python 3.12.16、NumPy 2.3.5 和 SciPy 1.18.1，23 个计算阶段合计约 54 分 14 秒，不含最后的文件比对和首次失败的入口调用。计算进程先从源码生成结果，完成后才与仓库中原有的复现表和图比较。51 个 SVG、46 个 CSV 和 1 个 JSON 经过下述文本整理后全部一致。46 张表共 21,649 行，不含列名。其中 6 张曲线表有 6,208 行。

[第一次核验](summary-ap.json)的 13 个阶段共约 27 分 51 秒，涵盖主线和 AP 的 49 个 SVG、31 个 CSV。追加 10 段花费约 26 分 23 秒。首轮的 80 份摘要和 13 组阶段结果在完整记录中全部保留。源码指纹覆盖 81 份文件，双侧区间另列 3 份源码的摘要。`wave`、`finite`、`mr-a`、`mr-b` 和 `mr-extra` 均没有上游数值输入。

| 核验 | 规模 | 本次结果 |
|---|---|---|
| 长链路近似与全路径球面相位 | 各 216 组配置 | 两边稠密回代最大绝对差分别低于 3.17e−12、4.24e−12 |
| 固定指令与重分配功率 | 各 1,152 个终点 | 重分配后固定方向价格证书均通过 |
| 局部搜索和扩大候选集 | 35,616 与 49,260 次报价 | 局部终点 45 个未过相位门限，扩大选择后有 73 个 |
| 对入选解重新优化 | 修正 73 项，连带更新 76 项 PA | 552 项相位检查均过，1,152 个终点物理回代最大绝对差小于 5.41e−12 |
| 等机会对照 | 240 项中 201 项先过，39 项补算 | 全部通过，构成 192 对架构比较 |
| AP 全相位分析 | 1,584 次价格评估，41,472 个流测试 | 独立整数区间程序验证 96 对严格次序 |
| 共享候选独立计价 | 552 行，49,260 条指令，329,736 次预算比较 | 报价复算与物理回代的最大绝对差小于 7.21e−12 |
| 匹配波束数值界 | 336 个价格证据，120 个补充求解 | 重建 6 张表、2 张附图 |
| MR-TTS 整数区间 | 120 个双侧界，10 种几何，29,952 条不等式 | 96 对均分离，三星胜 60 对，单星胜 36 对 |

新增候选能提高本档指标，也可能使未通过角度检查的解变多。末轮筛选以实际残差为准，全部 73 项保留了入选和修正记录。按原方案回缩发射功率后，有 25 项新可行值超过了先前整张有限候选表的上界。这表明继续调相有实际作用。该有限候选上界仅适用于当时的角度列表。

MR-TTS 的 24 个三星配置各自与 4 个单星配置比较。重复使用同一配置的 96 对不构成 96 个独立随机样本。取三星最优最弱 SINR 除以对应单星最优最弱 SINR，96 个比值中的最大值落在 [19.4531568872, 22.1256550676]。这只对[整数区间模型](../pool/finish/matching-bound/interval/README.md)规定的名义几何、反射面和匹配流成立，不能外推为总速率的最优比或普遍倍增系数。

## 本次复算中的修正

初次运行 `mr-extra` 在调用 [refine.generate](../pool/finish/matching-bound/refine.py) 时传入整张配置字典，函数要求单个设置，读取 `cfg.signed` 时即报错，未生成任何候选。已在 [bounds.py](bounds.py) 按设置传入 `grid[k]` 并从第一项重新求解这一阶段。这个错误发生在新增的复算入口。本次修正只涉及调用方式和记录核对，物理模型与求解算法均未改动。

完整记录的 `stage_sources` 逐段标出计算源码指纹。修正前已核验的 19 段都没有经过这个分支。[阶段记录核对](stage_revision.py) 只允许这 19 份特定的记录摘要从前一指纹过渡到当前指纹，并检查 81 个文件中除配置取值和记录验证所在的两个入口文件外，其他摘要全部一致。修正后计算 `mr-extra`、`mr`、`mr-integer`、`mr-ratios` 四段。用户从当前代码全新运行时，各段源码指纹一致，不使用上述过渡记录。最后比较的是数值文件与图，记录时间与历史代码版本不参与结果判定。

## 计算顺序

使用[项目环境](../../../../RUN.md)。从仓库根目录进入 `replay/origins/coop/spherical/regenerate`。任选有写权限的新工作目录，下面以 `run` 为例。每条命令完成一段，确认退出成功再运行下一条。命令行用常规 Python 模式并关闭字节码缓存。除查看计划、输入负测及核对现有输出外，计算需要 NumPy 和 SciPy。机器有多线程数值库时，建议在新 Python 进程中运行，每条命令都会在导入前把常用线程数设为 1。

```sh
python -B chain.py plan
python -B negative.py scratch-check
python -B chain.py smoke run
```

`smoke` 选择整个网格中只有一个预算的完整物理信道类。本版为 M047。该项完成两种传播模型、MR 第一轮刷新、联合搜索、扩大候选集、重新计价及必要的本档修正。它测试原函数和数据接口，不计入下列全量步骤。

```sh
python -B chain.py wave run
python -B chain.py finite run
python -B chain.py contrast run
python -B chain.py joint-a run
python -B chain.py joint-b run
python -B chain.py pool-a run
python -B chain.py pool-b run
python -B chain.py menus run
python -B chain.py finish run
python -B chain.py matched-a run
python -B chain.py matched-b run
python -B chain.py pairs run
python -B check_run.py run --out fresh-check.json
```

`check_run.py` 的最后一条命令只读新计算的封存记录和新数据。它检查依赖及全部产物摘要，逐行复核 6 个接收端、横坐标、最弱 SINR、速率、预算、给定相位的上界、图 11 与图 12 共用的控制对应关系，并解析 SVG。图 11、12 的跨架构比较还包括图 12 版面没有画出的纬度。由此得到的数值表和图在各自阶段的输出目录中。

### 每一步用什么数据

| 阶段 | 计算及核验 | 输出位置，相对 `run/阶段/coop/` |
|---|---|---|
| `wave` | 原主传播模型。卫星长链路使用切平面近似，反射面至用户保留球面相位。重新从 3 个起点求解并保护价格归一化。 | `propagation/` |
| `finite` | 独立的 3 起点全路径球面相位求解，另从参数恢复两类 MR 的首轮功率刷新，并和本次运行的 1,008 条首轮记录比对。 | `spherical/` 与 `spherical/pool/first/states/` |
| `contrast` | 在新 `wave` 控制上固定指令，计算真实路径相位，按功率和干扰门限统一缩放，再固定方向重分配功率。与全路径独立重优化比较。 | `propagation/long-links.csv`、`orbit.csv` 与 `spherical/paired.csv` |
| `joint-a/b` | 同物理信道、不同预算的动作可以共享。来自 `wave`、`finite` 和 MR 首轮的角度在各目标预算下重新计价。各方法只从本次筛选出的优胜角度开始局部优化。 | `spherical/pool/joint/states/` |
| `pool-a/b` | 把本次局部搜索结果加入原集合，逐指令逐预算重算功率与保护价格，保留每次报价。三星 PA 继承本档 AP 相位并重算系数。 | `spherical/pool/states/` |
| `menus` | 重建报价清单、优胜相位、预算关系，另用稠密物理模型回代 MR 首轮、联合优化和共享后的结果，生成图 2–12。 | `spherical/pool/` |
| `finish` | 复核全部 552 项相位控制的实际残差，仅对新计算中未过门限的项做角度和发射修正，重新定价受影响的 PA。检查全部 1,152 个端点，单列严格可行的功率回缩结果。 | `spherical/pool/finish/` |
| `matched-a/b` | 每种架构相同机会。只取新 `wave`、`finite` 和 MR 首轮里两边都有的方法，先比较 60 项，局部优化后比较 84 项。 | `spherical/pool/matched/` |
| `pairs` | 验证 10 组候选和 240 个入选解，按同一规则各自补算未过项。完整回溯每个源相位，计算 192 个架构配对。 | `spherical/pool/matched/` 与其 `finish/` |

联合与共享两轮 a、b 分别计算设置索引 [0,38)、[38,216)。等机会对照按完整信道组分成 [0,6)、[6,10)。设置划分不切断共享，每个分段都能读到所需的完整上一轮候选。等机会对照的生成先于与更大候选集的比较，在 `pairs` 中较大候选库只参与横向展示。两个方案的不同算量和试探次数不能解释为相同运行时间。

主图入口以 `wave` 为准。全部球面相位及额外预算的面板用独立文件保存。在各图层内，`figure-02.svg` 至 `figure-12.svg` 或 `figure-11.svg`、`figure-12.svg` 对应同层 `curves.csv`。`minimum` 和 `fixed_upper` 指线性最弱 SINR，后者约束固定指令下的发射优化。图 12 的 `value` 改用六用户 `sum_rate`，单位 bit/s/Hz。最弱 SINR 的界不能用于判定图 12 和速率的优劣。图 11 和 12 使用同一批公平设计。对照共享候选与局部精修先看同一设定的配对值，再看求解预算及停止状态。

## 可选的独立检查

先使用上面的主线和两套终态。以下三组可分别请求，任何一组都不会替换主线控制。

```sh
python -B chain.py ap run
python -B check_run.py run --include ap --out ap-check.json
```

`ap` 使用新 `finish` 的 AP 控制重新构造可行下界和全相位上界。由新 `pairs` 的末轮 `comparisons.csv` 提供架构配对，并核对打印的可达值。它还重新生成整数指令和价格并运行[独立区间检查](../pool/finish/global/interval/certify.py)。结果在 `run/ap/coop/spherical/pool/finish/global/`。只对指定模型的 AP 最弱 SINR 作判断，不能外推到和速率、其他阵列位置或所有通信架构。

```sh
python -B chain.py prices-a run
python -B chain.py prices-b run
python -B chain.py prices-c run
python -B chain.py prices run
```

`prices` 用[固定指令复核](../pool/certificates.py)独立重做共享搜索的全部 49,260 次定价与后继预算不等式。前三段索引分别为 [0,35)、[35,120)、[120,216)，这三段重新求解入选和落选角度的定价问题，单独计算每个预算比较中的三项误差。最后一条按本次控制表复核完整性。常规 `menus` 执行完整的筛选和稠密终点回代，不会额外复做这轮全报价求解。

```sh
python -B chain.py mr-a run
python -B chain.py mr-b run
python -B chain.py mr-extra run
python -B chain.py mr run
python -B chain.py mr-integer run
python -B ratio_stage.py run
```

`mr-a/b` 分别取 [0,120)、[120,336) 只按模型生成 336 个匹配波束价格证据。`mr-extra` 按独立的相位符号搜索构造 120 个补充候选。`mr` 重建两批界和图表，并核对新 `finish` 及 `pairs` 中的 MR 对照。详见[匹配波束上界](../pool/finish/matching-bound/README.md)。这些附图使用双精度程序得到的界。

最后两条另算严格区间。输出分别在 `run/mr-integer/coop/spherical/pool/finish/matching-bound/interval/` 和 `run/mr-ratios/coop/spherical/pool/finish/matching-bound/interval/`。两步均使用本次 `mr-extra` 的控制。

1. `mr-integer` 先按[几何假设](../pool/finish/matching-bound/interval/verify_mr.py)为每对指定一个待检验方向，计算该方向的 60 份可行控制和对面的 84 份上界证据，逐对要求下界严格超过对手上界。输出为 `separation.csv`。其中 `ratio_floor` 始终是胜方除以对方的下界。
2. [ratio_stage.py](ratio_stage.py) 是 `chain.py plan` 以外的单独一步。它读取同一轮的控制和第一步产生的 9 个证据文件，补齐其余 60 份控制和 36 份上界证据。复核每个配置的两端得到 `roles.csv`。若两侧最优值分别落在正区间 $[L_M,U_M]$、$[L_S,U_S]$，`ratios.csv` 始终按三星除单星输出 $[L_M/U_S,U_M/L_S]$ 的外包区间。程序要求全部区间严格在 1 的某一侧，依此推断胜方。最后才把重建的次序表摘要与第一步的摘要比较。新树不复制第一步的次序表。

## 输入隔离、复查与版本差异

`chain.py` 给每个阶段准备一个新的 `coop/` 工作树，只复制列出的 Python 文件和上游 `record.json` 明确列出的必要数据。求解器原有的相对路径只指向这个工作树，因此 `input_rows`、`selected`、`--lineage` 等默认位置都落在本次生成的数据上。每段结束时核对所有输入、文件摘要、来源和实际导入的模块。有效阶段须有完整 `record.json`。旧目录中与清单无关的文件不会进入新树。每段会单独复制必要的输入文件，保留每段的完整工作树便于核查。

`record.json` 中 `inputs`、`products` 分别保存相对于本阶段 `coop/` 的文件名和 SHA-256。`parents` 和 `lineage` 把全部来源绑定到上游记录，防止不同运行的同名控制被交叉使用。`data_opens` 记录求解期间 Python 对受查数据后缀的打开事件，包括新输出。除安装环境探测 `*.dist-info/direct_url.json` 的只读例外，受查类型在求解时禁止打开隔离树以外的文件。这是针对误读旧解的检查，不能代替可信软件环境或密码签名。不要把外部未知程序或记录作为可信来源。

`negative.py` 使用独立的小型测试文件。它验证缺父阶段、阶段标签错误、代码变动、混合来源、路径逃逸、记录缺失、缺首轮及已改写状态都被拒绝，也检查额外旧文件不会进入输入集。针对本次版本更正，负测还拒绝仅有旧指纹却没有原记录摘要、互换阶段标签和给新分支套用旧摘要三种情况。缺提交记录、覆盖同名目录或数值门限失败时会报错。若中断，保留完整阶段和原始异常记录。可将未完成的输出目录另行归档，再用同一入口从该阶段重新求解。源码、参数或运行环境改变后建议使用全新工作区。不同阶段不能并发写入同一输出目录。

历史图表对照仅在明确传入 `--reference` 后进行。下面的第二条需要所有可选分支都已完成。

```sh
python -B check_run.py run --include ap --reference ../.. --out comparison.json
python -B check_run.py run --include ap prices mr --reference ../.. --out all-comparisons.json --exact
```

核验脚本先验证本轮全链摘要。`--include mr` 需要上面的全部 6 个 MR 步骤。随后按文件比较并统一文本换行。独立计价分为 3 次计算，为匹配发布表的 6 个分段，检查 `case,method` 的唯一顺序、每行列数和数值有限性后按完整配置重新切分，逐行保留原始数字。报价汇总 JSON 仅删去字符串以外的排版空白，保留数字和键顺序。`native_price_hashes` 保存重排前的 3 份表及汇总摘要。`hashes` 保存按发布文件划分的文字摘要。

`differences` 列出每项差异。CSV 额外报告第一处坐标、标签变化和最大数值偏差，绝对 1e−8、相对 1e−9 仅用于差异分类。求解器自身的功率、门限与残差检查仍在各阶段运行，不用文本比较替代。上面第二条命令的 `--exact` 使任何文本差异都返回非零状态。还原 6 套坐标表的 6,208 行含多次展示的同一设定，不能作为 6,208 个独立样本。

浮点求解器版本变化可能改变活动约束和局部解。首轮功率运行调用次数、未通过残差的候选及连带 PA 数目以本次重新测得为准。联合相位的阈值仍为梯度无穷范数 5e−8，AP 还要求分块残差 5e−6。若本轮功率步数偏离 4,383 或本档补算数偏离这次参考计算的记录，脚本重新按实际清单检查和作图，部分历史诊断列会不同。`pending.json` 记录实际待处理项。若有未闭合的末轮解，控制与停止原因将保留，不能签发完成记录。局部残差通过仍不能证明非凸全局最优。

`ap` 进一步沿用原上界程序的完整一致性校验。若补算构成与原协议的 43 个 AP、5 个 MR-S、25 个 MR-TTS 或 76 个连带 PA 不符，或两种预算的 AP 可达值不能通过预定一致性校验，该扩展将停止。MR 的分离检验同样可能因证据未能隔开而停止。此时仍可检查已经完成的基础阶段，不会装入旧的价格或解来获得预期结果。

## English

The [complete run](summary.json) covers 23 stages, including every stage of the [first AP and main-chain check](summary-ap.json). The starting banks take no numerical inputs. All 51 SVGs, 46 selected CSVs and one price summary matched after the formatting adjustments below. The checks cover 6,208 chart coordinates. The new calculations selected the 73 pooled corrections and 39 matched corrections. Independent AP bounds separated all 96 pairs. The price audit repeated 49,260 offers and checked 329,736 budget inequalities. Under MR-TTS, two-sided integer bounds for 120 configurations placed three spacecraft above one in 60 of the 96 comparisons. One spacecraft led in the other 36. These are comparisons under the specified geometry and minimum-SINR objective. They share controls across pairs.

The first call to the regeneration wrapper for `mr-extra` passed a dictionary instead of one configuration to `refine.generate`. It stopped before producing any candidate. The corrected wrapper passes `grid[k]` and regenerated that stage from the beginning. The field `stage_sources` identifies the two source revisions. Exactly 19 sealed stages that never reached this branch were retained. The four remaining ones used the corrected wrapper. A new run uses the corrected version for all stages and never needs this record transition.

Run the commands above from `replay/origins/coop/spherical/regenerate` in a clean Python environment. Each invocation requests one named stage. Supply the same new workspace root, shown as `run`, throughout a run. `chain.py plan` lists direct dependencies and split ranges. `negative.py` takes a different new scratch directory. The diagnostic `smoke` uses one complete channel class and covers both propagation models, both pricing passes and the required angle corrections. It is separate from the full sweeps.

1. `wave` solves the main-paper long-link approximation from geometry under the guarded price update. `finite` independently solves all 216 all-path finite-distance settings and rebuilds the first MR refresh for all seeds. `contrast` reconstructs the held policy on finite links, clips all powers together when necessary, refits powers at fixed directions and compares with fresh reoptimization. These steps require no old commands or comparison tables.
2. `joint-a/b` and `pool-a/b` partition settings. Both halves use complete earlier candidate families. The joint search starts from the best newly priced command. The pool step adds optimized commands and reprices them for each target budget. `menus` checks the actual source angles, pricing decisions and physical metrics. `finish` recomputes missed residuals and refines only those controls, updating the associated PA baselines. Charts are under `run/finish/coop/spherical/pool/finish/`.
3. `matched-a/b` compare architectures with equal search opportunities, using only the common source methods. The larger menu never seeds that search. `pairs` verifies the lineage of all 60 and 84 offers per role and applies the same additional opportunity to each selected role. Compare the 192 pairs in `run/pairs/coop/spherical/pool/matched/finish/comparisons.csv`. Figure 11 uses minimum linear SINR. Figure 12 reports the six-user sum rate for the same fairness designs. A minimum-SINR upper bound cannot be read as a bound on this sum rate.
4. `ap` adds a phase-independent AP price search and independent integer interval verification. The optional `prices-a/b/c` and `prices` repeat all pooled prices independently. The optional `mr-a/b`, `mr-extra`, `mr` and `mr-integer` address matched-beam limits and physical controls. Their budgets are additional. The separate command `python -B ratio_stage.py run` completes the MR checks after `mr-extra` and `mr-integer`. It supplements the first interval witnesses, brackets both optima and determines each ordering from the interval of their ratio. Read `roles.csv` and `ratios.csv` in `run/mr-ratios/coop/spherical/pool/finish/matching-bound/interval/`. The ratio always has the three-spacecraft value in its numerator. Compare that with `ratio_floor` in `separation.csv`, which always places the winner in the numerator.
5. `check_run.py run` verifies the sealed dependency graph and all new products before checking chart coordinates. Use `--include ap` or `--include ap prices mr` to select completed extensions. Only `--reference ../..` reads previously released numerical tables and graphics. Add `--exact` to require exact text agreement. Text newlines are normalized. Three fresh pricing chunks are checked and regrouped into six files without altering any row. The pricing JSON has only whitespace outside strings removed for comparison, with one final newline. The original four digests remain under `native_price_hashes`. Floating-point paths can differ across systems, even under one version of the same algorithm. Reported residuals are local tests. The AP extension requires the original active-set counts and consistency between both AP search budgets. An unresolved residual, a changed comparison protocol or a failed separation test must remain visible.

Each stage uses a separate source-only copy populated with digest-checked inputs from the current run. Keep each `record.json` with its `coop/` subdirectory. Only the listed files are propagated. Release states are never a fallback. A stage refuses a reused output path. After interruption, preserve the failed folder separately and rerun only that stage against unchanged inputs. Start a new workspace if code or physical assumptions change.
