# 六篇论文的版本、差异与复算

[上一版公开快照](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/f7c3b25b3dd763ef3b45e4553a0c403cc00c218e) · [逐图入口](coverage/GALLERY.md) · [问题清单](ISSUES.zh.md) · [公式推导](THEORY.zh.md) · [错误、修正与新算法](CORRECTIONS.zh.md) · [从头重算](RUN.md)

需要引用旧结果时，可直接打开上方不可变的提交。当前目录还并列保留可公开的旧实现、修正值和扩展实验。若一条曲线只在某个版本有原始数值，就只对该版本作历史解释。论文中的图、早期硬盘里的程序和上一次开源实现可能各不相同。

## 先选需要回答的问题

| 工作 | 怎样解释先前结果 | 修订后采用的主计算 | 额外预算或新问题 |
|---|---|---|---|
| 卫星热点 | [25 W、图 10 与历史参数](origins/hotspot/HISTORY.md) | [100 W 下图 2–9 和图 10 通用参数对照](origins/hotspot/INSTANT.md) · [图 10 按表 I 的 LoS 参数复算](../fig10/README.md) | [延长预算](origins/hotspot/continuation/README.md) · [全相位界](origins/hotspot/theory/README.md) · [切换开销](origins/hotspot/fairness/switches/README.md) · [图 10 未取整区间](origins/hotspot/precision/README.md) · [未知间距保证](origins/hotspot/pitch/static/README.md) |
| 多星多 RIS | [带方向符号的前一版](origins/coop/updated/README.md) | [统一复相位的图 2–12](origins/coop/propagation/README.md) · [图 13 计时](origins/coop/clock9/README.md) | [相邻预算复用](origins/coop/propagation/adjacent.csv) · [图 4、5 相位精修](origins/coop/polish-figures/README.md) · [安装朝向与逐步功率检查](origins/coop/mount/README.md) · [离地高度](origins/coop/elevated/README.md) · [逐单元重算](origins/coop/spherical/README.md) · [同预算与联合上界](origins/coop/spherical/pool/finish/global/README.md) · [瞬时匹配的严格区间](origins/coop/spherical/pool/finish/matching-bound/interval/README.md) |
| 可移动天线 | [历史程序与输入](origins/ma/PROVENANCE.md) | [图 3–18 与基线](origins/ma/GUIDE.zh.md) · [图 19、20 全网格](origins/ma/fullgrid/GUIDE.zh.md) | [重选功率](origins/ma/LOADING.md) · [独立散射](origins/ma/robust/README.md) · [连续多起点](origins/ma/restart/GUIDE.zh.md) · [等功率遍历速率](origins/ma/inverse/README.md) · [正交上界](origins/ma/inverse/MULTISTART.zh.md) · [共用孔径约束](origins/ma/inverse/aperture/README.md) |
| 可旋转阵列通感 | [首次独立计算](origins/isac/RESULTS.md) · [前次筛选](origins/isac/FINAL.md) | [第一次联合选择的图 2–17](origins/isac-kkt/README.md) | [入选后残差](origins/isac-kkt/selected/README.md) · [同一服务门限](origins/isac-kkt/service/README.md) · [立体角误差](origins/isac-kkt/sector/README.md) · [转用后再优化](origins/isac-kkt/receiving/README.md) · [多轮比较](origins/isac-kkt/receiving/rounds/README.md) · [合并图与数据](origins/isac-kkt/receiving/final/README.md) · [多轴联动检查](origins/isac-kkt/receiving/coupled/README.md) · [三种桥径相位](origins/isac-kkt/bridge/README.md) |
| 可移动超表面通信 | [论文版本与早期对照](coverage/README.md#mis-communications) | [实际位移下的图 7–11](origins/mis/LINKS.md) | [图 8 精确解](origins/mis/communication-theory/FOUR_CELLS.md) · [位移预算](origins/mis/travel/README.md) · [给定行程重新设计](origins/mis/travel/joint/README.md) · [严格界](origins/mis/travel/joint/interval/README.md) |
| 可移动超表面感知 | [信号模型与噪声标度](origins/mis/ECHO_MODEL.md) | [图 2–14](origins/mis/ECHO.md) · [按距离展开的图 15、16](origins/mis/illumination/README.md) | [等预算多起点](origins/mis/allstarts/README.md) · [连续角度检查](origins/mis/peaks/README.md) · [公共相位优化](origins/mis/sensing-theory/README.md) · [两段传播和有限字](origins/mis/illumination/README.md) · [硬件基本界](origins/mis/illumination/ceiling/README.md) · [加入停点干扰](origins/mis/illumination/ceiling/priced/README.md) · [全部优势下限](origins/mis/illumination/ceiling/comparison/README.md) |

## 一条命令核对六篇的数值差异

在仓库根目录使用 Python 3.12。以下命令只用标准库。第一条打印 72 项对照。第三条将结果写入新的 CSV，已存在同名文件时会停止。

可直接查阅[六篇的 72 项对照](NUMBERS.zh.md)或[完整数值 CSV](values.csv)。其中 32 项记录了配对标准误。其余行包括单点、计数、最弱用户和上下界的变化。执行 `python -B replay/value_table.py` 可从数值记录重建各项，核对表格、差值、样本数和显示精度。

```sh
python -B replay/compare_versions.py
python -B replay/compare_versions.py --paper cooperative-satcom
python -B replay/compare_versions.py --csv comparisons.csv
```

[对照程序](compare_versions.py)读取计算结果与数值表，检查样本编号、用户最小值、功率、权重和指标恒等式，并从四个阵元的复响应验证通信图 8 的分组。它既不读取历史图，也不代替全量优化。要看求解，按[运行指南](RUN.md)从信道、初值和参数生成新结果。

`difference` 为右侧减左侧，数值单位由 `metric` 指明。`difference_se` 是配对差值的标准误，未给标准误的项目留空。单点的最弱用户 SINR 用线性比值，扫参的相对变化用百分数。参数档位不能当成独立随机样本。通感效用与和速率越大越好，归一化误差越小越好。

## 六个数值例子

### 卫星热点 · 为什么曾经看到很大的收益

固定图 4b、六个热点用户、卫星莱斯因子 20 dB、同一批 1,000 个信道和第 100 轮。比较候选的严格正号检查与完整对数定义域时，先把 1 合入常量的早期重建给出 +1.941690 bit/s/Hz。直接算候选量并用稳定对数后只剩 +0.017026，标准误 0.004225。额外处理乘积下溢后为 +0.015914。这个差别反映了[不同的数值筛选方式](origins/hotspot/qrcontrast/README.md)。同一工作点用联合搜索替代交替法并增加预算，平均增加 0.160396。它回答了另一个问题。

### 多星多 RIS · 为什么还要再解一次功率

图 4 末档，每星 50 W、保护限额 0.12。统计匹配的最低 SINR 由 9.10215 提至 9.72358，瞬时匹配由 9.06596 提至 9.62384。任意统计波束已经在 13.42315 附近。对每个输入相位先算功率优化上界，能区分相位改进与重新分配功率的效果。图 4、5 共 72 项中有 51 项超出了全部输入相位上界至少百万分之一。[原解](origins/coop/propagation/curves.csv)和[精修解](origins/coop/polish/results.csv)的搜索开销都应计入。这里没有声称相位已经全局最优。

图 11 的 M045/S088 两个早期局部解之比为 39.53。统一候选预算再优化后，线性比值约 19.66。对瞬时匹配，两侧各自的最优最低 SINR 之比经[整数区间检验](origins/coop/spherical/pool/finish/matching-bound/interval/ratios.csv)处于 19.38764 至 21.53454。保留旧值便于核对求解过程，解释架构收益时请使用相同预算和双侧界。

[固定原预算后接续](origins/coop/spherical/pool/finish/matching-bound/continuation/README.md)逐个保存求解器的返回角和不同的最佳试探角。两套预算各自按每设置三选一，最低线性 SINR 的最大提升小于 $3.991\times10^{-12}$。这批数据中的大变化主要来自选好初值和共享候选，继续收紧单个局部解的作用小得多。

### 可移动天线 · 位置、数字功率控制分别贡献多少

六天线、五用户、线性莱斯因子 6、1 W、50 个布局。功率控制策略没有配平时，[移动减固定的估计](origins/ma/loading-checked.csv)为 +0.56612 bit/s/Hz。保持移动端原最大比传输规则，改用更强的固定端功率优化，估计变为 −0.19832，标准误 0.25446。两端都允许自适应功率，估计变为 +2.88083，标准误 0.18174。评价位置收益要先固定数字功率策略。

### 可旋转通感 · 改进效用与改进各分量是两件事

30 dBm、方向性指数 2、权重 10、两端均能旋转。对相同 100 个信道，效用从 7.01776 经本档二阶更新达到 7.03032，再从可迁移的同信道设计中取优得到 7.12744。合计变化 +0.10968，配对标准误 0.04986。和速率从 9.21855 提至 9.41387，误差从 0.22008 升至 0.22864。权重为 10 时，速率增量超过误差代价。三个数都来自[同一个实际选择](origins/isac-kkt/coordinates.csv)。多求一组候选会增加计算开销。

[桥径试验](origins/isac-kkt/bridge/paired.csv)的 30 dBm 截面有独立预算。把复场的表面侧共轭转置换成普通转置，余弦振幅、双转时，直接转用指令平均损失 5.0024 个效用单位，单独补偿表面相位后损失 0.0066。两边都独立求解时，差值为 −0.0246，配对标准误为 0.1717。这个对照不足以替硬件选定唯一的角度定义。

[合并版](origins/isac-kkt/receiving/final/README.md)在相同设置继续处理转入控制、可见性边界和机械限位，平均效用达到 7.20461。额外的[联动转角](origins/isac-kkt/receiving/coupled/README.md)按单独的准入阈值评估。图库以首次联合选择为图号入口，同时链接后两版。

### 可移动超表面通信 · 保留原分组还是让用户自由选位

四方向按 −60°、−20°、20°、60° 排列。图 8 取相同的阵元、增益和相位限制，[分组约束下重新求最优相位](origins/mis/communication-theory/FOUR_CELLS.md)得到最低线性 SNR 0.10765928。允许重新选择位置后，解析最优为 0.13356521，主仿真达到同一水平。反馈给硬件的停点序列分别为 4、3、3、4 和 3、3、4、4（从 1 开始）。两套设计都要重新确定阵面相位。

图 10 用 144 个单元，8 人。给动层 12 步时，固定原相位和联合设计的最低信噪比分别为 11.36974 和 31.47842。后者超过同总数静止方阵上界 29.45489。[全部位移预算](origins/mis/travel/joint/interval/README.md)另有九个可以证明整体最优的例子。

### 可移动超表面感知 · 相位偏移的对照

取 20 × 20 的第一层、16 × 16 的第二层、九目标、30 dBm。固定舍入后的停点，改变移动层的一个公共相位。单脉冲间隔解释下，最弱目标 SINR 从 0.80501 提至 4.64576 dB。存档系数下则从 13.31208 提至 16.81549 dB。两个变化要在[各自的归一化下](origins/mis/sensing-theory/phase-offset.csv)计算。位置数为一、完全覆盖的情形没有未覆盖部分与之干涉。此表只包含有非零行程的设置。

图 15、16 的有限比特对照保留原程序的正入射斜率，按物理距离展开的版本另算负斜率。图 16 单目标，存档归一化下的一比特最弱 SINR 从 19.42823 降到 18.34642 dB。连续滑动控制能逐元补偿入射，增量要看[同一传播模型下的算法比较](origins/mis/illumination/improvements.svg)。

## 何时能把结果放在一起比较

至少核对输入几何、信道分布、功率单位、可用信道信息、服务条件、随机样本、终止标准与尝试次数。噪声标度、最弱用户的平均顺序和分时占空比都可能改变问题定义。程序能算出数值、设计通过约束、达到停止条件和全局最优各有不同的判据。数据缺失或无法定位的部分见各篇说明。

引用具体结果时请记录 `git rev-parse HEAD`、目录、图号、参数与命令。需要复查较早公开版时，直接用[之前的提交目录](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/f7c3b25b3dd763ef3b45e4553a0c403cc00c218e/replay)。
