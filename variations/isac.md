# 旋转阵列通感 · 感知权重改变后，哪些控制还能沿用？

[试验程序](isac.py) · [原始双信道示例](../replay/solve_one.py#L88-L110) · [主模型推导](../replay/origins/isac-kkt/theory/README.md) · [图 17 的完整权重实验](../replay/origins/isac-kkt/README.md)

**English abstract.** On each of two fixed channels, we independently optimize the digital precoder, RIS phases and two mechanical orientations for each requested sensing weight. Every resulting control is rescored at every receiving weight on the same channel. The common finite set gives an upper envelope of affine utilities. Its selected rates and normalized pattern errors are nonincreasing in the weight. This ordering concerns the candidate set only. The two in-sample channels do not measure performance on new channels.

## 如何运行

从仓库根目录运行，输出目录用新名称。

```sh
python -B variations/run.py isac --values 1 10 37.5 --output new-isac
```

可给 1–5 个不同权重，范围 $0.1\le\rho\le100$。10 是[设置 42](../replay/origins/isac/plan.py#L62-L95) 的原权重，37.5 位于论文图 17 的 30、40 两档之间。权重表示误差的计分代价。若 NMSE 降低 0.01，和速率保持不变，$\rho=10$ 时效用增加 0.10，$\rho=37.5$ 时增加 0.375。

**固定条件。** 采用图 3 双转方案的 30 dBm 点。基站为 $2\times2$，RIS 为 $6\times6$，两名用户，指向性指数 $b=2$。波长 0.1 m，阵元间距 0.05 m，阵心分别为 $(0,0,0)$ 和 $(10,0,0)$ m。每端三个欧拉分量各限于 $\pm90^\circ$。两列通信流与四列感知流合计使用 1 W，反射系数模长为 1，每用户噪声功率 0.001 W。所有权重都取[同一份输入](../replay/origins/isac/draws/m4k2.csv#L1-L2)的第 1、2 行，复用同一批路径、起始正交列和姿态候选规则。起点评分随权重改变，故进入第一轮的控制可能不同。

## 同一物理状态的三个指标

用 $F$ 表示用户和感知方向的有效信道列，$W$ 为六列数字波束，$Y=F^H W$。前两行计算和速率，单位为 bit/s/Hz。所有非期望列均计入干扰。后 66 行逐行求总功率 $p_i$。目标 $d$ 仅在方位和仰角为 $(36^\circ,27^\circ)$ 与 $(144^\circ,9^\circ)$ 处取 1，其他位置为 0。[角度网格](../replay/origins/isac/channels.py#L44-L49)保留方位的两个端点。

$$
\begin{aligned}
R &= \sum_{k=1}^2\log_2\left(1+
\frac{|Y_{kk}|^2}{0.001+\sum_{j\ne k}|Y_{kj}|^2}\right),\\
p_i &= \sum_{j=1}^6|Y_{2+i,j}|^2,\qquad
a=\frac{d^Tp}{p^Tp},\\
E &= \frac{\lVert ap-d\rVert_2^2}{d^Td},\qquad
J_\rho=R-\rho E.
\end{aligned}
$$

$E$ 是尺度拟合后的方向图 NMSE。数值筛选要求 $d^Tp>10^{-14}$、$a>0$，没有额外的绝对照射功率保证。$J_\rho$ 用于择优，可为负值。[物理模型](../replay/origins/isac/model.py#L101-L138)在不同权重下保持不变。

## 两层比较

1. 每一档独立运行[分块与联合一阶更新](../replay/origins/isac/experiments.py#L49-L71)，再按信道独立运行[联合二阶更新](../replay/origins/isac-kkt/newton_phase.py#L106-L206)。三阶段上限依次为 12 轮、360 步和 140 步。`direct` 取本档两条信道**二阶之后**的效用均值。权重之间不传递起点。
2. 解出全部候选后才开始重选。对于同一条信道，逐个重算所有终态在接收权重下的真实效用和投影残差。保留整个控制元组 $(W,\phi,\theta)$，不能按用户或指标拼接。精确数值并列时优先本档，否则用输入顺序靠前者。`best` 取每条信道上最大效用的均值。本档候选始终在内，故 `best` 不低于 `direct`。增加权重档位也会增加这个候选池的搜索成本。

对任一固定信道，令训练档 $h$ 的终态给出 $(R_h,E_h)$。每个接收权重 $x$ 都从同一有限集合择优，故 $V(x)=\max_h(R_h-xE_h)$ 是凸且非增的分段线性函数。取 $x<y$，两档入选指标分别记作 $(R_x,E_x)$、$(R_y,E_y)$。将两个控制互相带入对方的目标，

$$
\begin{aligned}
R_x-xE_x&\ge R_y-xE_y,\\
R_y-yE_y&\ge R_x-yE_x,\\
x(E_x-E_y)&\le R_x-R_y\le y(E_x-E_y).
\end{aligned}
$$

若 $E_x<E_y$，最后一行的下界会大于上界。因此 $E_x\ge E_y$，又因 $x>0$，有 $R_x\ge R_y$。逐条信道成立的次序在平均后仍成立。程序逐信道核对每对权重，并检查

$$
(y-x)E_y\le V(x)-V(y)\le(y-x)E_x.
$$

核对上述不等式时容许 $10^{-9}$ 的浮点偏差，择优时直接比较未作显示舍入的效用。给单个权重时只有本档候选，无跨档次序可检验。结论依赖同一物理可行域和相同候选集合，独立局部解不必满足该次序。若同时改变功率、角限、信道或服务下限，必须另查可行性。这一试验不证明连续控制问题全局最优。

## 如何核对日志

- `evidence.runs` 按训练权重排列。每条 `samples` 记录保存 `pre` 的起点、分块和联合一阶统计以及 `newton` 的二阶结果。`W` 是按行展开的 $4\times6$ 复矩阵，`phase` 是 36 个复反射系数，复数均按实部、虚部存放。`angles` 是两端的六个弧度值。`evidence.paths` 保存两条信道的方向和复径系数。
- `rows[].details.samples` 按第 1、第 2 条信道排列。`cells` 按 `evidence.weights` 顺序保存各来源在接收档的效用及波束、相位、转角残差。`winner` 是从 0 起算的来源下标，`origins` 是按信道顺序排列的来源权重。`direct_rate,direct_nmse` 和 `best_rate,best_nmse` 分别是本档和入选控制的两信道均值。
- `pre.joint_stop` 标记连续小变化。二阶 `reason=residual` 才表示普通投影残差最大值不超过 $10^{-5}$。`budget`、`no_progress` 和 `roundoff` 均保留。`horizon` 只测转角块，靠近掠射时使用[保持当前可见性分支的约束](../replay/origins/isac-kkt/horizon.py#L26-L109)。候选转入新权重后，约束仍满足但原停止判定不能照搬，查看 `receiving_residual`。`minimum_cosine` 和分支检查保留每端的两条桥接方向，即使其中一条对端被遮蔽。它们不能排除切换可见性后的改进。
- 含 10 时，`evidence.reference` 沿用[原示例记录](../replay/example-results.json)的字段。顶层三项均值取自**二阶之前**，`second_order` 列出两条信道各自的二阶结果。与 `direct` 对照应取 `second_order` 中两个效用的平均。未指定 10 时不额外增加该档。
- `validate` 仅用标准库，从记录的路径和复控制独立重建有效场、速率、NMSE、发射功率、反射模长与机械限位，并核对候选表、退出分类和包络不等式。它不重新求导。

还有一项针对 `cells` 的交叉检查。对固定控制和信道，各块梯度随权重仿射变化。[普通残差](../replay/origins/isac/model.py#L174-L186)分别采用到功率约束外法向射线的距离、相位角梯度的范数、到角度盒法锥的距离，并乘以与权重无关的尺度。到固定凸集的距离是凸函数，故各残差关于接收权重也凸。给出至少三档时，程序检查相邻三档中间的残差是否位于两端连线之下或线上。记这三个残差为 $a,b,c$，容差取 $10^{-7}(1+\max\{a,b,c\})$。此项只核对同一控制在不同接收权重下的残差，跨档换选之后没有对应保证。

两条信道同时用于优化与评价，适合核查实现及单次重选效果，不能当作样本外检验或原图 100 次仿真的替代。
