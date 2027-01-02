# 图 8、10、14 的停点归属核验

[主图结果](../ECHO.md) · [136 行对照](settings.csv) · [逐目标回波](targets.csv) · [误差和计数](summary.json) · [独立脚本](fields.py)

**实线看 `geo_`，下排看 `free_` 与 `geo_` 的差，虚线看被指定的 `opt_`。** 闭式相位、换停点和重新优化相位是三个不同的实验。旧表中的 `used`、`stationary`、`gradient`、`slack`、`rescaled_dB` 都随数值解保存。把它们归到同一行的闭式主曲线，会误判使用的停点数和是否检验了一阶条件。

**核验结果。** 对照 136 行、838 个目标记录，原表三组最弱 SINR 没有一行偏差超过 $10^{-7}$ dB。原表 `used` 与数值解完全一致，若误当作闭式主曲线的停点数就会读错 **46 行**。两组逐目标停点不同的有 96 行，差异不限于数量。闭式和重新选位的停点数分别有 46 行、39 行少于目标数。数值解中每个目标都用了不同停点，136 行均通过所选分支的一阶检验。

| 图 | 两种标度合计行数 | 闭式与数值解停点数不同 | 只换停点提高超过 $10^{-6}$ dB |
|---|---:|---:|---:|
| 8 | 48 | 12 | 24 |
| 10 | 40 | 10 | 19 |
| 14 | 48 | 24 | 29 |
| 合计 | 136 | 46 | 72 |

72 行改变了闭式分配，均提高超过上述阈值，其中单 PRI 为 35 行，存档系数为 37 行。改变所用停点总数的只有 34 行。三个图中共有 34 行数值解被画成虚线，这个相同的计数来自不同规则。

## 同一档设置如何看三列

以[图 10 旧表第 3 行](../figures/echo-10.csv#L3)为例。第一层 $10\times10$，滑动层 $9\times9$，功率 30 dBm，采用存档系数。按方位角、极角列出目标，依次为 $(0,30),(90,30),(0,70),(90,70)$，角度单位为度。

| 相位与停点 | 逐目标停点，零起点 | 不同停点数 | 最弱 SINR，dB |
|---|---|---:|---:|
| 闭式相位，几何取整 | 2 1 2 1 | 2 | −29.692235 |
| 闭式相位，按 SINR 重排 | 0 0 2 1 | 3 | −4.789791 |
| 数值相位，按 SINR 选位 | 3 0 2 1 | 4 | 20.619537 |

主曲线采用第一行。旧表的 `used=4` 对应第三行。图 10 只把边长差为 4 的数值解画成参照虚线，本例边长差为 1。[新表该行](settings.csv#L51)显示重排后第一、第二个目标改为共用停点 0。每次照射都必须把其余三个目标的回波计入干扰。

停点数还给出一个无需优化器的检查。若两个目标共用同一停点，设该处两者的线性回波为 $P_i\le P_j$。较弱者的比值至多为 $P_i/(1+P_j)<1$，最弱 SINR 必须低于 0 dB。程序对三组选择都做这项检查。

## 数据和编号

- [settings.csv](settings.csv) 中 `figure,point0,scale` 唯一指定一行。停点列表与目标顺序一致。`geo_` 对应原表 `geometric_dB` 和 `value_dB`，`free_` 对应 `reassigned_dB`，`opt_` 对应 `optimized_dB`。各组 `*_used` 为该组实际用到的不同停点数。`opt_dotted` 为真时才有虚线数值参照。`opt_power_index0` 对应 [power](../power/) 中的物理设置编号。
- [targets.csv](targets.csv) 在上述三项上另加 `target0`。每组 `signal` 和 `interference` 是以噪声为 1 的线性功率。`sinr_dB` 才是该目标的 dB 值。`min_dB` 是同一设置里所有目标的最低值。
- 图号沿用论文。图内点号、目标号、角点行列和停点号均从 0 开始。极角从小到大，同一极角内方位从小到大。设边长差 $d=m-n$，停点 $s=a(d+1)+b$ 对应向下 $a$ 格、向右 $b$ 格。改作从 1 起的列表下标时用 $s+1$，二维坐标为 $(a+1,b+1)$。若 MATLAB 数组以行为第一维，其列优先线性下标为 $1+a+(d+1)b$。
- 图 8 与图 10 有四个重合的几何和功率组合。总共 68 个图内点，64 个不同输入。两种标度下列出 136 行，对应 128 个不同的带标度输入。重复行不算作独立随机样本。

## 相同设置为什么会有不同结果

第一层的行列坐标为 $(r,c)$，第二层使用本地坐标。令 $u_k=(\sin\theta_k\cos\varphi_k,\sin\theta_k\sin\varphi_k)$，其中 $\theta$ 为极角、$\varphi$ 为方位。间距为波长的三分之一。入射相位已吸收进连续第一层相位。闭式组用

$$
\phi_{rc}=e^{-\mathrm i\pi(r^2+c^2)/(3d)},\qquad
\psi_{ij}=e^{\mathrm i\pi(i^2+j^2)/(3d)} .
$$

位于重叠区的系数 $v_{rc,s}=\phi_{rc}\psi_{r-a,c-b}$。其他位置仍为 $\phi_{rc}$。重叠区留下的线性相位斜率提示将 $du_k$ 的两分量分别就近取整，半格取较大整数。程序给临界半格留 $10^{-13}$ 格的浮点容差。这种几何取整无法同时控制未覆盖区的辐射和多个目标间的干扰。

$$
\begin{aligned}
F_{ks}&=\sum_{r,c}v_{rc,s}
  \exp\left(\frac{2\pi\mathrm i}{3}(r u_{kx}+c u_{ky})\right),\\
P_{ks}&=\eta |F_{ks}|^4,\qquad
\gamma_{ks}=\frac{P_{ks}}{1+\sum_{j\ne k}P_{js}} .
\end{aligned}
$$

功率 $P_{\rm W}=10^{(P_{\rm dBm}-30)/10}$。单 PRI 的解释暂取 $\eta=10^{-7.388}P_{\rm W}$，存档程序取 $\eta=4.096\times10^{-6}P_{\rm W}$。两种系数均使用同一公式，绝对处理增益仍未确定。按噪声单位先加干扰，再求比值、取最弱目标和转 dB。

在 `free_` 组，保持同一对闭式相位，按目标遍历全部停点。停点允许重复。最大值附近 $10^{-10}$ dB 内按数值并列处理，优先保留几何停点，其次选编号最小的候选。数值解 `opt_` 组载入已经求出的另一对相位，在全部停点重新打分，核验保存的停点逐目标达到最大值。`opt_rescaled_dB` 固定这组相位与停点，换用另一个系数重算。

## 局部条件和误差

对数值解使用保存的固定停点 $s_k$、非负权重 $w_k$ 与 $f_k=\log\gamma_{k,s_k}$，权重之和为 1。若某单元在当前复场中的贡献为 $z$，对其角度求导有

$$
\frac{\partial P}{\partial x}=-4\eta |F|^2\operatorname{Im}(\bar F z).
$$

第二层相角取相应覆盖单元的导数。按 $\partial f_k=\partial P_k/P_k-\partial I_k/(1+I_k)$ 计入该停点的其余方向。程序核验 `opt_grad` 对应的 $\|\sum_k w_k\nabla f_k\|_2\le10^{-5}$，以及 `opt_slack` 对应的 $\sum_k w_k(f_k-\min_j f_j)\le10^{-6}$。同时按一个确定性的单位方向做中心差分，步长 $2\times10^{-5}$ 弧度。只检验所选分支。闭式与重排组不使用优化器，均无此项检验。

[误差汇总](summary.json)内 `max_abs_error` 报告本次运行的绝对误差。最弱 SINR 与原表相比，几何、重排和数值解三组最大差异分别小于 $2.10\times10^{-13}$、$7.89\times10^{-13}$ 和 $2.14\times10^{-14}$ dB。数值解换用另一系数后最大差异小于 $2.85\times10^{-14}$ dB。角度残差与互补余量同原表之差均小于 $3\times10^{-15}$，加权导数与中心差分最大绝对差小于 $3.65\times10^{-11}$。本次重排没有数值并列，也没有因并列改变原存停点。

汇总中的 `*_other_slots` 计逐目标分配不同的整行数，`*_other_count` 只看停点数量是否相同，`*_shared` 计至少两个目标共用停点的行数。这些都是对已列设置的描述。

## 独立运行

需要 Python 3.10 或以上版本，仅用标准库。下列命令在本目录分别运行。两个输出目录都应为新路径。

```sh
python -B fields.py --geometry new-geometry
python -B fields.py --make new-audit
python -B fields.py
```

1. 第一条仅需 [fields.py](fields.py)。复制到空目录也能从尺寸、角度和功率重新生成 `geo_` 与 `free_` 两组。无需其他源程序或结果。
2. 第二条先做上述完整计算，再从 `../power/cases-*.json` 读取数值相位和权重，独立计算 `opt_`。最后核对原始三张 [图 8](../figures/echo-08.csv)、[图 10](../figures/echo-10.csv) 和 [图 14](../figures/echo-14.csv) 的 CSV 与逐目标记录。没有重新优化全局相位。数值求解入口在[从头求解说明](../regenerate/README.md)。
3. 无参数命令还会对照本目录三份记录。点号、停点、布尔字段、计数须一致，dB 数据允许 $10^{-7}$ 的绝对差。物理值和导数用双精度浮点复核，不是有向舍入的区间证明。

## English

The solid traces use quadratic phases and rounded geometric offsets (`geo_`). The lower panels measure the change from choosing offsets again with the same phases (`free_`). Only designated `opt_dotted` rows supply dashed references. The original CSV columns `used` and `stationary` describe the optimized state (`opt_`). Indices are zero-based, with azimuth varying fastest and slot columns varying fastest. Target powers in [targets.csv](targets.csv) are linear relative to noise. The SINRs are in dB. In 46 of 136 rows the geometric offset count differs from the original optimized count. Reassigning offsets alone improves 72 rows by more than $10^{-6}$ dB. All three series reproduce their original minima within $10^{-7}$ dB.

Run `python -B fields.py --geometry new-geometry` in an empty directory containing only this script. For a full cross-check, use `python -B fields.py` here. Add `--make new-audit` to export new tables. The audit recomputes all offsets and angular residuals of stored numerical controls. It does not rerun the numerical optimizer. No plotted data feed either geometric design.
