# Can a different set of phases reverse the comparison?

[推导 D9–D13](DERIVATION.zh.md) · [216 settings](bounds.csv) · [96 paired results](pairs.csv) · [Independent interval check](interval/README.md) · [Matched search effort](../../matched/finish/README.md) · [Controls](../README.md)

For the deterministic adaptive precoder (AP), the answer is **no for each of these 96 pairs**. We bound the best minimum SINR attainable by each architecture. The two optimal values lie in disjoint intervals in every comparison. This remains true in a [second calculation with integer arithmetic](interval/README.md). Both tests allow *all* continuous RIS phases together with the beam directions and powers. They do not cover the fast matching rule that uses instantaneous channel observations.

![Ratios of the best three-satellite to single-satellite minimum SINR. Upper panels all exceed one, lower panels all fall below one.](price-ratio.svg)

The bars enclose ratios of two optima. They are not sampling errors. The symbols are ratios of two feasible design scores. Left and right offsets distinguish the two single-satellite arrays at the **same** interference limit. Each panel uses its own vertical scale. Every design has six users and six reflecting surfaces. Three $4\times4$ transmit arrays at 50 W each are compared with one $4\times12$ or $6\times8$ array at 150 W. The two low-orbit factors are 0 and 20 dB. Each panel covers twelve interference limits with ground factor 10 dB.

| Location of the single satellite | Range over the 48 optimal-ratio intervals | Winner for AP |
|---|---|---|
| 1.25° | From 2.30108 to 4.68937 | Three satellites in all 48 pairs |
| 2.5° | From 0.51472 to 0.98132 | Single satellite in all 48 pairs |

The closest upper endpoint to one at 2.5° is M042 against S079. At 1.25° and limit 0.11, M045 against S088 gives a computed AP ratio of 4.61948, with the optimal ratio bounded between 4.40952 and 4.64381. The [19.66 ratio](../../matched/finish/comparisons.csv) at this same setting is for **MR-TTS**. That is a separate design family.

## Why one bound is sufficient for every phase vector

For fixed phases, nonnegative prices on the protected receiver, transmitters and users convert the common minimum-SINR question into one rank-one quadratic inequality per stream. Letting the user prices depend on the phase vector gives new bounds covering the whole phase space. In particular, scaling each user price by the inverse external interference plus noise makes the weighted cost of the protected receiver independent of phases. For one satellite we can also separate coherent amplitude from a residual vector. [D9–D13](DERIVATION.zh.md) prove the inequalities, including the continuous ranges between the subinterval endpoints.

For each operating point, the guaranteed floor $L$ comes from a feasible design after a small power reduction. The upper endpoint $U$ comes from the tightest verified price. The gap below means $100(U/L-1)$ and measures **remaining possible improvement** over the floor.

| AP cases | Median gap | Largest gap | Gap below 5% |
|---|---:|---:|---:|
| Three satellites, 120 settings | 2.934% | 9.118% or less, M003 | 79 |
| One satellite, 96 settings | 0.503% | 4.839% or less, S092 | 96 |

The original resource prices can leave a gap as large as 61.31% for three satellites. [resource.py](resource.py) uses a low-cost coherent surrogate to propose further prices. Each candidate still has to pass the full matrix test. Of the 216 tightest bounds, 161 use the new resource prices. The [selected witnesses](selected.json) comprise 36 constant, 131 interference-scaled and 49 coherence-scaled bounds. The stored prices and scores for **all 1,584 trials** are in [multi.json](multi.json) and [single.json](single.json). The method and source columns in [bounds.csv](bounds.csv) describe the chosen upper bound only.

## Recompute

Use Python 3.12 and the [numerical packages](../../../../../../requirements.txt). Run here. The first command recomputes all 1,584 price bounds, tests full physical feasibility and challenges the selected prices with 41,472 individually evaluated stream ratios. Those samples check the implementation. The full-phase claim follows from the inequalities. The next two commands solve for new prices in a fresh directory and then check the new output. The fourth redraws directly from its new paired table.

~~~sh
python -B assess.py
python -B assess.py --new fresh
python -B assess.py --folder fresh
python -B price_chart.py --source fresh/pairs.csv --output fresh/price-ratio.svg
python -B interval/certify.py
~~~

On the test host an independent price search reproduced all six data files after line-ending normalization. For the underlying beam and phase optimization see the [full regeneration steps](../README.md). The MATLAB command `check_global` reconstructs the chosen upper inequalities from the geometry, evaluates 80 left-endpoint systems directly for each coherence-scaled bound and rechecks the 96 ratio classifications using the stored feasible floors. The [native results](native.json) give a maximum absolute bound discrepancy below $8.57\times10^{-11}$. The line-by-line integer verifier uses a different, looser relaxation. It starts at the physical input constants and does not require either MATLAB or NumPy.

## 中文说明

原来只在给定反射指令下验证发射端，或者锁定波束再改变相位。两套局部对照都不足以说明更换全部控制后还能不能翻转。这里把每条流的价格不等式推广至所有相位，另用[整数区间重算](interval/separation.csv)给出胜方的物理可行控制和另一方的全域上界。最接近的严格分离仍超过 0.03898，单位为线性 SINR。

这一结论限于逐阵元相位、固定参考增益和指定的两种纬度。三星采用独立数据流，接收功率非相干相加。没有改变干扰限制和总发射预算。原图 11 候选算法、相同候选数的比较、任意确定性波束的上下界分别保留。每种方法是否找到了各自的全局最优解仍是另一个问题。
