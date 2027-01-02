# An independent integer check of all 96 AP orderings

[中文推导 D14–D16](DERIVATION.zh.md) · [All comparisons](separation.csv) · [Joint bounds with tighter prices](../README.md) · [Specific physical inputs](physical.py)

Does floating-point cancellation on long paths decide which architecture wins? The orderings survive a separate calculation. Starting at the coordinates and nominal gains, [certify.py](certify.py) uses the Python standard library, integer arithmetic and closed intervals. It reads four small files of [integer witnesses](witnesses/) and never reads the plot, its coordinates, the original scores or the optimized SINR bounds to compute its answers.

From this directory, using Python 3.12:

~~~sh
python -B certify.py --pilot
python -B certify.py
python -B test_integer.py
~~~

The pilot tests four pairs at 20 dB and limit 0.11. The second command computes the full table and then compares it to the published CSV. To omit that comparison, use `python -B certify.py --write new-table.csv`. All 96 strict inequalities must hold in either mode. The separate tests cover signed arithmetic, rational products, interval roots, phase reduction, and rejection of invalid controls and prices.

## Scope of the result

One certificate exhibits six-user beams and phase commands for the winning design. The other allows the competing design **every unit-modulus phase and every deterministic beam**, while dropping some interference terms. There are 72 distinct physical lower witnesses, 72 price witnesses and 720 individual stream inequalities. Reuse of a three-satellite design across latitudes or aperture arrangements accounts for the smaller number of distinct witnesses.

| Single-satellite latitude | Higher optimal minimum SINR | Pairs | Smallest guaranteed difference | Pair attaining that floor |
|---|---|---:|---:|---|
| 1.25° | Three satellites | 48 | 0.5615084831 | M055 and S001 |
| 2.5° | Single satellite | 48 | 0.0389829496 | S051 and M035 |

Differences are in linear SINR units. Each row of [separation.csv](separation.csv) stores the winning system's feasible lower bound and its opponent's upper bound. `gap_floor` is rounded down **after** subtraction at full precision, so it can differ in the last decimal place from the difference of the printed columns. `limit_cents` is 100 times the limit and `latitude_mdeg` is in thousandths of a degree. The least verified margins on power and protected-terminal interference exceed 0.00999949 W and 0.0000019998 in the adopted units.

The interval result concerns the order of the optima for the decimal geometry, including the model's constant reference amplitudes. The parent [chart](../price-ratio.svg) uses the tighter double-precision bounds. Its individual endpoints have a different numerical status. The interval checker makes no claim about physical installation tolerance, random per-realization beam tracking or angles between the tested latitudes.

## 可核对的最接近一组

单星位于 2.5°，采用 $4\times12$ 阵列。低轨链路因子 20 dB，地面因子 10 dB，保护站门限 0.01。S051 的一组可行控制已达到至少 1.2111560822。M035 即使重新选择全部 AP 波束和 RIS 相位也至多为 1.1721731326。这里允许三星放松部分干扰项，只会使竞争方的上界更宽。这是所有配对里按**绝对分离量**最接近的一组。

核验器将波长 0.025 m、十进制经纬度、热噪声与增益按有理输入处理，单独重建逐阵元三维距离。每一步向外取整。[算术说明](DERIVATION.zh.md)给出保护站方向图、贝塞尔级数、三角函数与内积的误差界。求解器的浮点波束只负责提出候选，验证时每条发射波束量化为复有理数，反射系数在单位圆上严格可行。所有功率、保护站干扰和六个 SINR 都重新计算。对方的价格同样从整数比值开始验证。失败的检验不会自动改变价格或交换胜负标签。

## Optional bridge to the optimizer

With the [numerical dependencies](../../../../../../../requirements.txt) installed, regenerate the candidate files in a fresh directory, then check them independently. Small differences in regenerated integers on other platforms are possible. The margins decide the result.

~~~sh
python -B propose.py new-witnesses
python -B certify.py --witnesses new-witnesses --write new-check.csv
python -B compare_fields.py
~~~

[propose.py](propose.py) recovers beam directions from the combined AP controls, takes the original-resource `paid` price with zero mean-interference lower bound, and exports integer candidates. [compare_fields.py](compare_fields.py) compares interval midpoints with the independently implemented double-precision model for the ten distinct layouts and fading settings. Across [288,276 entries](floating.json), the largest difference divided by the largest magnitude in its vector or matrix is below $2.18\times10^{-6}$. The interval argument does not require that diagnostic tolerance.
