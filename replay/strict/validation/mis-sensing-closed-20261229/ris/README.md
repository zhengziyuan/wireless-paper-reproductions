# RIS controls for sensing · Separate phases for every target

**在重建的单位和方位约定下，图 15 的 18 个 RIS 读数全部超过相应的可达上限，最小差距约 18.22 dB。** 每个目标可以独立设置 100 个相位，分母仍计入其他目标在当前波束下的回波。图 16 采用单仰角网格，原始纵坐标尚缺。结果给出算法在该模型下能达到的范围，未将这些检查计作 6,000 个 RALM 起点。

[Results in dB](bounds.csv) · [Numerical summary](summary.json) · [Quantized patterns](discrete.json) · [Native checks](native.json) · [Other sensing results](../README.md) · [Shared MIS phases](../pairs/README.md)

![Worst-target SINR with independent per-direction phase profiles](comparison.svg)

At 30 dBm, the computed worst-target values for Figure 15 are −0.5583 dB with one bit, 4.6511 dB with two bits and 6.0825 dB with continuous phases. The corresponding readings are 17.66, 23.85 and 25.69 dB. The result assumes a single PRI and −73.88 dB per watt. Processing gain, power units and an alternative aperture could change the comparison.

The [original baseline implementation](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/mis-sensing/run.py) optimizes continuous phases separately for each target, then rounds them. We calculate a limit over **all** allowed phase patterns for each target. This also bounds a rounded local design. Directly rounding the continuous solutions in this directory loses up to 0.3110 dB. A common rotation leaves the continuous metric unchanged but can change the rounded pattern. The exact quantized search keeps all rotations. The separate [static sensitivity calculation](../pairs/README.md) imposes a single RIS vector across targets and has a different scope.

## Inputs and comparisons

Both studies use a 10 × 10 RIS at one-third wavelength spacing and normal incidence. Figure 15 uses azimuths 0° and 90°, elevations 30° and 70° and powers 15 to 30 dBm in 3 dB steps. Figure 16 uses the **inferred** fixed elevation 50° with 1–6 azimuths spanning 0° to 90° and 30 dBm. A single target is at 45° azimuth. [The 18 Figure 15 RIS readings](../figure15.json) are separately digitized references. Figure 16 entries in the CSV have empty reference fields.

There are 45 target and power combinations per language, with three phase alphabets. For each combination only the requested target's phase vector is active. Since different targets do not share a vector, the maximum worst-target SINR is the minimum of their separate maxima. We retain all 135 candidates per language. The original field evaluator agrees with the stored feasible values to within $2.14\times10^{-14}$ in linear units.

## A supporting inequality for interference

Let $C$ be the complex steering matrix, reordered so the requested target is row zero. For cell $(r,s)$ and angles $(a,e)$ its coefficient is $\exp(2\pi i\sin(e)(r\cos(a)+s\sin(a))/3)$. Write $z=Cv$ for a phase vector $v$, $p=10^{(P_{\rm dBm}-30-73.88)/10}$, and $A(c)=\max_v |c v|$ over the allowed phase alphabet. For arbitrary complex weights $w$ write $c=C_0-\sum_{j>0} w_j C_j$. The triangle inequality followed by Hölder's inequality with exponents $4/3$ and $4$ gives

$$
\frac{p|z_0|^4}{1+p\sum_{j>0}|z_j|^4}
\le p\left(A(c)^{4/3}+p^{-1/3}\sum_{j>0}|w_j|^{4/3}\right)^3 .
$$

To see the scaling, pair the vector with entries $A(c), |w_j|/p^{1/4}$ with the vector having entries $1,p^{1/4}|z_j|$. The fourth power of the second norm is the entire denominator. A feasible phase assignment gives the other side of the interval. For continuous phases $A(c)=\sum_i |c_i|$. Each candidate weight vector supplies a valid bound independently of how it was obtained.

For an updated weight we use the equality condition $w_j=p z_0 |z_j|^2 \overline{z_j}/(1+p\sum_{h>0}|z_h|^4)$. Python and MATLAB apply different averaging factors, stopping thresholds and sector orders. The weight search has its own 240-trial limit. Python reached it in 36 quantized cases and MATLAB in 12. These are supplemental certificate searches. All continuous searches stopped earlier. The largest worst-target continuous interval over the 12 plotted settings was below $2.35\times10^{-9}$ dB. We add $10^{-8}$ to the calculated amplitude in the bound.

## Exhaustive discrete search

With $B$ phase levels the projection on a direction $\theta$ is maximized independently at each site by its nearest alphabet phase after subtracting the phase of $c_i$. The choice changes only at the half-step boundaries. Maximizing the magnitude on the resulting words gives $A(c)$. Rotations by a whole phase step leave the SINR unchanged. One interval of length $2\pi/B$ suffices, including ties at both ends.

The weight bound can leave a gap when discrete phase words compete. Given an incumbent SINR $L$, substitute $|cv|$ for $A(c)$ in the same inequality. Any improving word must satisfy

$$
|cv|\ge T=\left((L/p)^{1/3}-p^{-1/3}\sum_{j>0}|w_j|^{4/3}\right)^{3/4}.
$$

The term in parentheses was positive in all searches. In each angular sector let $F$ be the maximum projection of its nearest word across that sector. Replacing one letter costs a nonnegative sinusoid on the entire interval. It is concave there because its second derivative equals its negative. Its minimum is attained at an endpoint. Sum the minimum losses for each changed letter. If the result exceeds $F-T+10^{-8}$, that candidate cannot improve the incumbent with a resultant angle inside the sector. Enumerate every remaining word and evaluate its full SINR, including all interferers. Any better word would have its own resultant direction in one of the sectors. This covers ties even at simultaneous breakpoints.

[Python](discrete.py) recurses over the ambiguous letters. [MATLAB](finite_alphabet.m) starts in a rotated interval and expands the surviving words in blocks. On the Python weights and MATLAB weights, Python visited 28,140 and 28,196 words. MATLAB originally visited 12,586,500, then 24,932 with subdivision of wide angular sectors. Visits include duplicates. All 90 discrete optima agree to within $2.05\times10^{-14}$ linear SINR. Columns `best` and `upper` coincide for the discrete rows after exhaustive checking. These are binary64 numerical results with safety margins, without directed-rounding interval arithmetic.

## Recompute

From this directory with the [replay environment](../../../../requirements.txt), run

```sh
python -B test_ris.py
python -B ris_support.py
python -B -c "from target_counts import lines, summary, run, read, HERE; print(summary(run(), lines(), read(HERE.parent/'figure15.json')))"
```

The test covers the full discrete search for both sets of weights. It also checks independent brute-force tables on small arrays. The two extra commands generate candidate phases before discrete refinement. In MATLAB, run

```matlab
power = solve_ris();
counts = count_ris();
testPower = jsondecode(fileread('power-python.json'));
testCounts = jsondecode(fileread('counts-python.json'));
fieldErrors = independent_echo(testPower);
[other, countErrors] = count_ris(testCounts);
optimal = finite_alphabet(power, counts);
```

The default MATLAB check subdivides sectors to keep its memory use low. The candidate files store real and imaginary pairs. The phase digits in `discrete.json` are zero-based multiples of one phase step. The original corrected 6,000-start optimizer and its phase-rounding convention remain distinct from these certificates.
