# Parameter provenance and corrections

[Experiment guide](README.md) · [Mathematical details](METHODS.md) · [Numerical provenance](archive.json)

## 分清三个实验分支

旧工程有多个同名脚本。按文件名推断维数会把两个卫星课题混在一起。这里按实际赋值、存储矩阵形状、场景几何与约束独立归类。

| Evidence | Active dimensions | Role |
|---|---|---|
| Earlier power, size and interference sweeps | $J=2,\ U=2,\ K=1,\ N=16$ | Comparison only. Three copies of each stored graphic yielded the same numeric coordinates. The 9-, 8- and 10-level abscissas are ordinal positions. |
| Larger preliminary study | $J=4,\ U=24,\ K=2,\ N=4$ | Independent branch. Excluded from figure reconstruction. |
| Later interference experiment | $J=3,\ U=6,\ K=1,\ N=16,\ M=25$ | Six-column phase and power snapshots and a $16\times3\times6$ adaptive beam agree with the executed dimensions. Used here. |

The older two-satellite workspace has an illustrative interface difference. Its recorded LEO-to-user coefficient starts at 0.063462, an amplitude. Its ground coefficient is 0.01 and its terminal gain is one. The six-user implementation explicitly squares link amplitudes, uses terminal gain ten and sets the enabled RIS-user power gain to $0.02^2\times10=0.004$. A direct-only override sets this gain to zero. In the earlier workspace the reconstructed composite fields agree with both stored effective channels within $7\cdot10^{-18}$. These two conventions cannot be spliced by copying a variable of the same name.

同名早期脚本中的用户增益为 1，而六终端脚本设为 10。前者有些系数按幅度保存，后者在功率公式中使用平方值。直接拼接会改变信道强度。先按存档变量重算两个复合信道，再核对功率、相位模长、保护约束和阵列维数，可以区分初步算例与论文中的六终端设置。名义噪声与由噪声温度算出的数值相差约 0.883 dB。新结果采用后者。

### Which user count is supported

- The author confirmed six LEO terminals for Figures 4 and 5. The recovered positions and arrays correspond to that setting.
- The direct baselines in Figures 6 and 7 at all panel sizes coincide to graphics precision with the matching Figure 4 or 5 baseline at a normalized limit of 0.06. Similar intersections occur in Figures 8 and 10.
- [The earlier independent comparison](../../strict/validation/cooperative-figures-20261229/joint-diagnostic.csv) found that all 96 pairings of the plotted rates and minima in Figures 11 and 12 satisfy $|R-6\log_2(1+\gamma)|<0.0011$. The signal model permits unequal user SINRs. This observation motivates testing six users and does not determine the count uniquely.
- The six-user extension outside Figures 4 and 5 is a conditional reconstruction. Table I and the [earlier two-user study](../../strict/validation/cooperative-figures-20261229/README.md) remain available. The same article can have different numerical study populations.

## Recovered settings

The implementation in [geometry.py](geometry.py) follows the later six-user code unless a figure sweeps the parameter. Quantities in the link-budget expressions below are linear.

| Quantity | Value and interpretation |
|---|---|
| Earth and satellites | Earth radius 6,378 km. LEO altitude 550 km at latitudes −2.5°, 0°, 2.5°. GEO altitude 36,000 km. All satellites at 100° E. Protected terminal at 0°, 100° E. |
| Terminal layout | Latitude/longitude pairs in array order $(-2,102),(-2,100),(0,100),(0,102),(2,102),(2,100)$ in degrees. One RIS per terminal at the same latitude, shifted east by 0.001°. This gives roughly 111 m. The table's nominal distance is 100 m. |
| Apertures | LEO $4\times4$, pitch 0.25 m. RIS $5\times(M/5)$, pitch 1 m per subsurface. $M=25$ by default. The older size sweep varies column count with five rows. |
| Wavelength | 0.025 m, corresponding to the code's rounded 12 GHz convention. |
| Noise | $1.380649\cdot10^{-23}\times235.3\times10^8=3.248667097\cdot10^{-13}$ W, approximately −94.883 dBm. Table I lists −94 dBm. |
| Link gains | LEO element 100, LEO terminal 10, protected receive diameter 0.5 m, GEO transmit aperture 2 m. Each long-link base gain is $(\lambda/(4\pi d))^2$ divided by the above noise. |
| GEO field | A multiplier of $10^6$ and the stored Bessel pattern enter each link gain. This combined coefficient cannot be identified as the satellite's bare 2,000 W transmit power. The zero-angle pattern uses its continuous limit of one. |
| Protection | The code inserts the sweep value directly in the normalized interference inequality. The default 0.06 is about −12.22 dB relative to noise. An absolute watt label would require multiplying by the receiver noise. |
| Rician factors | The setup takes dB and converts exactly once. GEO 30 dB corresponds to 1,000. The archived default $\beta_R=1$ means 0 dB. The Figure 4/5 text specifies 10 dB, or 10 linear, used on those panels. |
| Power | 50 W per LEO unless swept. The single-satellite controls use either 1.25° or 2.5° latitude, 48 transmit elements and 150 W total. We retained the earlier reconstruction's $6\times8$ single-satellite layout. Its aspect ratio is an assumption. A second calculation holds the element count fixed at 48 and uses a $4\times12$ array. |

The Figure 2 and 3 captions assign the 20 and 0 dB satellite factors, respectively. One sentence in the discussion introduces these factors in the opposite order. We follow the captions and the subsequent discussion. The published [journal readings](../../strict/validation/cooperative-figures-20261229/journal.json) enter only the comparisons. The older comparison uses half-octave spacing inferred from plotted vertices. The [main propagation study](propagation/README.md) uses 1 dB increments in Figures 2 and 3. Figures 2 and 3 use equal LEO and terrestrial factors of 20 and 0 dB respectively. The normalized limits in Figures 4, 5, 11 and 12 range from 0.01 to 0.12 in steps of 0.01. Figures 6 and 7 use 5 through 45 subsurfaces in steps of five. Figures 8–10 vary the terrestrial factor from −12 to 30 dB in steps of 3 dB at LEO factors 0, 10 and 20 dB. The default terrestrial factor is 10 dB. Figure 12 uses the same optimized states as Figure 11 and the 1.25° single-satellite comparison. Every rate sums the six individual logarithms.

### Figure 2 direct control

A separate 10 dB LEO direct-beam control is motivated by the article's other Rician-factor sweeps. The [eleven power points](diagnostics.json) use the earlier half-octave comparison grid ending at 32 W. In the new propagation calculation, Figures 2 and 3 use 0–15 and 0–18 dBW in 1 dB steps, respectively. Figure 2 ends at about 31.623 W. At 32 W the recovered-angle AP direct values are 3.09846 for the caption's 20 dB and 2.71707 at 10 dB. The graphic reads 2.71699. For statistical MR the same comparison gives 2.75668 and 2.45320 against 2.45311. TTS direct still has discrepancies at the largest powers. The main panel retains the nominal factors. This diagnostic indicates a plausible baseline mismatch and cannot determine the original program state.

### Antenna shape

The earlier study used four rows throughout its antenna sweep. Its four separate scripts set 2, 4, 6 and 8 columns for 8, 16, 24 and 32 elements. The [alternate layout](aperture.py) extrapolates this convention to a single 48-element satellite. Holding the total transmit power, 1.25° and 2.5° locations, phase starts and solver controls fixed isolates aspect ratio from resource count. The row coordinate is the projection onto the first in-plane axis, defined by the global x-axis projected perpendicular to boresight. The second projection advances the column. The earlier antenna loops keep the row fixed as the column advances, so the column index varies fastest in the 48-element vector. [MATLAB](check_study.m) and [Python](test_release.py) check each adjacent row and column phase step for both aspect ratios, offsets and angle conventions. The original six-by-eight assumption remains in the main table. Both four-by-twelve columns use the suffix `_wide`. The article does not specify an aspect ratio for SST.

### Angle convention

The recovered scripts use an inverse cosine for azimuth, losing the sign of the second transverse component. The **base** series uses the absolute second direction cosine to reproduce this convention. The **signed** series uses an oriented orthonormal pair in each array plane. Both evaluate array responses using projections, so exact boresight requires no division by a vanishing tangential length. The two-component calculation also avoids sensitivity at an exact pole. Relative to the earlier input tables, the largest changes in the recovered means are below $10^{-6}$ in amplitude. For the protected covariance the largest absolute change is $3.97\cdot 10^{-5}$ or less. [Input checks](archive.json) report these differences explicitly. The covariance is dimensionless after noise normalization. A global sign convention can be absorbed in a consistent change of coordinates. Folding only one side of an array aliases physical directions. The comparison exposes the sensitivity of the simulated aperture to this distinction.

The spherical positions, large aggregate spacing and empirical ground gain describe a numerical example. The controls leave those gains unchanged and make no inference about measured element efficiencies or the coverage of a particular constellation.


## What the archived states establish

[archived.py](archived.py) reads only named numerical arrays from a trusted local workspace. All reported labels below distinguish file contents, inferred design points and independent recalculation.

**January 2024 curves.** Two arrays have shape $18\times20\times5$. The surviving driver allocates 14 rows for two repetitions of seven methods. It cannot have produced these arrays unchanged. We preserve the discrepancy. The first nine rows in the later array form three groups of three fully populated 12-point traces. The model assignment AP-AO, MR-S-PA and MR-TTS-PA follows the preserved order of the first three groups. At the second populated slice of this array, the means differ from the Figure 4 readings by at most 0.000152, 0.000101 and 0.000149 respectively. The direct initialization file contains four repeated 12-point traces. Several older array rows repeat a fixed-threshold result across different columns. No averaging over missing or placeholder entries is used.

The two arrays lack explicit Rician labels. The proposed sequences $(-10,0,10,20)$ dB and $(0,10,20)$ dB follow the earlier factor study and their overlapping numerical slices. They remain hypotheses. [archive.json](archive.json) reports every candidate, including discrepancies. Three stored rows do not establish independent Monte Carlo repetition. No final TS group is inferred from the partially filled last nine rows.

**March and July 2025 states.** Two later sets of saved arrays permit state-level tests. The direct adaptive beam and stored GT covariance imply normalized interference 0.12 and 0.04. These are distinct settings from the same sweep. We evaluate both sets using the corresponding source defaults, including ground factor 0 dB. The direct adaptive and MR baselines are assessed without a panel. The separately saved phase vector feeds the PA replay. The timestamps do not establish a complete common run history.

| Same archived TTS-PA phase | Historical score | Corrected score at saved powers | Physical GT leakage | Feasible uniform rescaling | Reoptimized score |
|---|---:|---:|---:|---:|---:|
| Limit 0.12 | 7.919422 | 7.900039 | 0.12014181 | 7.894116 | 7.902758 |
| Limit 0.04 | 3.419626 | 3.416362 | 0.04004761 | 3.413166 | 3.413441 |

The rescaling column reports minimum SINR after multiplying every power coefficient by the largest common feasible factor no greater than one. The final column solves the corrected fixed-phase problem. Its feasible score can lie below the earlier infeasible value.

### Precise fixes

- With no panel, the legacy TTS self term is short by $v_d\|d\|^2$. Replaying that term on all 24 direct TTS readings in Figures 4 and 5 gives maximum absolute discrepancy below 0.00039. This separates a denominator convention from phase optimization. [Exact small examples](../../strict/validation/cooperative-figures-20261229/identities.py) also test the published formulas.
- The old TTS leakage calculation kept the direct steering column of the last user fixed in one diffuse cross term. The correct index follows the scheduled terminal. The excesses above are attributable to this index. Re-evaluation with $\mathrm{tr}(\Psi Q)$ treats all terminals consistently.
- The archived TTS-PA power constraint used a square root of a fourth moment. The power coefficient for a matched instantaneous beam is $\mathrm{tr} Q$. Its desired signal coefficient is $(\mathrm{tr} Q)^2$. The implementation evaluates them separately.
- The TTS-PA expansion contains an extra factor of two on one diffuse cross-user contribution. Dense covariance products eliminate this ambiguity. A conditional fourth-moment calculation repairs the diagonal term as documented in [METHODS.md](METHODS.md).
- The historical adaptive routine stored a quadratic-transform objective before a later phase update and could display the larger of a before/after pair. The release evaluates each final phase and beam together. It never reports an unattained pointwise maximum.
- Archived iteration counts include 25 initial adaptive steps, 20 outer adaptive steps and 10 PA power updates. The new fixed-phase controls measure both feasible lower values and independent upper bounds. Phase steps have explicit gradient and relative-change checks. Unfinished starts are retained.

[The coefficient probe](summary.json) also compares the two TTS-PA conventions at each newly generated multi-satellite AP phase design. At fixed phases, solving the earlier coefficient problem and re-evaluating the powers with full covariance products exceeds the physical budget at 107 of 109 settings, with a maximum normalized excess below 0.00698. This stress test uses new phases and a tightly solved power allocation. The two stored snapshots above are the direct evidence for the historical settings.

**中文说明。** 三月与七月两组结果可以定位到同一处用户索引错误。原代码在一个交叉项里固定使用最后一个用户的直达信道。改为当前用户后，原功率分配下的保护约束略微超限。表内同时列出等比例收缩与重新优化结果。论文中多星非相干协作、统计匹配波束、双时间尺度匹配波束和按用户部署 RIS 的思路均保留。旧存档的功率、角度与四阶矩写法已经分开核算，后续算法继续在统一的物理约束下比较。
