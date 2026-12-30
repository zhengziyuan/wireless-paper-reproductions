# Rotatable arrays · Reading the 16 panels together

**图 14 至 16 有 16 组读数不满足同一效用恒等式。** 旋转范围为 72°、另一阵列范围为 90° 时，图 14 的效用比图 15 的速率减去图 16 的十倍 NMSE 高约 0.090。其他四组图的 120 个对应点都在读图余量内。这项检验只涉及预印本里的坐标，无需假设随机种子。复现还受另一项条件影响。若同时关闭通信和感知反射路径，固定基站的 21 项无 RIS 读数中有 18 项低于重建感知网格能达到的最低误差。若只关闭 RIS 到用户的链路，原下界不再通用。

[Preprint v2, pp. 12–16](https://arxiv.org/pdf/2512.20987v2#page=12) · [Numerical readings](readings.json) · [Panel comparisons](relationships.json) · [Sensing witnesses](witnesses.json) · [MATLAB checks](matlab.json) · [Algorithm diagnostics](../README.md) · [All 2,000 direct cases per language](../fixed/README.md)

## Is the displayed utility consistent with the other two quantities?

At weight 10, a common average of utility, rate and NMSE must give U = R − 10 NMSE, regardless of convergence quality. This test presumes the same channels, output state and averaging convention across the three panels. We take each tick, trace label and coordinate from the pinned v2 PDF. The [reader](paper_axes.py) checks the axes, stroke colors and dash styles. It assigns the first three curves to solid strokes, the others to dashed strokes. All 558 scalar ordinates are paired by their displayed settings. We allow 0.00002 of each vertical range for chart precision and add the three allowances with their objective weights. These are reading cushions, without statistical confidence claims.

| Utility · rate · NMSE | Settings | Largest absolute residual | Allowance | Outside |
|---|---:|---:|---:|---:|
| 2 · 4 · 6 | 30 | 0.000147 | 0.00048 | 0 |
| 3 · 5 · 7 | 30 | 0.000130 | 0.00042 | 0 |
| 8 · 9 · 10 | 30 | 0.000143 | 0.00045 | 0 |
| 11 · 12 · 13 | 30 | 0.000210 | 0.00061 | 0 |
| 14 · 15 · 16 | 66 | 0.089976 | 0.00025 | 16 |

![Residuals at all limits and all rotation schemes](residuals.svg)

In the six row labels the first array sweeps the stated half-width. The second number is the other array’s half-width in degrees. The same orientations yield 14 cross-panel or cross-line pairs, counting every combination when a setting occurs more than twice. At (BS, RIS) limits of (90°, 90°), (45°, 90°) and (45°, 45°), the utility readings differ by about 0.010, 0.030 and 0.010 respectively. At these settings the rate discrepancies are below 0.000038 bit/s/Hz and the NMSE discrepancies below 0.0000013. None of the readings has been replaced to make the identity hold.

## Can a fixed array reach the stated NMSE?

[The reconstruction](fixed_sensing.py) uses 11 azimuths from −180° to 180° and six elevations from −45° to 45°, including both ends. The two sectors span azimuth 18° to 36° at elevation 18° to 36°, and azimuth 126° to 144° at elevation 0° to 18°. Each selects one of the 66 rays. Those sector edges are **assumptions**. The paper describes two spotlights. With the BS in its unrotated plane, the response is zero on the back side. The front-side power pattern is 2(b + 1) times the b-th power of the direction cosine. Half-wavelength spacing, fixed positive scaling and no reflected sensing path determine the response matrix H for each aperture.

For a nonzero scaling ι, write Q = WWᴴ/ι and let A(Q) have entries hᵢᴴ Q hᵢ. The error against the desired pattern d is ‖A(Q) − d‖² / ‖d‖². Allowing every positive semidefinite Q relaxes all power, rank and communication restrictions. This gives a lower bound for **every** feasible joint design on the same grid. It does not require a local optimizer to find the best pattern.

For any real y with ∑ᵢ yᵢ hᵢ hᵢᴴ negative semidefinite, expansion of ‖d − A(Q) − y‖² gives a lower bound of (2 dᵀy − ‖y‖²) / ‖d‖². We store a feasible covariance for the relaxed problem and a dual vector for each of the eight apertures. [MATLAB](range_limits.m) reconstructs all steering vectors and checks both matrix signs, the residual and both interval endpoints. The widest primal-to-dual interval is below 8.08 × 10⁻⁹. These are floating-point numerical certificates with positive spectral margins.

![Numerical lower bounds with the complete bridge disabled](sensing.svg)

[All comparisons](limits.json) include the extra 0° entry from Figure 16. It repeats the 30 dBm baseline of Figure 7. The 18 discrepancies among 21 plotted entries correspond to 17 of 20 distinct direct settings. The v2 description explicitly disables the RIS-to-user path gains. Our prior No-RIS implementation sets the whole BS-to-RIS bridge to zero. Under a second interpretation with a sensing reflection and the RIS fixed, we apply the direct bound only on realizations where every bridge path is blocked. None of the 21 readings falls below that weaker average bound. The stronger result is conditional on the original reconstruction.

With a fixed BS and rotatable RIS, both BS departures can still miss the front half-space. Of 54 fixed-BS entries with a reflecting array, one v2 reading is below the resulting average lower bound on this input bank. Figure 10 has NMSE 0.187829 at seven BS elements with a rotatable RIS. In 36 of 100 generated channels both departures miss, forcing an average of at least 0.36 × 0.542365 = 0.195251. The bound changes if the channel draws, orientation, array layout or sectors change. Neither test alone identifies the cause of a paper discrepancy.


## What is known about the channel bank?

All 11,200 scenarios in the [112-setting plan](../../../../coverage/isac-plan.json) were generated and cross-checked against independent path calculations. All 500 regenerated b = 2 power-sweep fingerprints match the historical manifest. [arrays.json](arrays.json) records the configuration digest, the per-setting SHA-256 of the 100 concatenated binary fingerprints in realization order, and 12 sets of 100 compact path summaries. A summary is shared across powers, weights and rotation limits when the dimensions, user count and directivity agree. Changing b can also reuse the same underlying paths. Counts across reused banks are dependent.

The direct-channel rate bound drops inter-user and sensing interference and allocates the power budget plus the recorded 10⁻⁷ W feasibility tolerance by water filling. The gain of each relaxed link is the channel squared norm divided by noise power 0.001. Python checks the first-order upper tangent and MATLAB uses bisection. The maximum absolute disagreement across the 2,000 values is below 2.14 × 10⁻¹⁴ bit/s/Hz. No mean direct rate exceeds this relaxation. These checks generate no new alternating-optimization solutions.

## Can the trade-off markers be paired to weights?

The four Figure 17 paths contain 18, 22, 29 and 37 vertices. Each one matches a visible circle center. We recover the decreasing NMSE axis and preserve the path order. The grid of 37 weights in the reconstruction cannot be assigned by index to the shorter paths. Coalesced points, unreported selections and the original channel pairing cannot be recovered from these traces.

For each marker we ask whether at least one grid weight could make its rate minus the weighted NMSE maximal among the observed points of that line. The allowance includes both readings. At 63 of 106 markers another observed point scores higher for every tested weight, allowing the competing point to vary with the weight. No point has another on the same line with both strictly higher rate and strictly smaller NMSE beyond the allowances. The comparison assumes a shared feasible set. Local alternating optimization need not maximize a weighted objective globally.

![Paired rate and error markers at the disclosed weights](pareto.svg)

## Reproduce

From this directory, after installing the [offline requirements](../../../../requirements.txt), run the following commands. The last command writes an optional new file for MATLAB.

```sh
python -B test_panels.py
python -B relationships.py
python -B panels.py
python -B limits.py --mat arrays.mat
```

```matlab
identity = isac_linear();
physical = range_limits('arrays.mat');
disp(identity.misses)
disp(physical.intervals)
```

For an optional extraction check install `pypdf==6.21.4` and supply a local copy of the linked v2 PDF to `python -B paper_axes.py /path/to/2512.20987v2.pdf`. The reader checks the document digest and the 16 extracted form digests. The archive contains numeric coordinates and new diagrams. The source PDF and original artwork remain outside it.

