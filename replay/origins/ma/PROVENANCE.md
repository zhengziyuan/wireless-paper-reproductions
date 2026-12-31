# What the numerical records resolve

[Return to the study](README.md)

## 参数溯源

原工作区留有数值模拟产生的坐标和散射分量。10 个位置文件内容相同，10 个散射文件也相同。经过静态核对的 37 份脚本中，有 33 份字节内容不同。一个同名 ZF 核心散落在另一项研究目录里，公式与主版本相同。只按驱动调用、变量维数和系数判断其归属。没有执行遗留脚本，也无需旧版 CVX、目录切换或额外工具箱。

位置生成器给出 500 组布局，每组最多 16 个模拟用户。散射文件只有 100 组布局、每组 10 个时隙、最多 9×9 个复数分量。另一个独立生成脚本写着 200×20，与已保存的数值维数不同。这里把已存维数作为事实，完整比较用前 50 组，每组 10 次。原作者留下的部分扫描只跑了其中几组，均已在下表注明。没有图表生成记录能证明每个最终发表点都来自同一批样本。不同图复用同一个数值设置时，只求解一次。

The paper Two-timescale MA design, arXiv 2410.05912v2, Section VI, p. 12 specifies the propagation constants, variable ranges and schemes. The exact number of layouts, assignment to curves and random seed are absent from that description. The recovered records constrain these choices. The two code paths below remain available.

| Quantity | Recovered setting used here | Other setting already available |
|---|---|---|
| Path gain and noise | 10⁻⁴ r⁻²·⁸ and 10⁻¹¹ W | Same in the [published-model reconstruction](../../strict/validation/two-timescale-ma-20261229/README.md) |
| Radius r | First users and layouts from a simulated 50–70 m shell | New independent draws in the same range |
| Positions | Horizontal azimuth in [0, 2π], polar angle in [0, π], both uniform before projection | Two angles sampled independently in [−π/2, π/2] |
| Steering arguments | (Y/r, abs(Z)/r), with positive transmit phase | (cos θ sin φ, sin θ) using the independent angles |
| Normalization | Divide channel amplitudes by √10⁻¹¹. A branch rescaled gain and noise to a 10⁻³ noise floor, which gives the same link ratios. | Unit noise |
| Wavelength | 0.05 m. Array coordinates are in wavelengths. | Unit length for array coordinates |
| Mobile layout | Two rows, N/2 columns. Vary the column first. Start at pitch A unless the scan states a separate pitch. | First axis indexed by row, half-wave start |
| Half-width and half-height | (NA/4, A). Minimum separation 1/2. | (A, NA/4) |
| Fixed layout | Two rows, N/2 columns, pitch 1/2 | Same pitch, alternate axis convention |
| Standard scan population | 50 layouts × 10 stored diffuse draws | 100 layouts × 1,000 regenerated draws |
| Convergence | Record each of 600 completed sweeps, including the last element's minorant and the simulated rate | Retain the last accepted state after first stop |
| Terminal performance | First relative change of the last minorant below 0.00005 | First relative change of the updated surrogate objective below 0.00005 |

### Driver evidence

The following labels name experiments. They do not require original scripts.

| Branch inspected | Surviving selection | Scope inferred for this release |
|---|---|---|
| MRT power | N=6, M=5, κ=6, 24 to 33 dBm by 3, first 50×10 | Keep the same law at all article powers |
| ZF power | N=6, M=5, κ=6, 33 dBm, first 50×10 | Use identical paired channels for both mobile schemes |
| Fixed MRT | One snapshot uses 100×10. A power variant uses N=4, M=3, a linear grid in watts and 50×10. | Pair all fixed schemes to the same 50×10 as the moving schemes |
| Fixed ZF | N=6, M=5, κ=100, 33 dBm, 50×10 | Report both the saved problem's relaxation and the feasible allocation |
| Fixed joint precoder | N=6, M=5, κ=6, 9 to 21 dBm, 50×10 | CVX feasibility initialization no longer recorded. Retain a deterministic fully specified iterative comparator. |
| Mobile convergence | One MRT driver selects layout 5. One ZF driver selects layouts 46–50. Both use 10 draws. | Use the full first 50, leave every trace unshifted and report the simulated differences |
| Mobile region | N=4 and M=3 in both. At κ=6, MRT ties pitch to window size at A=1.1, 1.2, 1.3 on layouts 1–50. At κ=100, ZF changes pitch to 1 inside a window with A=2 on layouts 26–30. | Separate coupled aperture and pitch-only tests on all nine abscissas |
| Spatial covariance | At N=6 and M=5, the ZF variant uses pitch and window parameter 1.5, κ=10¹·⁵ and layouts 26–50. A separate MRT version uses pitch and window parameter 2, linear κ=6 and layouts 11–15. | Evaluate the paper's 5, 10 and 15 dB settings independently of this single driver |

### Directions and units

For a simulated position (X,Y,Z), the archived azimuth is atan2(Y,X), and elevation uses abs(Z). Substituting those into the response gives (Y/r, abs(Z)/r). A Cartesian array in the xy plane with +z boresight would use (X/r,Y/r). These imply different beam patterns and different ensemble correlations. Both pairs are supplied in [geometry.json](inputs/geometry.json). The public file contains dimensionless gains and direction cosines, with no user identities or raw location records. The channel samples contain the whitened diffuse field √(β/σ²) z in real and imaginary parts, sliced to the 8×7 largest system used here. Each set of 25 layouts is under 550 kB. No code, original MAT container or generated waveform is required.

[Input checks](inputs/checks.json) report full-bank moments and conversion errors. A direct comparison to an unadvanced default MT19937 uniform stream failed to reconstruct the radii. The released numerical fields preserve floating-point values through a round-trip JSON representation. The optional converter in [channels.py](channels.py) checks the same two numeric variable schemas on an owner-supplied pair.

### Policy for discrepancies

1. A dated parameter snapshot is evidence about that branch only. Unreported layout choices stay labeled.
2. Use the power grid in dBm, the factor grid in dB and linear κ in equations. κ=6 means 7.78 dB.
3. Preserve finite valid simulation outcomes and record caps separately. Reject nonfinite iterates before accepting them. A legacy guard condition admitted NaN in a success branch. Its presence alone supplies no count of failed historical trials.
4. Keep all schemes on common realizations. A missing nonnegative-power inequality changes the mathematical problem. The relaxed value serves solely to diagnose prior output.
5. Dispersion is across layout means. Reusing the same layout in two figures, or the same ten samples in two schemes, creates dependence. Paired differences use the same layout on both sides.
