# MATLAB cross-check of the aperture design

Run [check_design.m](check_design.m) from this folder with base MATLAB. The function reads [geometry.json](../../inputs/geometry.json) and the requested `states/layout-XX.json` files. It writes nothing. A zero-based interval includes `first` and excludes `stop`.

```matlab
one = check_design(0,1);
part = check_design(20,40);
whole = check_design();
```

For a staged copy, `check_design(first,stop,root,states)` accepts the directory containing `inputs/geometry.json` and the directory containing the layout files. Pass `[]` for either default. Every run expects `extra = 0`, six antennas, five equal-power ZF streams sharing 1 W, a half-wavelength separation and 11 Rician factors from −20 to 30 dB. The full check covers 1,100 cases, 2,200 physical endpoints and 35,200 subset bounds.

- The checker reconstructs the greedy coordinates from integer indices, checks each addition against the admissible grid and recomputes the retained score by a fresh Cholesky solve. If a state reports a stable exchange pass, every single-antenna replacement is checked.
- At both the grid start and the continuous endpoint, it evaluates the projected mean by a shifted complex contour with elementary symmetric polynomials. The outer 92-point rule cuts off at $46\beta_i$. The B7 ceilings are rebuilt from directions, diagonal spectra and a two-root pair law.
- The stored center and coefficient matrix identify the comparison. Five constrained ridge solves check the coefficients. The single-Gamma rate and derivative use 106- and 84-point rules with a $51\beta_i$ cutoff. Complex residual amplitudes give each joint tangent on all fine nodes. Explicit lists of 49 nodes per closed cell give 216 maxima for each of the 32 masks. The interpolation correction is checked at both arrays, including the individual cells and bilinear interpolants.

`out.maxAbs` records maximum discrepancies and score losses. `out.minimum` records the tightest clearances and rate margins. Boundary and separation clearances use wavelengths. The separate `margin` comparison uses the generator's minimum of boundary clearance and squared-distance slack. Rate quantities use bit/s/Hz. A different winning mask is counted in `alternateMinimizers` and checked by its excess over the reconstructed minimum. The checker requires discrepancies below $10^{-7}$ and margins above $-10^{-7}$, with a stricter mechanical slack test of $-2.01\times10^{-9}$. The published $10^{-8}$ upward allowance on the new ceiling is applied once, before taking the minimum with B7.

This checks endpoint calculations in floating point. It does not replay every exchange, the Frank–Wolfe path or the continuous optimizer. A small numerical discrepancy does not certify global optimality or outward-rounded integration.

## 中文使用说明

进入本目录后运行 `check_design(0,1)` 可检查第 0 组的 11 个因子。`check_design()` 覆盖全部 100 组，区间入口按零基左闭右开计数。输入只有阵形方向及增益表、已保存的设计状态。返回值给出重算误差、约束余量和各级上界的最小裕量。

[推导 C3–C7](DERIVATION.zh.md) 中单项非中心 Gamma 界对应 `extra = 0`。程序从候选索引还原起点，对起点和连续终点分别重算物理遍历速率。上界验证使用同一个参考矩，独立检查岭回归系数、切线和 32 个用户子集。每个子集只改变采用哪种上界，物理传输一直保留五条流。分格插值检查会将边界舍入误差映回闭矩形，物理速率始终使用保存的原坐标。若不同语言在近似并列时选中不同子集，可看 `maxAbs.subsetLoss` 判断分差。复核仅针对数值端点及上界，未重新执行完整的连续寻优。

