# Scattering on an accepted trajectory

**同一组天线位置可以直接检验散射模型的影响。** 每次更新后，在两种信道中使用同一批 1,000 个复高斯样本。先在每组几何内求平均，再对 100 组几何求平均。两种编程语言各自保留 MRT 和 ZF 的优化轨迹。程序另外在 MATLAB 的每个位置用 Python 重新计算一遍，以区分算法走到不同位置和同一位置数值不一致这两个问题。

## What is held fixed

[Preprint v2, Section V and Figures 13–16](https://arxiv.org/pdf/2410.05912v2#page=11) compares independent and spatially correlated scattering. We use the same large-timescale design under both models. Each realization has five users, transmit power 1 W, noise power 10⁻¹¹ W, motion parameter A = 2, minimum spacing λ/2 and a Rician factor of 5, 10 or 15 dB converted to linear units. The input generator in [physics.py](../physics.py) uses seed components 241005912, N, M and the realization index 0 to 99. The geometry and Gaussian bank repeat across the three factors. Consequently there are 300 cases per array size but only 100 independent geometry indices. These inputs, budgets and initial points are reconstruction choices.

MRT uses AO/SCA and ZF uses AO with the MM step. A full sweep updates each antenna in turn. [The independent audit](../coordinates.py) reconstructs each sequential move, tests the tangent over the feasible polygon, checks the lower-bound and objective changes and requires the first signed fractional increase below 0.00005. The two branches stop separately. All accepted positions are evaluated, including initialization and sweeps after 600. The summary counts both channel models and all 1,000 draws once per position in the corresponding branch. The independent cross-check on MATLAB positions adds no extra designs to these counts.

## What changes

Write a channel column divided by the noise standard deviation as μᵤ + √cᵤ R zᵤ, with cᵤ = βᵤ / ((1 + κ) σ²) and a plane-wave mean μᵤ of entry magnitude √(κcᵤ). Independent scattering takes R = I. Correlated scattering uses the symmetric positive square root of S with entries J₀(2π‖tᵢ − tⱼ‖/λ). Positions in the files are in wavelengths. Every S must have strictly positive eigenvalues and satisfy the square-root residual check. The code rejects failed checks without modifying the spectrum.

* **MRT** uses a common precoder normalization on every draw. [Python](rayleigh.py) and [MATLAB](correlated_means.m) also compute a separate approximation from power moments. With T = tr(S²), qᵤ = μᵤᴴ S μᵤ and bᵤ = ‖μᵤ‖² + N cᵤ, the desired fourth moment is bᵤ² + 2 cᵤ qᵤ + cᵤ² T. Each other user v contributes |μᵤᴴ μᵥ|² + cᵥ qᵤ + cᵤ qᵥ + cᵤ cᵥ T. Add the sum of bᵥ over all users to the interference for normalized noise at 1 W. We take the scalar Hermitian inner product in that cross term. The result is a log of a ratio of expected powers as in v2 Eq. (66). It generally differs from the average of draw-level rates. Only the latter enters the two curve comparisons.
* **ZF** uses equal power per user. Python uses the row norms of the inverse triangular QR factor. MATLAB constructs the inverse Gram diagonal with successive Schur complements. Their rates can be compared directly. In v2 Eq. (65), S is N × N and acts on the antenna side. Equations (69) and (71) place it between M × M factors. For N = 6 or 8 and M = 5 those products are undefined. We leave the analytical substitution in Eq. (72) unresolved. The sampled receiver uses the stated antenna covariance directly.

## Reading the files

The three `curves-*.json` files in each pair cover sweeps 0 through 600. Once a design stops, its final value remains in the mean. `observed` counts genuinely evaluated positions at each sweep and `se` is the sample standard deviation across the 100 geometry means divided by ten. The graph places the first completed sweep at tick 1. Both that alignment and the alternative that starts at initialization are compared with all 600 [reference positions](README.md) per line. No shift is chosen by fit.

Each `checks-*.json` preserves the paired input and design digests, per-geometry motion and receiver residuals, and same-position differences. `summary.json` includes `contrasts`, the effect of changing just the scattering model. Terminal contrasts and their standard errors use paired differences within each geometry. A terminal value may come before or after sweep 600. `example-*.json` contains a complete pair of histories selected by storage size in each block. The compact archive omits the other raw trajectory and draw banks.

## Replay

Run from this directory. Use the even figure number for a pair and select 5, 10 or 15 dB for the example. The `--mat` option creates a new file only if that name is unused.

```sh
python -B test_models.py
python -B model_curves.py 16
python -B model_plots.py 16
python -B trajectory_example.py 16 5 --mat case16.mat
```

The following independent MATLAB replay uses the positions from its own optimizer. It checks every recorded mean and the moment approximation at that setting.

```matlab
a = load('case16.mat');
r = correlated_means(a.job, a.paths);
for name = string(fieldnames(a.expected))'
    assert(max(abs(r.(name) - a.expected.(name))) < 1e-8)
end
```

[Back to the experiment index](../README.md)
