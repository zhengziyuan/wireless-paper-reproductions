# Fixed BS with no RIS · All 2,000 cases per language

**两种语言各有 2,000 个终态，外层全部停下，1,886 个同时满足所有内层停止条件。** 每种语言都有 114 个样本触及内层上限。保留每个设置全部 100 个返回值后，图 2–13 的 60 个平均值和图 14–16 重复基线的 3 个平均值均超出预印本读图余量。这里关闭了通信与感知的反射路径。原图中的感知扇区和无 RIS 定义仍需确认。

[Methods and fields](METHOD.md) · [63 paired comparisons](comparisons.csv) · [Summary](summary.json) · [Control runs](controls.json) · [v2 coordinates and physical conditions](../curves/README.md) · [Other original runs](../README.md)

![Fixed-BS bridge-off utility, sum rate and normalized sensing error on all four axes](power.svg)

Each interval shows one channel standard error (sample standard deviation divided by ten). The markers use every returned design, including capped blocks. The plot does not select a subset or infer an average from partial coverage. The repeated point with 0° BS rotation and no RIS uses exactly the same direct equations and 100 inputs as 30 dBm with $b=2$. The two printed triples are kept separately. The comparison concerns one of the six baseline methods.

| Figures | Inputs | Full stops per language | W blocks reaching the cap per language |
|---|---|---:|---:|
| 2, 4, 6 | 26–34 dBm, $b=0$, 2 × 2 BS, 2 users | 495 / 500 | 6 |
| 3, 5, 7 | 26–34 dBm, $b=2$, 2 × 2 BS, 2 users | 472 / 500 | 28 |
| 8, 9, 10 | 4–8 BS elements in a row, $b=0$, 3 users | 479 / 500 | 21 |
| 11, 12, 13 | 2–6 users, $b=2$, 2 × 4 BS | 440 / 500 | 70 |

The full-stop masks agree. Only 3 of the 20 groups have all 100 full stops. The longest new run has 231 outer updates. All cases retain the original 500 outer limit, 10,000 inner limit and signed objective tests. Across new histories, Python has 12,640 W blocks and 8,444,170 W steps. MATLAB has 12,974 blocks and 8,535,122 steps. We reuse 62 Python endpoints and one MATLAB endpoint from the earlier power scan, with independent field checks and no credit for new histories. That overlap explains the different population of fresh solves.

## Where the differences come from

| Quantity | Largest absolute Python versus MATLAB difference, one draw | Draws over 10⁻⁶ | Largest mean difference | Absolute mean gap to v2 |
|---|---:|---:|---:|---:|
| Utility | 5.35 × 10⁻⁶ | 6 | 3.99 × 10⁻⁸ | 4.757–26.114 |
| Rate in bit/s/Hz | 4.02 × 10⁻⁵ | 10 | 5.62 × 10⁻⁷ | 6.805–27.942 |
| NMSE | 4.39 × 10⁻⁶ | 5 | 5.97 × 10⁻⁸ | 0.121–0.246 |

The draw differences compare independent optimizations. At each returned state, separate evaluations of power, rate, SINRs, amplitude, NMSE and utility have scaled field discrepancies below $6.70\times10^{-12}$. A second calculation in MATLAB checks both terminal gradients with a maximum scaled error below $1.36\times10^{-11}$. The Python finite-difference checks cover all 4,000 returned states and stay below $3.48\times10^{-8}$ in the tested directions.

The largest scaled W-system residual is below $2.94\times10^{-14}$ where the diagnostic is available. The largest terminal tangent norm is 4.4053, so accurate W subproblems alone do not demonstrate stationarity of the original objective. The [physical lower bounds](../curves/README.md) already exclude 18 of the 21 printed sensing coordinates under the bridge-off assumptions. Agreement across two implementations cannot determine the authors’ original channel samples, noise scaling or sensing sectors.

## Run locally

Use the [replay environment](../../../../requirements.txt) from this directory. The first command checks the full archive offline. The second writes 500 channels and 1,000 states to an optional new MATLAB exchange file. Repeat with section 1, 2 or 3 for the other families.

```sh
python -B test_controls.py
python -B same_state.py 0 --mat states.mat
```

For a fresh solve use the complete repository, including the [original Python code](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/rotatable-isac). The case number is 100 times the zero-based setting in the order above, plus a channel index from 0 to 99. Use a new exchange filename.

```sh
python -B fixed_ao.py 0 --mat case.mat
python -B crosscheck.py --solver
```

In MATLAB, from the same directory, use

```matlab
u = load('states.mat');
checks = direct_witness(u.items);
c = load('case.mat');
result = no_reflector(c.items{1});
```

To use the optional native dual bisection on Linux, compile from the included C source. Run the cross-check on the same machine and use the accelerated path only if it matches all 20,480 controls. The Python and MATLAB solvers both work without this library.

```sh
cc -O3 -ffp-contract=off -fno-fast-math -fPIC -shared dual.c -o dual.so
python -B crosscheck.py --library ./dual.so
python -B fixed_ao.py 0 --library ./dual.so
```

The two scalar Python controls use the original solver. Their maximum scaled difference from the batched path is below $3.75\times10^{-14}$ for the saved comparisons, including the recorded block counts. Different BLAS and SVD implementations can move a near-boundary exit. Keep any such differences in a new run.
