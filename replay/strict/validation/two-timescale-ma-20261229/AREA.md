# Motion region and user count

[Figure 9 means](fig09/area-means.json) · [Source readings](fig09/area-source.json) · [Checks](fig09/area-checks.json)

**图 9**　两种语言均已覆盖 1,800 组。原始随机场景不可恢复时，使用同一组公开重建的距离、方向及复数散射样本。在 A = 0.5、线性 κ = 100 的 MA-MRT 点，均值为 13.609866 bit/s/Hz，读图约为 9.129418，两者相差 4.480447。保留原图曲线和数值差异。

![Figure 9. Movable MRT and ZF at two Rician factors](fig09/area.svg)

Use the [replay environment](../../../README.md) and run here.

```sh
python -B test_area.py
python -B area_charts.py
python -B area_case.py 9 1741
```

The last command regenerates the complete geometry, obtains 1,000 complex fading draws and recomputes the rates at the two saved sets of coordinates. It also solves the three fixed-array comparators. Run `python -B one_geometry.py 9 17 41 --compute` in a full checkout for a fresh Python coordinate search, or add `--write-input example.json` in place of `--compute` for a new input file. The following MATLAB example uses that input from this directory.

```matlab
pkg = fullfile('..','..','..','..','strict','two-timescale-ma');
addpath(pkg);
config = jsondecode(fileread(fullfile(pkg,'configs','full-ao10000-fig03-18-v2.json')));
job = jsondecode(fileread('example.json'));
moving = mobile_pair(job,config);
fixed = fixed_draws(job,config);
```

## Numerical population

The ordinate averages 100 geometries. Every geometry uses 1,000 instantaneous realizations. All rates use 1 W. The whiskers show one standard error across the 100 geometry means. This leaves the uncertainty due to the unavailable original author inputs unquantified.

| Figure 9 check | Value |
|---|---:|
| N, M | 6, 5 |
| Linear κ | 6, 100 |
| A | 0.5 to 1.3 by 0.1 |
| Mobile rates checked across the two implementations | 7,200,000 |
| Fixed rates on 200 distinct input settings | 1,200,000 |
| Coordinate actions checked | 7,141,728 |
| Largest error against the independent mobile evaluation | 9.07 × 10⁻¹¹ |
| Largest absolute sample difference between languages | 7.41 × 10⁻⁶ |
| Largest absolute difference in a geometry mean | 2.70 × 10⁻⁷ |
| Longest coordinate trajectory | 3,386 sweeps |
| First-stop or stored-certificate misses | 0 |
| Plotted ordinates checked per language | 36 |

The larger cross-language sample discrepancy is in MA-MRT. The coordinate difference is at most 4.38 × 10⁻⁷ wavelengths. Passing the separate solver and physical checks leaves the cross-language deviations and the article discrepancies visible. The three fixed comparators have no Figure 9 article curves.

## Which solves were shared

Python had 1,620 earlier complete geometries. Those 3,240 mobile designs were checked before filling the gap. Of the remaining 360 designs, 341 used same-language trajectories from larger regions and 19 required fresh optimization. MATLAB used 2,943 such trajectories and solved 657 branches afresh. Together these counts give 3,600 mobile designs per language.

A fixed array uses the same lattice, channel, power and draws throughout a region sweep. Those checks use one fixed key for each geometry and factor. For a movable array, a saved trajectory is eligible only when the full original sequence, including every intermediate antenna placement, remains feasible in the requested region. The starting lattice and inputs must coincide. Restricting the region cannot improve a maximization optimum. When the original maximizing update is still feasible it also maximizes the restricted coordinate problem, up to the verified tolerance. This argument applies successively to every update. Every transferred sequence was checked again at its target bounds, with the same first-stop test and physical budget. The wider runs used Figure 6 at 30 dBm and Figure 7 at 20 dB. No trajectory was transferred between languages.

## Data layout

Ordinals are zero-based, with `100 × slot + geometry`. In Figure 9 the first nine slots use κ = 6. The next nine use κ = 100. Each `area-NNNN.json` page holds 50 entries in this order.

1. Ordinal and source-input digest.
2. Two reuse records (Python, MATLAB). Each gives a bit mask, source figure and original ordinal. Bit 1 denotes MRT, bit 2 denotes ZF. A zero mask indicates no wider trajectory.
3. Two vectors of means in MA-MRT, MA-ZF, FPA-MRT, FPA-ZF and FPA-OPT order.
4. Five maximum paired sample differences or bounds, then three deviations from the earlier Python fixed records. A bound for a reused fixed record includes any additional deviation by the triangle inequality.
5. Final mobile coordinates for each language and method, the diagnostics in `area.FIELDS` order and the numerical decision at each implementation’s own positions.

[area.py](area.py) reconstructs the group means, positional tests, warning counts and signed reference differences. It rejects a different abscissa, dimensions or source label. The compact release includes the terminal positions and diagnostic summaries. Raw trajectories and full per-iteration certificates remain outside the package.
