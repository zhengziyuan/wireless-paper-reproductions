# Satellite parameter tables · 两篇卫星论文的表 I

**两套实现都核对了 36 行。** 学位论文第 3、4 章的两张参数表共有 34 行数值，对应 39 个配置字段或带单位的分支值。另两行指向外部天线方向图，未获独立验证。多星论文期刊表 I 的默认用户数为 2，只有图 4、5 采用用户确认的 6。热点论文图 10 在这里保留了正文的通用参数和早期统计程序。期刊表 I 另列的 LoS 参数见[三版复算](../../fig10/README.md)。

| Source | Parameter rows | Numeric rows | External references | Scope |
|---|---:|---:|---:|---|
| Cooperative satellites, chapter 4 | 16 | 15 | 1 | Ground-terminal radiation pattern remains external |
| Hotspot satellites, chapter 3 | 20 | 19 | 1 | Reflector pattern remains external |

Each implementation checks the 39 entries, the 18 general-setting controls, power and noise conversions, and 15 deliberately wrong configurations. [The independent outputs](comparison.json) include each numerical value. [The input record](parameters.json) preserves row identifiers, digests, source line anchors, units, original configuration identities and a separate published table transcription. It draws on [the earlier chapter audit](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/parameter-tables-source-qualified-v1).

## How the versions differ

**Cooperative satellites.** [Table I on page 291](https://doi.org/10.1109/JSAC.2024.3460068) has 15 parameter rows, including the external pattern row. The 14 numeric rows contain 17 numeric bindings in the transcription. Each matches the corresponding chapter value. The chapter also specifies 2 kW for the GEO equivalent power. This value does not appear as a row in the journal table. N = 16 and J = 3 follow the mathematical symbols. The baseline has U = 2 and K = 1. [The comparison](../strict/validation/cooperative-figures-20261229/README.md) explains the figure-specific user counts and the conditional interpretation for Figures 11 and 12.

The interference entry is −12.2 dB in Table I. The adjacent prose on page 290 gives an upper bound of +12.2 dB. We retain the signed table value, which converts to a normalized interference-to-noise ratio of approximately 0.060256. The reference noise of −94 dBm is about 3.9811 × 10⁻¹³ W. The normalized ratio must be distinguished from a power in watts. The unit ambiguity on the plotted interference axis remains visible.

**Hotspot satellites.** [Section VI](https://doi.org/10.1109/TWC.2023.3309957) gives general settings in the text. Table I on p. 3658 also lists LoS values. The Figure 10 caption on p. 3662 identifies statistical CSI and the satellite-link sweep without specifying the terrestrial factor or protection threshold. Its default U = 6 and K = 10 are changed together in the user-count sweep. There are always 16 streams and 25 subsurfaces. Case 13 has one HU and 15 NHUs at a satellite factor of 20 dB. The total power is 100 W. For the temperature and bandwidth in the chapter table, the thermal-noise calculation k<sub>B</sub> × T × B gives 6.497334194 × 10⁻¹³ W using the SI Boltzmann constant.

| Interpretation | Ground factor | NHU requirement | Linear NHU target |
|---|---:|---:|---:|
| Instantaneous chapter baseline | 0 dB | +3 dB | 1.9952623 |
| Historical statistical runner overrides | 20 dB | −3 dB | 0.5011872 |
| Earlier general-setting comparison | 0 dB | +3 dB | 1.9952623 |
| Archived statistical MATLAB branch, 25 W | 20 dB | ≈ −3.0103 dB | 0.5 |
| [Table I LoS rerun](../../fig10/README.md) | 20 dB | −3 dB | 0.5011872 |

The original historical configuration alone omits the two statistical overrides. The audit checked them in the retained Python and MATLAB runners. The +3 dB control uses [separate case construction](../strict/hotspot-satcom/final_ieee_scene.py) and the [MATLAB equivalent](../strict/hotspot-satcom/strict_hotspot_ieee_case_settings.m). The LoS entries in the final Table I agree closely with the archived statistical inputs. This supports the LoS interpretation without identifying the exact run behind every point. The 39 checks in this directory retain the chapter-based scope. The table above adds context and does not increase that count.

## Recheck

From the repository root, after installing [the replay requirements](../requirements.txt), run

```sh
python -B replay/tables/satellite.py
```

The Python command also compares against the stored MATLAB result. To recompute the MATLAB checks locally, run

```matlab
addpath(fullfile(pwd,'replay','tables'))
v = verify_satellite_tables();
disp(v.settings)
```

The five columns in `settings` are HU count, NHU count, satellite Rician factor in dB, the same factor on a linear scale, and the linear NHU target. The published inputs allow these checks without the private source documents. They cannot establish historical random draws, exact radiation patterns, or the geometry of every original realization.
