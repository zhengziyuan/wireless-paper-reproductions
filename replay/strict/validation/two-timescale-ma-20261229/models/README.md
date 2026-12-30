# Scattering, position errors and grid comparisons

[Figures 13 and 14 · Eight antennas](pair14/README.md) · [Figures 15 and 16 · Six antennas](pair16/README.md) · [Scattering model and replay](SCATTERING.md) · [Figures 17 and 18 · Location errors](POSITIONS.md) · [Figures 19 and 20 · Grid searches](../sets/README.md) · [Ordered sample comparisons](../finite/README.md)

## Reference axes for Figures 13–20

**图 17 和图 18 的原曲线各有 51 个横坐标。** 旧配置各列 11 个刻度，只覆盖其中每隔五个的点。图 19 从 D = 3 到 18，图 20 从 D = 3 到 12。本目录把论文读数与独立仿真分开。

The [public preprint v2, pages 15 and 16](https://arxiv.org/pdf/2410.05912v2#page=15) supplies the comparison data. Its PDF digest and eight decoded form digests are in [vectors.json](vectors.json). These are chart readings with finite plotting precision. The paper’s private simulation arrays are unavailable.

| Figures | Reading | Data points |
|---|---|---:|
| 13–16 | 1 through 600 on each of six lines per panel, separated by model and Rician factor | 14,400 |
| 17 | User error from 0 to 1 m by 0.02 m, four lines | 204 |
| 18 | Antenna error from 0 to 0.05 wavelengths by 0.001, four lines | 204 |
| 19 | Two sequences on 16 grid sizes and two constant SCA lines | 34 |
| 20 | Two sequences on 10 grid sizes and two constant SCA lines | 22 |

The [reader](extract_reference.py) binds each panel, path, stroke colour, tick count, coordinate range and horizontal spacing. Colour distinguishes the scattering models in Figures 13–16. The three pairs appear in descending Rician-factor order in the PDF. In Figures 17–18, solid lines are for N = 6, M = 5 and dashed lines are for N = 4, M = 3. Figure 18 draws all four curves twice. Their coordinates agree exactly. The last labelled tick is at 3127.48 in the form coordinates, inside the right edge at 3135.

For each saved vertical coordinate `y`, recover the rate with `lo + (y - y0) * (hi - lo) / (y1 - y0)`. The pair `[y0, y1]` is stored under `vertical_units` and `[lo, hi]` under `rates`. The axis check runs offline without the PDF.

```sh
python -B test_reference.py
```

To re-extract the same values, place a local copy of the linked version outside the repository. This optional test uses `pypdf==6.21.4` and makes no network calls.

```sh
python -B extract_reference.py /path/to/2410.05912v2.pdf
```
