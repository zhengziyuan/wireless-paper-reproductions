# Numerical replay · 数值复核

The code and compact numerical evidence here are independent of the earlier simulation directories. No publication-wide completion claim is made. Each reported check has a stated input population and scope.

**当前可复算**　热点卫星图 10 的 10 dB 和 20 dB 两组均覆盖 U＝1 至 6。每种语言 162 个起点，共 72,000 个速率，两组各有 18 个方案均值。每种语言只有 10 dB、U＝2 的无 RIS 均值在读图容差内。多星图 2 至 12 的 1,128 个坐标均从两种语言的逐用户结果复算。ISAC 核过 95 次线搜索试探和 27 个终态。MIS 感知保留了两种语言各 6,000 个起点及所有失败分类。逐项限制和参考偏差见下表。

## Quick start

Use Python 3.12 from the repository root. These commands run offline after dependencies are installed.

```sh
python -m pip install -r replay/requirements.txt
python -B replay/verify.py
```

| Evidence | What can be checked |
|---|---|
| [Hotspot Figure 10, the 10 and 20 dB groups](strict/validation/hotspot-fig10-grid-20261229/README.md) | 324 starts, two independent solver paths, 72,000 sample rates and 36 journal comparisons per language |
| [MIS sensing, Figures 3, 5 and 6](strict/validation/mis-sensing-fig3-20261229/README.md) | 12,000 residual and feasibility records, complete failure classification, two selected designs and one diagnostic state, all 30 outer slots and 1,182,636 field values |
| [Cooperative satellites, Figures 2–13](strict/validation/cooperative-figures-20261229/README.md) | Per-user SINRs for both implementations at 1,128 plotted positions, 36 historical timing measurements, four scalar counterexamples and a separate user-count diagnostic |
| [Rotatable-array ISAC, Figures 3, 5 and 7](strict/validation/rotatable-isac-20261229/README.md) | 27 terminal states, 95 line-search trials, 6,015 block decisions and an overlapping earlier audit of 285 available designs. No incomplete average is used |
| [Figure 10, case 13](strict/validation/hotspot-fig10-case13-20261229/README.md) | The two independent optimizations, same-state MATLAB replay, 1,000 paired draws per selected design and differences from the journal figure |
| [Implementation](strict/hotspot-satcom/README.md) | Corrected vector QT, phase updates, explicit starts, MATLAB commands and the Windows single-step worker |
| [Figure 10 readings](strict/validation/hotspot-fig10-grid-20261229/ieee-fig10-readings.json) | All 54 approximate graphical ordinates with separate reading allowances |
| [Earlier research branch](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict) | Fixed source and evidence snapshot before this release, including retained failures |

[The manifest](MANIFEST.json) records the bytes used by this replay. Check it against a trusted commit. A successful replay means that the included evidence passed the listed tests. It cannot recover private experiment inputs or establish agreement with every published figure.
