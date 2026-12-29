# Numerical replay · 数值复核

The code and compact numerical evidence here are independent of the earlier simulation directories. No publication-wide completion claim is made. Each reported check has a stated input population and scope.

**当前可复算**　热点卫星通信图 10 的卫星 20 dB 组已覆盖 U＝1 至 6，每种语言 81 个起点，合计 36,000 个速率。两种语言的 18 个均值均与期刊图示读数有差距。MIS 感知图 3、5、6 已逐项核对两种语言各 6,000 个起点的保存记录，重算九目标方向图，保留 749 和 720 个未通过或未证实的起点。原图读数只参与事后比较。

## Quick start

Use Python 3.12 from the repository root. These commands run offline after dependencies are installed.

```sh
python -m pip install -r replay/requirements.txt
python -B replay/verify.py
```

| Evidence | What can be checked |
|---|---|
| [Figure 10, all six 20 dB cases](strict/validation/hotspot-fig10-grid-20261229/README.md) | All 162 starts, two independent solver paths, 36,000 sample rates and 18 journal comparisons per language |
| [MIS sensing, Figures 3, 5 and 6](strict/validation/mis-sensing-fig3-20261229/README.md) | 12,000 residual and feasibility records, complete failure classification, two selected designs and one diagnostic state, all 30 outer slots and 1,182,636 field values |
| [Figure 10, case 13](strict/validation/hotspot-fig10-case13-20261229/README.md) | The two independent optimizations, same-state MATLAB replay, 1,000 paired draws per selected design and differences from the journal figure |
| [Implementation](strict/hotspot-satcom/README.md) | Corrected vector QT, phase updates, explicit starts, MATLAB commands and the Windows single-step worker |
| [Figure 10 readings](strict/validation/hotspot-fig10-grid-20261229/ieee-fig10-readings.json) | All 54 approximate graphical ordinates with separate reading allowances |
| [Earlier research branch](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict) | Fixed source and evidence snapshot before this release, including retained failures |

[The manifest](MANIFEST.json) records the bytes used by this replay. Check it against a trusted commit. A successful replay means that the included evidence passed the listed tests. It cannot recover private experiment inputs or establish agreement with every published figure.
