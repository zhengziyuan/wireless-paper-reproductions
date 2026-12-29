# Numerical replay · 数值复核

The code and compact numerical evidence here are independent of the earlier simulation directories. No publication-wide completion claim is made. Each reported check has a stated input population and scope.

**当前可复算**　热点卫星通信论文图 10 的 U＝1、卫星因子 20 dB 点，使用期刊默认地面 0 dB、NHU ＋3 dB。保存了两个语言各 6 个起点、60 次主动波束更新、24 个相位终点及共 6,000 个速率值。独立复算通过，三方案均与图示读数有差距。历史版本另存。图中读数只参与事后比较。

## Quick start

Use Python 3.12 from the repository root. These commands run offline after dependencies are installed.

```sh
python -m pip install -r replay/requirements.txt
python -B replay/verify.py
```

| Evidence | What can be checked |
|---|---|
| [Figure 10, case 13](strict/validation/hotspot-fig10-case13-20261229/README.md) | The two independent optimizations, same-state MATLAB replay, 1,000 paired draws per selected design and differences from the journal figure |
| [Implementation](strict/hotspot-satcom/README.md) | Corrected vector QT, phase updates, explicit starts, MATLAB commands and the Windows single-step worker |
| [Figure 10 readings](strict/validation/hotspot-fig10-grid-20261229/README.md) | All 54 graphical ordinates, digitization procedure and why the old simulation bank cannot be reused |
| [Earlier research branch](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict) | Fixed source and evidence snapshot before this release, including retained failures |

[The manifest](MANIFEST.json) records the bytes used by this replay. Check it against a trusted commit. A successful replay means that the included evidence passed the listed tests. It cannot recover private experiment inputs or establish agreement with every published figure.
