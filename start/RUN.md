# 多星多 RIS · 从头计算图 4 和图 5

这个小包里只有程序、依赖清单、说明和许可。它先按几何位置计算信道，再求反射相位、波束和发射功率。包里没有旧图、结果表、预先算好的相位或波束。

## 先试一个点

用 Python 3.12 打开解压后的 `fig45` 目录，运行

```sh
python -m pip install -r requirements.txt
python -B solve45.py --out one
```

打开 `one/report.html`。默认是图 4 的 0.08 档，意思是受保护站允许的干扰为噪声的 8%。三颗卫星每颗平均功率最多 50 W，六位用户各有一块 25 单元的反射面。用信道统计量算每个人的信干噪比，再取六人中的最低值。MR-TTS 按当前信道调方向，表里也按统计量计分。数值越大越好。为了考察较紧限额的方案能否沿用，程序也会从较小的限额开始算。

- **Original** 是第一轮复算。
- **从原解接着算** 只使用这一轮的起点，继续调整反射相位，每次都重新分配发射功率。
- **Refined** 还让其他合适的起点参加比较。只保留一整套符合功率、干扰限制的可行方案。额外计算要花时间。通过角度检查也不能保证全局最优。

## 换档或重算整张图

每次用新的输出目录。两张图的低轨链路莱斯因子分别为 20 dB、0 dB。限额可选 0.01、0.02，依次到 0.12。

```sh
python -B solve45.py --figure 5 --limit 0.08 --out other
python -B solve45.py --figure 4 --curve --out four
python -B solve45.py --all --out both
```

`both/report.html` 会显示两张图的三个方法。每条线上的每个点都由这一轮程序计算。放大后仍难分辨的点可在下方数字表查看。

| 文件 | 可以查什么 |
|---|---|
| `scores.csv` | 第一轮、原起点追加优化、全部起点择优、六人各自的结果、功率和干扰 |
| `states/*.json` | 每条搜索路径的初值、终值、停下来的原因、相位和发射参数 |
| `run.json` | 计算环境、起点数、试探次数、角度检查和结果表摘要 |
| `origins/coop/polish/search.py` | 搜索规则与限制 |
| `origins/coop/propagation/wave_solve.py` | 第一轮的信道和发射方案 |

计算期间检查 Python 层面对常见图表、数组和历史解文件的打开操作。这项检查不监视外部数值库内部的文件访问。不同平台最后几位或停止轮数可能变化。

[模型和公式](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/348bf572fa31214f598a78eb52a5963dff88cd02/replay/origins/coop/polish) · [完整仓库](https://github.com/zhengziyuan/wireless-paper-reproductions)

## Run in English

From the extracted `fig45` folder, install the pinned requirements and run `python -B solve45.py --all --out fresh`. For one point, omit `--all` and optionally choose `--figure 5 --limit 0.08`. Open `fresh/report.html` or `fresh/scores.csv`. Each row reports the original numerical solve, continuation from that start and the best feasible candidate after testing additional starts. The metric is the minimum of six linear statistical SINRs. Each satellite has a 50 W average power budget. MR-TTS adapts to channel realizations but is also scored with channel statistics. The chosen candidate may fail the angular stopping test. These are feasible simulation results with extra search costs and no joint global optimality claim.
