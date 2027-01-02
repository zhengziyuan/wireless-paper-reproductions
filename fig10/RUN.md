# 复算图 10

[读结果](README.md) · [参数与方法](METHOD.md) · [全部点](POINTS.md) · [English](#english)

## 先跑最关键的单热点

[下载独立求解包](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/fig10/solver.zip)，解压后进入 fig10-los。只想计算新图，用这个小包即可。也可以在完整仓库根目录运行同样的命令。测试环境为 Python 3.12、NumPy 2.3.5、SciPy 1.18.1。完整仓库的依赖文件路径为 replay/requirements.txt。

~~~sh
python -m pip install -r requirements.txt
python -B fig10/solve.py B 13 --out trial
python -B fig10/check.py --results trial --partial
~~~

独立包只含代码、说明、许可证、依赖列表和六套布局。唯一 JSON 是 scenes.json。里面还保留旧增益，新求解器只取坐标，增益重新算。包内没有论文图、读图值、历史得分或预存解。重新解压后用它独立跑了 A13、B13 和 B01，前两项的全部起点和 6,000 个样本速率、后一项的不可行证明均与公开结果一致。

- B 是原统计程序的阵列和用户坐标，A 是分开指向的假设。编号 1–6、7–12、13–18 分别对应卫星莱斯因子 0、10、20 dB，每组的热点人数从 1 到 6。
- 编号 13 的 B 会打印无 RIS、两阶段、交替优化三项均值，约为 9.9404、15.3776、15.3776。A 对应 4.7401、10.5664、10.5664。B01 至 B04 只输出准入检验和界。可在 [B13.json](results/B13.json) 查看波束、相位、各个起点和样本结果。
- 默认 50 个起点。加上 `--starts 2` 可以快速试算。缩小预算请配合 `--partial`，不把小预算结果当成主图。选择新的输出目录，程序会拒绝覆盖同名求解记录。

## 两套模型全部重算

~~~sh
python -B fig10/solve.py B 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 --out all
python -B fig10/solve.py A 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 --out all
python -B fig10/check.py --results all
python -B fig10/extra.py --results all --out more.json
python -B fig10/balance.py --results all --extra more.json --out balanced.json
python -B fig10/ring.py --results all --out hexagon.json
python -B fig10/precision.py --results all --out refined.json
~~~

后四行依次做两阶段候选补强、固定相位下的均衡服务、六人间距复核和未通过起点的精度复核。均衡服务的输出合并了两种几何，仓库按模型拆为 fair/A.json 和 fair/B.json。精度复核针对本机保存的未通过起点，其他平台的浮点路径和停止次数可能不同。

## 用完整仓库查历史、查原图、复核全部记录

以下命令依赖仓库中的历史记录和原图独立读数。绘图和比较都在数值设计完成后进行。

~~~sh
python -m pip install -r replay/requirements.txt
python -B fig10/legacy/replay_legacy.py --out history.csv
python -B fig10/legacy/fresh_ao.py --out independent-ao.json
python -B fig10/check.py
python -B fig10/supplement.py --out reviewed
python -B fig10/report.py --out reviewed
~~~

`check.py` 重新计算主图每套入选波束的信号、干扰和噪声，检查保护门限与功率。另按先乘波束再叠加反射路径的顺序重算每个样本。它复用信道生成和随机数，与优化器的接收功率计算路径分开。用 `report.py --results all --extra more.json --out reviewed-local` 可从本机的完整新解作图，默认历史对照来自 fig10/legacy。若要更换历史输入，将两项输出分别命名为 legacy.csv 和 fresh.json，放到同一目录，再用 `--legacy` 指定该目录。

| 记录 | 复查范围 |
|---|---|
| [主图验证](checks.json) | 36 组准入，32 组可行。4,800 个起点中 4,793 个按原规则停止，96 个入选解全部达标。逐次核对 96,000 个热点总速率。另从头复算四组各两个起点。 |
| [附加验证](supplement.py) | 32 项补强、9 项间距对照、108 项均衡服务，共核对 149,000 个样本总速率。两轮检查的最大绝对误差均低于 5.1 × 10⁻¹¹，公开逐次总速率保留十位小数。 |
| [历史补算](legacy/fresh.json) | 3 个缺失位置各 50 次新启动，每次 50 轮。独立验算新状态的有用信号、干扰、噪声与普通用户保护。 |
| [差值表](comparison.csv) | paper 为印刷图独立读数。reading_allowance 是读图不确定范围。archive、B、A 的差值均为该结果减去原图读数。空值由缺档或不可行引起。 |
| [主方案](scores.csv) · [补强](extra.csv) | moment 为统计目标，mean 为逐次速率的均值，se 为样本标准误。方法差值的标准误先逐次相减再计算。active_HUs 统计个人平均速率大于 10⁻⁷ 的热点人数。 |
| [准入](limits.csv) · [公平性](fair.csv) | lower、upper 是线性值，ceiling_dB 才是分贝。均衡表中的 min_HU_mean 是先对每人求样本平均再取最小。 |

起点的种子由 3309957、热点数和起点编号共同决定。选解依据是含噪的统计目标。信道评估采用分开的三组随机流，同一场景的方法共享同一批星地、星面和面地散射。1,000 是每个方案的评估次数。不同设置会复用随机数，各组证据不应叠加成独立样本量。所有误差条只反映固定模型与入选方案下的衰落抽样不确定性。

## English

[Download the solver only](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/fig10/solver.zip), extract it and run the first three commands in the fig10-los directory. A full checkout uses replay/requirements.txt. Cases 1–6, 7–12 and 13–18 cover satellite factors of 0, 10 and 20 dB respectively. Within each block the number of hotspot users increases from 1 to 6.

Run the full grid and check its results with the second block. The last four commands test extra two-stage candidates, fixed-phase equalization, hexagonal spacing and additional precision. The final command block needs the full repository for archival data and paper comparisons. Check results are conditional on the specified geometry and estimator. Monte Carlo draws are paired within each comparison.
