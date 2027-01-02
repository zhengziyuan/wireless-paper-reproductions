# Joint MIS phase and position ceilings for sensing Figs. 15–16

[中文推导与数值证书](DERIVATION.zh.md) · [Planar comparison](ceilings.csv) · [10 m comparison](nearby.csv) · [Enumeration record](directions.json)

The [supplementary six-target calculation](priced/README.md) settles the last case in each propagation model. The [complete hardware table](comparison/README.md) now has 20 certified two-bit wins and four MIS wins per model. MIS also wins every one-bit comparison. The rest of this note retains the original geometric bounds.

## First set of bounds

A feasible two-bit electronic RIS control beats **every** MIS setting in 19 of 24 planar comparisons. The same certificates transfer to both 10 m checks, each with 19 strict separations. These comparisons concern the worst-target linear SINR in the [reconstructed sensing model](../../ECHO_MODEL.md). The electronic device can change its entire word between target slots. The MIS holds both phase maps fixed and can choose any of nine offsets per target. The bound allows arbitrary continuous phases on both layers and includes offsets shared by two or more targets.

| Setting | Declared gain | Archived gain |
|---|---|---|
| Fig. 15, all six powers | Two-bit floor above MIS ceiling | Two-bit floor above MIS ceiling |
| Fig. 16, 1 or 2 targets | MIS floor above two-bit ceiling | MIS floor above two-bit ceiling |
| Fig. 16, 3–5 targets | Two-bit floor above MIS ceiling | Two-bit floor above MIS ceiling |
| Fig. 16, 6 targets | Two-bit floor above MIS ceiling | Overlapping bounds here |

[The reverse test](opposite.csv) proves that MIS commands are stronger than all two-bit words at one and two targets. The same fixed MIS controls are stronger than **all one-bit words in all 24 settings**. Both results survive each of the two 10 m path models, holding the original hardware phases fixed. An overlap cannot settle the ordering. The two-bit lower bound uses the commands in [stops](../stops/), before any further finite-alphabet search. No hard-coded SINR, old plot coordinates, achieved MIS objective or local optimum enters the proof. This is an additional analysis of the model. It does not establish the same ranking for a different echo equation, joint coherent processing over stops, a switching cost, or a measured surface.

## Reproduce offline

Use Python 3.12 and NumPy, with the sibling `../stops/` and `../polish/` files present. Run from this directory.

```sh
python certify.py check
python certify.py make new-proof
python certify.py replay
python reverse.py
python reverse.py --write new-opposite.csv
```

- `check` reads the seven stored envelopes, reconstructs all 72 comparison rows and spot-checks the inequalities. It includes a constructive two-target chain check, direct Cartesian range evaluation and sample integer enclosures. It does not repeat the full schedule sweep.
- `make` starts with the geometry, computes every envelope and re-evaluates the electronic commands. It writes three files to a new directory. An existing directory is refused.
- `replay` rebuilds from source in memory before comparing all three files byte for byte after normalizing line endings. It also performs the quick tests. The initial build and separate replay matched exactly. The runs took approximately 44 s each. The quick check took 4.5 s on the test host.
- `reverse.py` reads only the settings and continuous phase commands, reconstructs all nine patterns per design, and checks all 84 reverse comparisons. With `--write`, it produces a new table and refuses to overwrite an existing file. For one or two targets the independent `chain_lower` column starts from the geometry alone.

## What is verified

The operator norm of two steering rows controls a repeated stop. With distinct stops the desired field amplitudes are averaged before raising the bound to the fourth power. Shared-slide phase loops and uncovered cells impose losses even if the inter-target interference in this branch is discarded. If needed, a finite output-angle support test retains an explicit factor for the missing continuous angles. Only the reference phases associated with the targets are gridded.

For the six nontrivial direction sets, 43,072 stop assignments represent all 82,224 injections by planar reversal. The single-target case has a direct coherent bound. The additional support grids contain 1,770,756 points plus the separate chain tests. Of the former, 731 require the quadratic refinement, 12 reach a matrix factor and one needs a second factor attempt. Float iterates merely propose integer vectors or factors. The proof uses outward arithmetic for the terms that decide the comparisons.

In the CSV files of the forward test, `point` starts at zero. `avg_amplitude_upper` applies to distinct assignments. `mis_upper` is the larger of `shared_upper` and `distinct_upper`, with an empty branch recorded as zero. `ris2_lower` rounds down and the upper bounds round up. All SINRs are linear. `ris2_above_all_mis` tests the two outward decimal labels directly. In [directions.json](directions.json), divide `limit`, `exterior` inside the witness, and `penalty` by $2^{20}$. The witness shows a stop assignment at the largest reported bound. It carries no optimality claim. Its penalty is in unscaled pair-disagreement units. `record` hashes the ordered target-to-stop bytes followed per representative by the four-byte big-endian amplitude bound in integer units. Differences in floating proposals can alter refinement counts on other platforms. A replay mismatch should be inspected.

## 如何读两张表

在图 15、30 dBm 的存档系数下，只按 100 个单元相干相加得到约 409.6。加入几何相消后，互异停点的平均振幅至多 86，重复停点的最弱 SINR 至多 0.993521134。两分支合并后，上界 224.054542337 低于二比特指令下界 240.531730683。

图 16 三目标的存档系数更接近分界。平面上界 265.173264346 仍低于 270.100477917。换成 10 米实际双腿长度并计入 $1/R$ 幅度变化后，两值分别为 268.277713102 和 269.953491698。转移上界仅在平面子问题中借助对称性，电子控制用两段距离直接复评。前两张表中的 0 只表示这两条界未能分离。结合 [反向检验](opposite.csv)，三个传播版本各有 19 项可证明二比特更强，4 项可证明 MIS 更强，余一项尚未判定。一比特在每个版本的 24 项均低于 MIS 可行下界。图 16 存档六目标受干扰影响明显，单靠有用场振幅的上界会留出较大余量。

[补充推导](priced/DERIVATION.zh.md)将其他五个目标的回波纳入每个停点的必要条件。补算后，[三个版本](comparison/README.md)各有 20 项二比特更强、4 项滑动更强。平面的两条可行指令差约 2.70137 dB，二比特相对所有滑动指令能保证的差额至少为 0.083619300 dB。
