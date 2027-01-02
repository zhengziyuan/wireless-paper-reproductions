# Long links and terminal links with finite-distance phases

[中文说明](#中文说明) · [D1–D8](DERIVATION.zh.md) · [MATLAB](MATLAB.md) · [Matched comparison](paired.csv) · [Extra search](pool/README.md)

All 216 configurations are optimized from physical parameters. For each panel and each transmit element, compute the distance phase before forming the first four channel moments. Keep reference-distance gains and the diffuse model fixed. The earlier [main run](../propagation/README.md) used a plane-wave approximation on long links. On the surface-to-user leg both branches already used finite distances.

The current directory retains the three-start algorithms. The extra [shared candidate search](pool/README.md) addresses several avoidable local losses, including one that materially changes the single-spacecraft comparator in Figure 11. Do not use a ratio from this three-start branch as a limit on achievable performance.

## Run

Use [the project environment](../../../RUN.md) and change into this directory. Start with an unused output path. No paper figures, digitized values or previous endpoints are inputs to the first command.

```sh
python -B solve_exact.py fresh --first 0 --stop 216
python -B exact_tables.py --from-states fresh
python -B differences.py --fresh fresh
```

The second command verifies the new endpoints, outputs 11 vector charts and saves their numerical coordinates and start diagnostics. Only the third command joins earlier [same-control](../propagation/long-links.csv) and [power-refit](../propagation/orbit.csv) data. An in-memory alternative, `python -B exact_tables.py --solve plots`, writes the chart products without the state files. For a quick check of the published records run the following.

```sh
python -B test_exact.py
python -B exact_tables.py
python -B differences.py
python -B pool/audit.py
```

Each figure below is generated from [curves.csv](curves.csv). The horizontal variable and strategy labels follow [the figure definitions](../updated/clean_model.py). Here “finite phase” means phase from geometric distances. Phase commands are continuous.

| Variable | Plots |
| --- | --- |
| Per-satellite power | [2](figure-02.svg) · [3](figure-03.svg) |
| Protected-terminal limit | [4](figure-04.svg) · [5](figure-05.svg) |
| Subsurfaces and fading | [6](figure-06.svg) · [7](figure-07.svg) · [8](figure-08.svg) · [9](figure-09.svg) · [10](figure-10.svg) |
| Matched total power and element count | [11](figure-11.svg) · [12](figure-12.svg) |

## 中文说明

**一次只改变一个问题。** 把卫星到用户、保护站与 RIS 的长距离相位按逐阵元、逐子面计算。末段沿用原球面路径。参考增益、标称反射效率、散射模型、角点位置和原来的三个相位起点均保留。功率步加强了每步的上下界检查。比较固定策略时可以分离传播相位影响，重跑整个优化以后还会混入起点、定价精度和局部停止点的变化。

[通道计算](dense_links.py)保留一般矩阵形式，独立检查其退化到远场秩一模型时是否还原旧公式。1,507 项[数值检查](tests.json)抽取 11 类阵形与子面数量组合，另有人造的高秩测试。人为相位只检验四阶矩和求导程序。物理图的坐标只来自实际路径模型和优化控制。工程安装问题另见[法向](../mount/README.md)与[净空](../elevated/README.md)。

### 读懂四列比较

以下是六用户最小 SINR，线性域。表中的旧模型为原公开复算的球面末段分支。

| 设置与方法 | 旧模型 | 改变相位模型后统一回缩 | 保持原指令并重分功率 | 三起点重新求解 |
| --- | ---: | ---: | ---: | ---: |
| S048 AP-AO | 0.276845 | 0.275237 | 0.276569 | 0.276593 |
| M046 AP-AO | 13.423150 | 13.422799 | 13.424028 | 13.291770 |
| M062 MR-TTS-PA | 3.828728 | 3.828627 | 3.828720 | 3.629308 |

在 [1,152 项对照](differences.json)里，统一回缩后的中位比值约为 0.999976，之后重分功率的每一项都有提升。三起点重算相对重分功率结果有 258 项高、649 项低、245 项在相对容差 $10^{-7}$ 内。这并非统一的优化器胜负计数。AP 和两阶段 MR 可能进入不同局部解，PA 还必须使用**当前入选 AP 的相位**。M062 的两条 PA 控制因此有不同的输入相位。

### 哪些结果能复核

- 216 个设置中，120 个为三星，每个有八种策略。96 个为单星，各有两种策略。共 1,152 份[终态](checks.csv)和 1,656 条[相位起点记录](starts.csv)。全部通过各自的停止规则。某次功率重算之后，旧的角度停止判据不一定还成立。
- 包括直接链路和 PA，共 4,383 次固定相位功率求解，4 次补救。M005 的三个起点重置了价格，S094 补入最不利波束的约束。最终保留的各步归一化功率间隙均低于 $5.82\times10^{-8}$，终态低于 $4.50\times10^{-8}$。这些数值只约束给定相位的发射子问题。
- 两轮从程序源文件开始的求解在本次计算环境下得到相同的 216 条配置记录，11 份 SVG 和四份表与诊断文件也逐字节相同。独立 MATLAB 回代所有终态，逐用户 SINR 的最大绝对差小于 $1.49\times10^{-9}$。这一回代没有在 MATLAB 内重跑角度搜索。
- 单星 S084 至 S088 的两阶段 MR 最低 SINR 从 0.4453 降到 0.2202。旧版 `audit.json` 的 `budget_downsteps` 只检查图 2–5。图 11 及跨图相同配置需查看[完整预算检查](pool/README.md)。图 12 的和速率使用同一批控制，不能把两个指标当作两次独立验证。
