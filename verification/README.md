# 本次发行的验证记录 · Verification record

[机器可读记录](checks.json) · [核对程序](validate.py) · [发行文件清单](../replay/MANIFEST.json) · [参数索引](../parameters/README.md) · [从模型求解的记录](../replay/coverage/RECOMPUTED.zh.md)

本页分开报告常规核验、最小依赖下的核验、MATLAB 复算、独立算例及图形核对。记录来自这次本地运行。仓库原有的 GitHub Actions 只覆盖早期样例和指定部件，不能用它们的状态代替下列试验。

## 表 I 参数说明的更新

[热点图 10 的 LoS 复算](../fig10/README.md)另列。下方运行规模与时间属于[先前的六篇记录](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/85fcd1662fa464d966ee7b3f88e8c8d6c34d2a9b/verification/checks.json)。此次修改了 replay 内的说明、索引和对应文本生成器，保留所有历史模拟数据。对图册、问题清单、逐图索引和数值对照执行了离线核查。旧清单摘要、变更前的脚本记录和本次检查见 checks.json 的 `documentation_revision` 字段。新实验没有计入旧版运行次数。

## 从仓库根目录检查

```sh
python -B verification/validate.py
python -B parameters/check.py
python -B parameters/browser/build.py
```

用 Python 3.12 标准库即可。第一条核查清单、各脚本摘要、报告中的汇总关系及独立源码包的成员和内容。第二条重建参数索引，检查 4,160 行、75 个图号和 830 个本地链接。第三条从六份 CSV 重新生成离线页面的内容，逐字节核对。另有单位、样本、停点、分支和字段标记的[反例测试](../parameters/README.md)。本地页面还经过 1,333 个筛选值及全部导出行的程序检查，这项检查模拟页面事件，不评价实际浏览器排版。

## 重新运行数值核验

```sh
python -m pip install -r replay/requirements.txt
python -B replay/verify.py
python -B replay/coverage/rebuilds.py
python -B replay/coverage/proof_geometry.py
```

若只查一个专题，例如多星多 RIS，可用 `python -B replay/verify.py --paper cooperative-satcom`。查看论文图号、独立求解的输入链和终点时，请先读[图号与证据](../replay/coverage/RECOMPUTED.zh.md)。从零开始的大规模试验另有[逐篇命令](../replay/RUN.md)。

## 运行记录

CPython 3.12.16，NumPy 2.3.5，SciPy 1.18.1。每个专题各做两种 Python 核验。在常规环境中按论文运行检查入口并核对相关图表。在精简环境中，让每个脚本在新的隔离解释器里执行，预载 NumPy 和 SciPy 后移除其额外搜索目录。两轮都限制数值库为单线程。公共项目另查覆盖表、问题、图形坐标、版本差异和跨篇算例。

| 专题 | 独立脚本 | unittest 数 | 精简环境，秒 | 常规环境，秒 | MATLAB 单篇，秒 |
|---|---:|---:|---:|---:|---:|
| hotspot-satcom | 93 | 129 | 258.8 | 259.8 | 137.3 |
| mis-sensing | 46 | 58 | 129.3 | 134.0 | 37.9 |
| cooperative-satcom | 48 | 58 | 330.2 | 332.3 | 196.1 |
| rotatable-isac | 42 | 34 | 415.7 | 422.9 | 118.8 |
| two-timescale-ma | 47 | 103 | 146.0 | 148.9 | 133.9 |
| mis-communications | 24 | 48 | 48.2 | 50.3 | 38.0 |
| shared | 9 | 38 | 17.1 | 16.3 | — |

各组有 309 个脚本条目。去掉跨组重复后，**306 个不同的脚本，454 个 unittest 用例**。脚本中的直接断言和扫描不会折算成单元测试数。常规核验在专题内还执行共用目录测试，不能把每组的用例数直接相加。各组检查进程均正常退出。耗时只用于估计复算工作量，依赖本次机器与运行环境。

### 生成图形和核对坐标

- 主图模式覆盖 75 个编号，输出 82 张 SVG 和 69 份 CSV。同一图号可能有不同归一化或不同面板，多图号也可能共享一张图。该次工作还包括单独导出热点图 10 和六个独立算例的求解。总用时 64.7 秒。
- 更新及对照模式逐项检查 350 个文件，其中按制图逻辑写入 290 个，按既有输入保留 60 个。全部与所对照的版本逐字节一致，用时 163.1 秒。这里检验制图的可重复性。大规模优化从何处开始、哪些量必须重算，另见[逐图记录](../replay/coverage/RECOMPUTED.zh.md)。
- [坐标读回](../replay/coverage/GEOMETRY.zh.md)包含 271 图次、92,876 个坐标和 2,693,331 个场图采样。它检查图中标记和数据表的对应关系。要判断物理可行性，仍须检查实际信号、约束和终止记录。

### 独立小算例

[源码包](../quickstart/INSTRUCTIONS.md)只带求解代码、必要输入和使用说明。每篇重新启动求解，与随仓库提供的[同配置数值](../replay/example-results.json)逐项相等。每篇还在主图核验中经另一入口重算。六个小例子的预算与完整图表的预算分开说明。

| 论文 | 代码文件 | 数值输入文件 | 从 ZIP 运行，秒 |
|---|---:|---:|---:|
| mis-communications | 9 | 0 | 1.984 |
| mis-sensing | 9 | 2 | 7.500 |
| rotatable-isac | 15 | 1 | 1.453 |
| two-timescale-ma | 15 | 3 | 11.907 |
| cooperative-satcom | 17 | 0 | 1.422 |
| hotspot-satcom | 23 | 1 | 2.625 |

多星又单独执行一次，生成只含这一篇的离线报告。多星图 4 小例子只读 17 份代码。包内共 75 个成员，独立运行记录不包含旧图或已优化的终态。另有 7 项异常输入测试，见报告中的 `examples`。ZIP 的 SHA-256 为 `cb6435f2835750ff54c0af0300611be08bf52955e97f617c79da79b0ce6c820e`。

### MATLAB 的复算范围

使用 9.13.0.2049777 (R2022b)。第一次运行六篇共 553.0 秒，保留在 [matlab-record.json](../replay/matlab-record.json)。其后补入了风险控制、目录和核验材料，变动清单位于 `matlab.later_file_changes`。本次对最终清单按论文重新运行 `verify_native`，每组独立校验文件身份。前后两次 MATLAB 运行共对照 3,766 个数值字段，六篇的返回内容逐项相同，最大绝对差为 0。该差异衡量 MATLAB 在两版文件上的重复性。Python 与 MATLAB 之间的数值差异另列。逐篇记录在 `matlab.final_checks`。

这一入口验证已保存状态、所选对照和部分独立算法。各图的独立优化范围以[双语言证据表](../replay/coverage/README.md)和 [MATLAB 说明](../replay/MATLAB.md)为准。另用独立的泊松计数方法复算[热点风险预算](../replay/origins/hotspot/risk-target/README.md)中的 6,750 个概率，复核输入与实现的 87 个摘要。该项耗时 28.1 秒，与六篇的常规入口分开计。

## 如何理解验证通过

验证程序正常退出表明所列检查和阈值在相应范围内得到满足。一次数值优化可能因为达到上限退出，某些设定可能无法达到保护目标，某些旧图的数值或原始测量仍可能缺失。对这些情况，正确的检查结果是保留失败状态、范围和证据。不能由通过检查推断所有论文读数均正确或所有算法达到全局最优。

## English

The recorded runs separate the ordinary Python entry points, minimally provisioned processes, MATLAB checks, solver examples and chart generation. The [manifest](../replay/MANIFEST.json) covers the replay tree. Its SHA-256 is `c1ccc85b97d08c6302b3f12fa9ccdc5da2ec5539e92cb73e2f1f7a08fef35b01`. The validator checks file identities and internal consistency. To repeat a numerical study use its [solver instructions](../replay/RUN.md). The repository's older CI jobs have a narrower scope than the local runs recorded here.
