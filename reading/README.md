# 六篇论文的复算读本

**热点图 10 有更新。** 下列读本保留原出版时的版本。读到 +3 dB 或统一门限的结果时，请同时查阅[表 I 的 LoS 参数和三版对照](../fig10/README.md)。第 13 组的保护上限约 1.15 dB，高于 −3 dB，低于 +3 dB。

[对应代码和数据](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/348bf572fa31214f598a78eb52a5963dff88cd02) · [问题清单](../replay/ISSUES.zh.md) · [版本说明](../replay/VERSIONS.zh.md) · [复算方法](../replay/coverage/RECOMPUTED.zh.md) · [逐项验证](../verification/README.md)

先看 14 页摘要。每篇用两页对照一个能改变结论的设置和相应的改法。各篇的第二页合计列出 23 项原程序错误，另有四项数值提醒或算法改进。页内链接指向本次计算使用的固定版本。

| 下载 | 内容 | 大小 |
|---|---|---:|
| [数值复核摘要 · PDF](Findings.pdf) | 14 页，含六个算例、差值、改法和适用条件 | 0.42 MiB |
| [仿真图册 · PDF](Chartbook.pdf) | 171 页，目录后有 170 个主图或补充图页，按图号链接 SVG 和数据表 | 4.18 MiB |
| [模型与推导 · PDF](Derivations.zh.pdf) | 211 页，六篇文章的模型、优化条件、上界与可运行算例 | 1.70 MiB |
| [参数对照 · HTML](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/reading/Parameters.html) | 含 4,160 行数据和 75 个图号的主图，支持固定一行比较和导出筛选结果 | 7.00 MiB |

**参数对照。** 把文件保存为 `Parameters.html`，在浏览器中打开。所有参数和图都嵌在文件中，无需服务器。点击外部链接时才需要联网。选多星图 4，搜索 `method=AP-AO x=0.06`，固定一行，再查看同一干扰预算的其他方法。筛选只作用于参数表。为避免把不同预算混为一谈，主图仍保持完整。

| 摘要页 | 研究问题 | 继续核对 |
|---|---|---|
| 2–3 | 热点交替优化和联合更新的工作量与速率 | [同时保护和分时服务](../replay/origins/hotspot/CASE13.md) |
| 4–5 | 为什么单星增加搜索后，三星与单星的比值会变小 | [可行解和上界分别相除](../replay/origins/coop/spherical/pool/finish/matching-bound/interval/README.md) |
| 6–7 | 怎样分开天线位置和功率分配的收益 | [交叉对照](../replay/origins/ma/LOADING.md) |
| 8–9 | 旋转方案的效用、速率和误差是否来自同一状态 | [联合筛选](../replay/origins/isac-kkt/receiving/final/README.md) |
| 10–11 | 滑动阵面如何用不同分组服务用户 | [四单元解析例](../replay/origins/mis/communication-theory/FOUR_CELLS.md) |
| 12–13 | 在网格上优化的旁瓣为何需要连续角域复查 | [扇区极值](../replay/origins/mis/peaks/METHODS.md) |

原始文件的 SHA-256 列于 [SHA256SUMS](SHA256SUMS)。在本目录用 `sha256sum -c SHA256SUMS` 核对。Windows 用户可运行 `Get-FileHash -Algorithm SHA256 -Path *.pdf,*.html`，将结果与清单逐项比较。独立生成参数对照的方法见[参数目录](../parameters/README.md)。

## English

The three PDFs are Chinese reading copies. The companion [figure gallery](../replay/coverage/GALLERY.md) has English labels, and the [machine-readable comparisons](../replay/values.csv) retain unrounded values. Download the HTML to filter all settings locally and compare two rows. Every public file in this folder was prepared from the [same code revision](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/348bf572fa31214f598a78eb52a5963dff88cd02). No original publication figures, personal files or proprietary solver packages are bundled.
