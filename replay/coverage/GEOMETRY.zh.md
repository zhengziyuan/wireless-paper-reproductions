# 新图怎样与计算结果核对

[图号与实验](GALLERY.md) · [47 组检查的数值](geometry.csv) · [坐标复核程序](proof_geometry.py) · [故意改错的测试](test_graphics.py) · [从输入重新求解的记录](RECOMPUTED.zh.md)

## 验证范围

下面的 271 项包含同一图号的不同算法版本、参数敏感性和补充图。表里的坐标检查数含曲线、标记、误差条等，不能用来估计独立信道的样本数。方向图的网格另计。最大误差按 SVG 内部坐标表示，保留六位小数。

| 研究 | 检查组 | 图表检查 | 坐标检查 | 物理场网格 | 最大差值 (px) |
|---|---:|---:|---:|---:|---:|
| 双时间尺度可移动天线 | 6 | 24 | 33,475 | 0 | 0.005999 |
| 可转阵列通感 | 14 | 115 | 6,835 | 0 | 0.006270 |
| 多星多 RIS 协作 | 12 | 71 | 12,760 | 0 | 0.001333 |
| 卫星热点 | 6 | 14 | 20,727 | 0 | 0.006565 |
| 滑动通信 | 3 | 12 | 12,253 | 0 | 0.006190 |
| 滑动感知 | 6 | 35 | 6,826 | 2,693,331 | 0.006508 |
| 合计 | 47 | 271 | 92,876 | 2,693,331 | 0.006565 |

## 从数表到像素

1. 仅将本次生成的 SVG 当作待检对象。从刻度的文本数值 $x_i$ 和图内位置 $p_i$ 恢复轴的映射。线性轴上

   $$
   a=\frac{\sum_i(x_i-\bar x)(p_i-\bar p)}{\sum_i(x_i-\bar x)^2},\qquad b=\bar p-a\bar x.
   $$

   同时要求斜率符号与坐标方向一致，刻度残差小于 0.023 px。纵轴向上而屏幕位置向下。通感图 17 的反向横轴单独处理。
2. 对数表给出的 $(x,y)$，用两轴的变换分别得到 $(\hat p,\hat q)$，与图中实际位置 $(p,q)$ 比较。一般顶点的判据为 $\max(|p-\hat p|,|q-\hat q|)<0.023$ px。数表中还检查相应物理量，如多星的六用户最小值、通感效用与速率和误差的关系。滑动感知的方向图独立计算波束场，并根据色阶边界检查每个格点。颜色代表区间，单凭颜色无法恢复原始浮点幅度。
3. 另做 27 个反例测试，在内存中改动输入和成图。包括删掉一个点、对调颜色、改变服务信道的种子和改变多星系统中一位用户的 SINR。每个测试都要求相应检查拒绝错误。旧版重扫和继续优化的通感图都用 `final-*.svg` 文件名，检查程序用表名、目录和文件名前缀一起定位两组结果，分别测试。

## 复查

在仓库根目录执行以下命令。第一条也可加 `--paper cooperative-satcom` 只检查多星多 RIS。程序要求各组图表、坐标及场样本的数量与 [geometry.csv](geometry.csv) 一致。像素差按上面的容差判定，表中末位舍入只用于报告。

~~~sh
python -B replay/coverage/proof_geometry.py
python -B replay/coverage/test_graphics.py
~~~

坐标一致能检出绘图时读错列、交换图例等问题。若模型、数表和图同时采用错误的物理参数，这一层可能仍然通过。因此[模型与推导](../THEORY.zh.md)、[求解记录](RECOMPUTED.zh.md)和[版本比较](../NUMBERS.zh.md)分开提供。旧论文的 EPS、PDF 和 SVG 只在历史对照层使用。

## Reading the counts

Each check compares a newly rendered chart with simulation data. The CSV separates coordinate checks from physical field samples. Repeated charts and algorithm versions count separately. These counts measure coverage of the display checks. They imply neither an independent sample size nor a proof of optimality.
