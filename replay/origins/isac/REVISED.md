# Corrected simulation figures

[Main table](revised.csv) · [Assignment map](run.json) · [Means and standard errors](statistics.json) · [Selection rule](METHOD.md) · [Independent runs and v2 readings](GALLERY.md)

These plots measure the **first additional search budget**. The [first joint selection](../isac-kkt/README.md) includes additional local and coupled optimization. The [combined figures](../isac-kkt/receiving/final/README.md) also include receiving-setting refinement. Here the first-transfer plots use the run plan and simulation summaries. The [renderer](revised.py) needs no historical curve coordinates. It writes one row for every plotted point, with the solver setting ID, physical quantities, standard errors, sample count and number of changed designs. Run `python -B revised.py` to verify the 16 drawings and all 706 rows, or use `python -B revised.py --output fresh-charts` for a new copy.

For each channel and setting, the candidates include the independent solution and all computed primary designs with matching array dimensions, propagation bank, user count, gain law, surface presence and compatible mechanical bounds. Power changes rescale the beam matrix and recompute the user SINRs with unchanged noise. The selection maximizes the specified utility before averaging the 100 channel results. All three quantities refer to the **same** selected design. The additional budget gives access to extra feasible candidates. It does not certify that the best possible design has been found.

The uniformly generated primary bank supplies every candidate in these panels. Dedicated continuation or initialization controls use different budgets on subsets of settings and remain separate. No two-sided diagnostic result can enter a front-only panel. To evaluate the gain from joint rotation without sharing across configurations, use the [independent experiment](RESULTS.md).

## 中文说明

本页只展示首次复用的可行设计。绘图只读运行计划和新仿真统计，不读论文中的旧纵坐标。每一个信道都保留独立求解的设计，再从其他约束相容的设置中寻找更高效用的候选。不同信道禁止互选，正面与历史双面增益不互选。不同权重和功率下要重新计分，再按新效用决定是否采用。图中均值取自同一批 100 个信道，不因停滞而删除样本。

这一步需要额外搜索预算。更大的可行域可以继承较小范围内的合法候选，选择后的单调性有一部分来自这一规则。判断双端旋转结构和算法自身的效果，可对照[独立求解与旧图](GALLERY.md)。后续只给部分设置的更严迭代和未过补测不混入同预算的主候选集。

## Transmit power at b = 0

The front-only gain admits positive direction cosines. The alternative two-sided law appears only in the [control gallery](GALLERY.md).

### 2. Weighted utility

![Figure 2. Weighted utility with shared feasible designs](charts/revised-02.svg)

### 4. Sum rate

![Figure 4. Sum rate with shared feasible designs](charts/revised-04.svg)

### 6. Beampattern NMSE

![Figure 6. Beampattern NMSE with shared feasible designs](charts/revised-06.svg)

## Directional elements at b = 2

Increasing power permits a rescaled version of each lower-power design. Selecting on utility can allow the rate to increase at the cost of a less accurate pattern.

### 3. Weighted utility

![Figure 3. Weighted utility with shared feasible designs](charts/revised-03.svg)

### 5. Sum rate

![Figure 5. Sum rate with shared feasible designs](charts/revised-05.svg)

### 7. Beampattern NMSE

![Figure 7. Beampattern NMSE with shared feasible designs](charts/revised-07.svg)

## Number of BS antennas

Each aperture is a 1 × M linear array. The aperture changes the communication initialization and the propagation stream. See the [second experiment with matched paths](charts/matched.svg).

### 8. Weighted utility

![Figure 8. Weighted utility with shared feasible designs](charts/revised-08.svg)

### 9. Sum rate

![Figure 9. Sum rate with shared feasible designs](charts/revised-09.svg)

### 10. Beampattern NMSE

![Figure 10. Beampattern NMSE with shared feasible designs](charts/revised-10.svg)

## Number of users

The 2 × 4 transmitter serves two to six users. Arbitrarily small user rates remain feasible in this sum-rate objective. No transfer takes place between user counts.

### 11. Weighted utility

![Figure 11. Weighted utility with shared feasible designs](charts/revised-11.svg)

### 12. Sum rate

![Figure 12. Sum rate with shared feasible designs](charts/revised-12.svg)

### 13. Beampattern NMSE

![Figure 13. Beampattern NMSE with shared feasible designs](charts/revised-13.svg)

## Mechanical rotation limits

The first named array scans the horizontal axis. The other limit is fixed as indicated. The [common-limit experiment](charts/common.svg) is separate.

### 14. Weighted utility

![Figure 14. Weighted utility with shared feasible designs](charts/revised-14.svg)

### 15. Sum rate

![Figure 15. Sum rate with shared feasible designs](charts/revised-15.svg)

### 16. Beampattern NMSE

![Figure 16. Beampattern NMSE with shared feasible designs](charts/revised-16.svg)

## Rate and sensing fidelity

The weight increases along each path, from 0.1 to 1,000. The horizontal axis decreases to the right. Only the four schemes with a surface are shown. The finite set of candidates explains the ordering of the two metrics.

### 17. Rate versus NMSE at 37 weights

![Figure 17. Rate versus NMSE at 37 weights with shared feasible designs](charts/revised-17.svg)
