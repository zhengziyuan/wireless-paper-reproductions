# 多星多 RIS 图 4、5 · 把没通过的 12 项再算一遍

[下载独立计算包 · 约 65 KiB](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/angles/checked45.zip) · [运行说明](RUN.md) · [完整数表](scores.csv) · [公式和二阶推导](METHOD.zh.md) · [上一版](../start/README.md)

**结论没有变。** 上一版有 12 项满足功率和干扰限制，但角度检查没通过。这次从同一套方案继续算，72 项都通过了。两版最低 SINR 最大只差约 0.000000000011。曲线看起来一样，是因为这个差别远小于线条的宽度。

| 版本 | 怎么算 | 通过角度检查的项数 |
|---|---|---:|
| Original | 从几何参数和信道统计量求第一轮方案 | [保留原停止记录](../replay/origins/coop/propagation/README.md) |
| Refined | 继续调相位和分功率，并比较其他合适的起点 | 60 / 72 |
| 本次补充 | 从 Refined 每个入选方案接着算，进一步检查每个角度 | 72 / 72 |

每个图有 12 档干扰限额，3 种发射方式，共 36 项。六位用户共享三颗卫星，每颗卫星平均功率最多 50 W。每个点画的是那套发射和反射方案下，六人中最低的统计信干噪比。数字越大越好。

## 图 4

![图 4。追加计算后，三种方案各 12 档都通过角度检查。](figure-4.svg)

MR-S 按平均信道发射，MR-TTS 跟随当前信道。两条线接近，所以单独画出它们的差。从 0.05 这一档开始，图中 MR-S 略高。两个采样点之间的精确交点仍未知。

## 图 5

![图 5。12 个采样档位上 MR-TTS 的最低 SINR 都更高。](figure-5.svg)

低轨链路的莱斯因子从 20 dB 改成 0 dB 后，MR-TTS 在这 12 档都领先。它需要知道当前信道。图 4 和图 5 纵轴范围不同。

## 最后一步改了什么？

- **AP 自由调整波束。** 图 4 有 10 项在重新计算波束后，个别用户的角度仍能微调。现在按用户逐个检查反射面，再计算发射波束，直到两种角度检查都通过。每人的检查门槛还收紧了 50 倍。
- **MR-S 和 MR-TTS 采用匹配波束。** 图 4 的 0.11 档，两种 MR 都曾因试探步找不到可接受的改进而停止。这次算出每个角度变化时，最佳功率分配怎样跟着变化，再一起调整 150 个角度。两种 MR 都在原方案上通过了检查。

这些改进让停止条件更可靠。数值差别极小，不能据此主张有实际的速率提升。达到局部停止条件也不能保证全局最优。

## 自己核对

把下载的计算包解压，进入 `checked45`，用 Python 3.12 运行

```sh
python -m pip install -r requirements.txt
python -B angles45.py --all --out full
python -B check45.py full
```

打开新生成的 `full/figure-4.svg`、`full/figure-5.svg` 和 `full/scores.csv`。包里不含旧图、旧曲线数值或预先求好的相位。两张图都是这一轮算完才画出来的。使用完整仓库时，第二、三条命令把脚本路径分别改为 `angles/angles45.py` 和 `angles/check45.py`。

<details>
<summary>Python 和 MATLAB 分别检查了什么？</summary>

[Python](angles45.py) 保存[每个方案的起点与终点](records/)，包括六人的数值、角度、功率和干扰。[检查程序](check45.py)核对数表、角度标记和两张图的 96 个折线点，包括 24 个差值点。

[MATLAB](../replay/origins/coop/polish/check_polish.m) 用相同几何输入重新评价了 144 个起终点和 10,800 个角度导数，72 项停止判断完全一致。独立按距离生成相位时，导数的数值差异可能超过停止门槛，两套记录分别保留。

针对两种 MR 的 48 个终点，还用 [MATLAB 公式](verify_curvature.m) 独立计算二阶导数，与 [Python 的数值方法](curvature.py) 比较。结果支持它们在各自的功率分配规则下接近局部最大值。AP 只报告一阶检查。

[MATLAB 数值记录](matlab.json) · [本轮计算与核对摘要](checks.json) · [独立包构建程序](build.py)

</details>

## English

The original solver and the Refined curves remain available. This follow-up resumes each winning design, including those that exhausted a line search. All 72 designs now meet the angular stopping tests with shared channel inputs. The largest absolute change in minimum SINR is approximately 1.07 × 10⁻¹¹. The two MR policies also have independent numerical and analytic reduced-Hessian checks. These diagnostics concern local behavior. [Run the calculation](RUN.md#english) to regenerate both figures and their controls from geometry.
