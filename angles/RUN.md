# 多星多 RIS 图 4、5 · 继续优化和检查

这个文件夹里没有曲线、结果表、初始相位或预先求好的发射方案。程序先用几何参数计算信道，再依次做第一轮复算、追加搜索和角度检查。默认示例是图 4 的 0.08 档。

在解压出的 `checked45` 文件夹中使用 Python 3.12。每次选一个新的输出目录。

```sh
python -m pip install -r requirements.txt
python -B angles45.py --all --out full
python -B check45.py full
```

打开 `full/figure-4.svg` 和 `full/figure-5.svg` 看图。上半部是六个人中最低的信干噪比（SINR），下半部是两种匹配发射方法的差。两个图号的坐标范围不同。表中所有 SINR 都是线性值，越高越好。

只选图 4 的 0.11 档，可运行 `python -B angles45.py --figure 4 --limit 0.11 --out one`。单档会生成表格和逐项记录。计算整张图可用 `--figure 4 --curve`，两张都算用 `--all`。

| scores.csv 的列 | 含义 |
|---|---|
| original | 第一轮数值复算 |
| same_start | 只在原解上增加优化预算 |
| refined | 允许额外起点，在符合限制的方案中按分数选优 |
| follow_up | 从 refined 的胜出方案接着优化，没有更换起点 |
| angle_pass 和 follow_pass | 继续优化前、后的角度检查，1 为通过 |
| prior_user_1 到 prior_user_6 | refined 对应的六人 SINR |
| after_user_1 到 after_user_6 | 继续优化后的六人 SINR |
| change | follow_up 减 refined，保留原差值 |
| gt_after 和 max_W_after | 受保护站干扰与噪声之比、三颗卫星中的最大平均发射功率（W） |

只有每个用户自己那一行反射相位能改变他接收的场。AP 先固定发射波束，按用户调整角度，再重算波束。两种 MR 则在角度变化时一并考虑功率的变化。每次都检查每颗卫星的 50 W 平均功率上限和保护站的干扰限额。详细公式、对照和适用边界可在[项目说明](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/main/angles)中查看。

`check45.py` 核对表格、用户数据、停止标记和图上的坐标。它不会重新求解。想独立复核，先完成两张图的求解，再在 MATLAB 中运行以下命令。已用 R2022b 测试。

```matlab
addpath('origins/coop/polish')
a = check_polish('full/records', [], 'full/geometry.json');
b = check_polish('full/records');
c = verify_curvature('full/records', 'full/geometry.json');
```

第一项共用几何输入重算功率、干扰、用户表现和各个角度的导数，第二项独立生成几何。第三项直接求功率跟着角度改变时的二阶导数，适用于两种 MR 的这 48 个结果。这里检验的是已经算出的方案。两种语言独立计算远距离传播相位时，末位误差可能让角度检查的结论不同。

## English

Use Python 3.12 in this folder. The commands above regenerate both figures from geometry, including the numerical baselines and the follow-up angle optimization. Use a fresh folder for every run. The CSV records all six linear SINRs before and after the last step. Passing an angular test does not establish a global optimum. The MATLAB commands verify common-input physical values and derivatives, rebuild geometry separately, and compute analytic reduced Hessians for the two matched-beam policies.
