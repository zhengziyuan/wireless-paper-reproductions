# 从空目录求解六个例子 · Six fresh solves

这是一条约半分钟的本机核验路径。每次只启动一个求解进程。六个小例子都实际做优化，范围小于全部图号的重算。需要核对一整幅图时请看[按图分列的计算记录](coverage/RECOMPUTED.zh.md)。

从仓库根目录开始。以下命令将结果写入自己新建的目录。要保留多次结果，请更换目录名。

~~~sh
python -m pip install -r replay/requirements.txt
python -B replay/independent_examples.py --check-files
python -B replay/independent_examples.py --paper cooperative-satcom --output fresh-satellite
python -B replay/independent_examples.py --output fresh-six
~~~

打开 `fresh-satellite/cooperative-satcom/result.json`。`example.per_user` 是分方案、分用户的六个线性 SINR，`example.weakest` 取每行的最小值。`dependencies` 列出实际加载的本仓库求解脚本和初始数据。可以先核对 AP-AO 的最弱值是否约为 1.167675，再把其他方法也代入最小值计算。该例按图 4 的低轨莱斯因子 20 dB、每星最多 50 W、门限 0.01 三起点设置执行。图 11 的星座对比、信道变化和额外搜索需要另外运行[完整重算](origins/coop/spherical/regenerate/README.md)。

## 每个子目录中有什么

| 论文 | 脚本 | 初始数据 | 这次计算的一个可复核结果 |
|---|---:|---|---|
| 卫星热点 | 23 | 一份坐标和参数 | case 13 关掉热点流后，15 位用户的统计共同门槛上界约 1.150554 dB，低于对照门限 +3 dB，高于[表 I 的 LoS 门限 −3 dB](../fig10/README.md)。另算 8 条六热点瞬时信道 |
| 多星多 RIS | 17 | 无数据文件 | 从代码里的几何生成信道。AP 无反射面为 0.521884，AP-AO 为 1.167675 |
| 可移动天线 | 15 | 几何和两份散射输入 | 两个布局，每个 10 次。ZF 的平均快时标速率由 33.2290 变为 34.9705 bit/s/Hz |
| 可旋转通感 | 15 | 一份信道抽样表 | 42 号设置，两个信道各作 3 步联合二阶优化，各自提升约 0.00001423 和 0.00001108 |
| 滑动阵面通信 | 9 | 无数据文件 | 四用户，固定与滑动方案最弱线性 SNR 分别为 0.052341 和 0.133565 |
| 滑动阵面感知 | 9 | 两份场景配置 | 九目标、30 dBm。单 PRI 与存档系数的最弱 SINR 分别为 21.78246 与 40.50070 dB。两数不可解释成算法增益 |

[上次运行摘要](example-results.json)给出全部示例的分项数值。这里不要求不同环境的非凸迭代走过完全相同的浮点轨迹。功率、角度、误差、返回码和约束边界需分别核对，不能把两个样本推断为总体统计。

## 怎样检查曲线没有被用作输入

1. [入口](independent_examples.py)按[依赖清单](example-files.json)校验 SHA-256。清单来自上一次执行的本仓库代码和数值输入，合并后去重为 61 份 Python 文件和 7 份输入。它不含参考答案。多星和滑动通信各自只需要代码。
2. 卫星热点的常规输入还保存了旧程序的误差、历史数组形状、样本汇总等信息。这里用[单独文件](example-data/instant-inputs.json)只保留布局、参数和编号。`python -B replay/example_geometry.py` 检查其来源，独立求解时只向子目录提供这份小文件。
3. 每个子目录创建后核查文件集合和内容。启动 CPython 的 `-I -S -B` 子进程，先加载 NumPy 和 SciPy，再将本地代码路径设为该子目录。旧图、求解结果、数值对照表和上次摘要不放入子目录。
4. [输入检查](example_inputs.py)监测求解期间的 Python 文件打开事件。会拒绝图像文件和目录内未登记的数据。结束时复查输入文件哈希、实际加载的本地脚本和数值依赖，然后才写 `result.json`。此检查用于防止意外回读，不限制本机任意第三方库的原生 I/O。
5. 本次六个例子的 `example` 字段与[常规入口](solve_one.py)的输出在同一环境逐项相同。换用其他输入做研究时，请在副本中修改对应求解器。已发表数据请保留原文件，以便重新验证。

## English

`independent_examples.py` creates a new folder per selected paper, copies the listed source and initial conditions and runs a separate CPU solver in each one. No reference result or figure is copied into the solver directory. The cooperative-satellite and sliding-communications examples use only Python source. The remaining studies need supplied geometries, channel samples or model settings. A second run in the full release directory produced equal numerical results for all six examples in the recorded environment. These small examples show the computation and input provenance. For full sweeps and their scope follow [RUN.md](RUN.md).
