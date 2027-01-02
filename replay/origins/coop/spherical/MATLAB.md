# 全单元球面传播的 MATLAB 复核

在本目录执行，或先将本目录加入 MATLAB 搜索路径。

```matlab
multi = check_exact('multi');
single = check_exact('single');
```

默认读取本目录 `states` 下的 `multi-*.json` 或 `single-*.json`。若状态存放在另一个目录，第二个参数填写包含 `states` 的父目录。只接受 `profile = exact`。多星组独立检查 120 个设置、960 个终态，单星组检查 96 个设置、192 个终态。每个终态都重算六个用户的 SINR。所需代码为 [check_exact.m](check_exact.m) 和上一级的 [six_links.m](../six_links.m)，不依赖优化工具箱。

## 复核方法

沿用参考点的增益和散射模型。卫星天线、子面均用实际三维偏移。设参考向量为 $v$，收端偏移减发端偏移为 $\delta$，则距离增量可写为

$$
\Delta d=\frac{2v^\mathsf{T}\delta+\|\delta\|^2}{\|v+\delta\|+\|v\|}.
$$

参考距离与增量分别生成复相位，避免直接相减两个地球同步轨道量级的距离。每个发射阵元到各子面的相位分别计算。相位矩阵保持稠密。接收式 $h^Hw$ 对应信道列相位 $\exp(+2\pi i d/0.025)$，距离单位为 m。程序还用纵向投影与垂直分量复核上述增量。

AP 波束从价格加权矩阵的 Cholesky 分解重算，并对比白化后的最优 Rayleigh 商。MR-S 使用均值波束，MR-TTS 从末段条件分布计算四阶矩，另用方差公式复核并累加自干扰。PA 沿用 AP-AO 的相位。价格上界针对固定反射指令的发射端子问题。程序验证保存的终态，不重演相位搜索轨迹。推导见 [D1–D3](DERIVATION.zh.md)。

## 输出读法

- `maxima` 依次为六用户 SINR、最小 SINR、价格上界、单星功率、保护站泄漏的最大绝对偏差，以及最大功率超限和最大泄漏超限。`worst_id` 和 `worst_method` 对应上述七项。`by_method` 按方法汇总。
- `min_power_margin_W` 和 `min_gt_margin` 是上限减实际用量的最小值。功率单位为 W，保护站泄漏已用噪声归一化。计算保留负余量，不缩放已给定的系数。`outside_python_power_tol`、`outside_python_gt_tol` 分别统计超限大于 $10^{-7}$ W、$10^{-8}$ 的终态数。
- `min_price_margin` 为价格上界减实际最小 SINR 的最小值。`min_gap_margin` 为 $2\times10^{-7}$ 减重算归一化间隙的最小值。`outside_python_gap_tol` 统计重算间隙超出独立 Python 物理检查容差的终态。程序另查保存的价格证书。
- `orientation_error` 去掉公共参考相位后核对阵列轴向。`reference_phase_error` 单列双精度参考相位差。高轨参考距离相位对浮点末位很敏感，跨语言容差与原求解停止阈值应分别查看。`max_excess_by_link_m` 依照 `curvature_order` 给出各链路相对切平面近似的最大附加距离。

## 新的控制版本

```matlab
pm = check_exact('multi',fullfile(pwd,'pool'));
ps = check_exact('single',fullfile(pwd,'pool'));
pairs = check_exact('matched');
```

在当前目录运行。前两条分别回代 [960](pool/native/multi.json) 和 [192](pool/native/single.json) 个共同指令集的终态。最后一条独立读取 [十组等候选数目实验](pool/matched/README.md)的设计向量。在局部精修后及第二次共同筛选后分别计分，合计 [480 个终态](pool/matched/native.json)。各组的分数基于本组设置，没有从先前图线插值。
