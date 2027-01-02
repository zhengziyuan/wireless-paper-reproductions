# 滑动阵面通信图 8 · 改变四个方向的跨度

图 8 的四用户算例里，数值优化给出了很好的分组。把两端的方位角各收窄 $17.5^\circ$ 后，它还能否利用同样的停点把人分开？这里可以重新算相位、读出每人实际选择的位置，并用一个不依赖优化器的上界检查结果。

~~~sh
python -B variations/run.py comm --values 42.5 60 72.5 --output new-comm
~~~

照原[四单元模型](../replay/origins/mis/communication-theory/FOUR_CELLS.md)，设极角 $45^\circ$，方位角依次为 $-x,-x/3,x/3,x$。$x$ 可在 $20^\circ$ 到 $85^\circ$ 间选取 1 至 5 档。固定层有 $2\times2$ 个单元，间距半波长。滑动层有一个单元，允许四个停点，调度没有行程代价。结果文件中的位置从 0 开始，先按行、再按列编号。每个用户独立挑选停点，两层相位不随用户改变。

每档先独立执行[通信优化器](../replay/origins/mis/communication.py)。每种配置 6,000 个起点，每个筛选 32 步，选取前六个。滑动方案额外加入静止解对应的起点。接下来每个起点先做五个平滑阶段，每阶段最多 45 步，再用真实最弱信噪比优化，最多 500 步。`smooth` 保存五个阶段的状态、步数和函数调用数。`passes` 只表示末段对当前分组的一阶检查通过，不能代表前面每一段都收敛。改方位角时重新构造整幅阵列响应与平移因子。对训练好的候选，转到每档角度后先重算复场，再给四人各自挑停点。保留同一对相位下四位用户中的最小 SNR。每档补入一个对称解析候选，另外让静止解在滑动单元取单位系数时参与比较。这样可以明确分辨增加可用动作与更换训练条件的影响。

## 独立验证可行值

用 $a_{un}$ 表示第 $u$ 个方向第 $n$ 个单元的传播相位。令 $c=\pi\cos(\alpha_u)/\sqrt{2},\,b=\pi\sin(\alpha_u)/\sqrt{2}$，则该行的四项为 $0,c,b,c+b$。令 $v_n$ 为四个单位模系数，$\theta$ 为滑动层相位。停在 $j$ 时

$$
F_{uj}=\sum_n v_n\exp\bigl(\mathrm{i}(a_{un}+\theta\,\mathbf1_{n=j})\bigr),\qquad
S=0.01\min_u\max_j |F_{uj}|^2.
$$

静止模型中 $\theta=0$。程序按上式重加每个单元，保存所有候选在新角度的四项 SNR 和四个停点。对称候选取[解析构造](../replay/origins/mis/communication-theory/FOUR_CELLS.md)的正负方位分组，若两组均衡交点超出允许区间则截在端点。60° 的特殊达界证明不自动推广到其他角度。

## 不用枚举连续相位的两用户上界

取任意两人 $u,v$，先指定他们的停点 $j,k$。记 $d_n=a_{vn}-a_{un}$。把两个场的相位各自对齐后，利用三角不等式可得

$$
\min(|F_{uj}|,|F_{vk}|)\le
\frac{|F_{uj}|+|F_{vk}|}{2}
\le\max_{t,\theta}\sum_n
\left|\cos\frac{d_n+t+\theta(\mathbf1_{n=k}-\mathbf1_{n=j})}{2}\right|.
$$

$t$ 是两个输出相位的差。为每个余弦独立选一个正负号，就可去掉绝对值。最大化公共转角 $t/2$ 后，求和变成复数和的模长。

- 若 $j=k$，移相抵消，枚举 16 组符号即可，结果为 $\max_{\epsilon_n=\pm1}|\sum_n\epsilon_n e^{\mathrm i d_n/2}|$。
- 若 $j\ne k$，让其余两项的带符号和为 $R$。受影响的两项同号时，和落在方向 $e^{\mathrm i(d_j+d_k)/4}$ 的一条线段上。异号时落在与其垂直的线段上。两条线段的半长都是 2。模长对线段参数为凸函数，因此只需检验
  $|R+s e^{\mathrm i(d_j+d_k)/4}|$，其中 $s\in\{2,-2,2\mathrm i,-2\mathrm i\}$。

记上面得到的幅度上界为 $B_{uv}(j,k)$。对每种调度的六对用户取最紧上界，再枚举所有调度，

$$
S^\star\le0.01\max_{j_1,\ldots,j_4}\min_{u<v} B_{uv}(j_u,j_v)^2.
$$

每对用户单独最大化，会放宽原本应当共用的相位约束。故两用户上界与可行值之间可能还有空隙。`pair_upper` 是这一上界与相干上限 0.16 中的较小值。`viable` 是考虑 $10^{-12}$ 数值容差后，尚未被可行值排除的调度数。剩下的调度也可能因其余约束而失败。计算用双精度浮点数，不能靠末位相等代替解析证明。

**English.** Change the four azimuths while retaining the same array and input SNR. Each independent solve competes with transferred commands and explicit geometric candidates, all evaluated by direct field sums. Eliminating two output phases gives a finite upper-bound calculation for each pair, then a check over all 256 joint schedules. See [comm.py](comm.py) for both calculations.
