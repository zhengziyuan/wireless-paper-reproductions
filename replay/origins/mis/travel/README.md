# 固定共享相位后，给滑动层多少行程才够？

[主实验](../LINKS.md) · [711 个设置](travel.csv) · [分组计数](fractions.csv) · [动态规划](route.py) · [MATLAB 独立复核](check_route.m)

![Budgeted movement and the weakest user's SNR](cost.svg)

主实验允许为每一位用户任意选择停点，因而逐人找最强信号便可求出给定相位下的最优调度。实际移动可能要付出代价。这里保持同一套相位，额外规定先服务方位角小的用户，最后服务方位角大的用户。第二层从行列位移均为零的角点出发，依次访问并返回起点。每次上下左右移动一格花费一个单位。允许在同一位置服务多人。没有假定硬件速度、驱动功耗、控制时延或增益校准值。

每个设置把从初始角点移动到相对角点并返回的最短距离记为一份行程。不同装置的一份行程对应不同的步数。横轴给出最多可以用几份行程。零行程仍用原来的两层相位，只能停在起点。单独重新优化的静止阵面有自己的相位。对于图 10，比较基准是总单元数相同的整块方阵。

## 固定相位的最优调度

Let $Q_{ks}$ be the recomputed **linear** SNR for user $k$ at position $s$. Let $d(r,s)$ count the row and column moves between stops. For any candidate floor $t$, set $C_0(s)=d(0,s)$ if $Q_{0s}\geq t$ and infinity otherwise. For each subsequent user compute

$$
 C_k(s)=
 \begin{cases}
 \min_r \{C_{k-1}(r)+d(r,s)\}& Q_{ks}\geq t,\\
 +\infty & \text{otherwise}.
 \end{cases}
$$

The shortest admissible return has length $\min_s(C_{K-1}(s)+d(s,0))$. Every feasible path ends with exactly one of the tested transitions. Replacing its prefix by the shortest valid prefix cannot increase its length. Induction proves the recursion. Raising the floor never shortens a valid route. All attained minima belong to the finite set of entries of $Q$. A binary search on those entries gives the largest guaranteed SNR for any integer budget. This guarantee holds for the prescribed user order, phases, starting point and grid.

On one axis, the transition to index $s$ is the smaller of $s+\min_{r\le s}(C(r)-r)$ and $-s+\min_{r\ge s}(C(r)+r)$. Use forward and backward cumulative minima on each axis in turn. For $K$ users and $P$ stops this costs $O(KP)$ per tested SNR and $O(KP\log(KP))$ including the search. A second, dense dynamic program stores predecessor choices for the winning routes. The verification checks each realized route and excludes improvements beyond numerical tolerance. The phases are frozen throughout. They could in principle be redesigned for a given route constraint.

## Interpreting the data

- `naive` uses one strongest position per user, with the first maximizer in row-major order. `full` is the shortest trip preserving the original minimum within $10^{-8}$. `p95` preserves 95% of the minimum linear SNR. A user above the minimum may take a weaker position if it saves travel.
- `above` is the shortest distance to exceed the applicable stationary upper bound by $10^{-6}$. The value −1 denotes an unreachable threshold for **these phases**. `first` is the optimized stationary score on the same first layer. `compare` and `ceiling` use equal total hardware in Figure 10 and the same first layer for Figures 9 and 11.
- `snr_2`, for example, is the optimum for a budget of twice `trip`. `travel_2` gives the actual number of moves. [Saved paths](cases/) use zero-based stop IDs in row-major order. The grid of permissible stops has $(m_1-n_1+1)(m_2-n_2+1)$ positions. Setting IDs are zero-based as in the corresponding figure tables. Repeated geometries remain attached to their own figure entries.
- `python -B route.py 10 16 --budget 6` computes a new ordered trip. `python -B distances.py` verifies the figure, schedules, physical inputs and count tables. It also enumerates 6,510 small test paths, including ties. `check_route` in base MATLAB constructs the steering matrices and physically translates the second surface. It uses dense shortest path updates to check attainment and rule out an increase of $10^{-8}$ at all 4,266 budget optima.

## Results

For two round trips 542 of 711 entries preserve at least 95% of the unlimited minimum **linear** SNR. Four trips suffice for that fraction in all entries. To reproduce the unlimited minimum within $10^{-8}$, 709 suffice with four trips and all 711 with eight. These counts combine the three figures and retain repeated hardware configurations as separate plotted entries.

| Figure | Movable entries | Above a stationary upper bound with one trip | Two trips | Four trips | Unlimited |
|---|---:|---:|---:|---:|---:|
| 9 | 591 | 138 | 541 | 587 | 587 |
| 10 | 72 | 5 | 38 | 50 | 50 |
| 11 | 48 | 18 | 40 | 45 | 45 |

For Figure 9, entry 236 (8 by 8, one sliding cell, 32 users) needs 178 steps under the strongest-position rule. With the same phases, 98 steps suffice to retain the unrestricted minimum 6.321625, and 18 steps preserve at least 95%. This particular design does **not** surpass the bound on a stationary competitor. Among all 711 entries, 38 save at least one move at the original minimum. Independent MATLAB reconstruction differs by less than $7\times10^{-14}$ in the linear SNR. See the [validation counts](native.json).
