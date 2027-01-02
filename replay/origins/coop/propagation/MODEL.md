# Propagation and the RIS reference point

[中文要点](#中文要点) · [Implementation](propagate.py) · [Element-distance audit](wave_paths.py) · [Path lengths](paths.csv)

## One convention for both sources

Use the physical field $e^{-ikD}$, $k=2\pi/\lambda$, with $\lambda=0.025$ m. The received stream is $h^H w$. A distance $D$ therefore contributes $e^{+ikD}$ to an entry of the channel **column**. Store $\phi=\overline{\Gamma}$, where $\Gamma$ is the physical coefficient programmed on a reflecting element. A globally conjugated signal convention would also work if applied to every path, beam and command.

For one user, let $U$ be its location, $R$ the panel reference, $S$ a LEO and $G$ the GEO. Write $D_{XY}=\lVert Y-X\rVert$. Suppress gains and array offsets temporarily. Each LEO has a direct and reflected term. The GEO has the same two legs into the user. Their reflected-to-direct phasors before the command must be

$$
z_X=e^{ik(D_{XR}+D_{RU}-D_{XU})},\qquad X\in\{S,G\}.
$$

The [signed control](../geometry.py) already uses this convention for the LEO reference element. Its GEO direct and incident scalars have the opposite sign while its terminal leg is common to both sources. This gives $e^{ik(D_{GU}-D_{GR}+D_{RU})}$ instead. The multiplier that corrects that ratio is $e^{2ik(D_{GR}-D_{GU})}$. A phase common to both GEO terms cancels in the ratio. A change to the shared command would rotate the LEO ratio as well.

The `scalar` control fixes only the two GEO scalars. It keeps both old incoming RIS factors, all gains, the signed transmit steering, the terminal leg and the rest of the model. The issue identified here concerns the earlier reconstruction. It does not establish how an unobserved transmitter firmware or historical experiment treated its phases.

## Steering derived from element locations

For any ray $v=Y-X$, write $D=\lVert v\rVert$, $u=v/D$. The element offsets at its origin and destination are $q_X$ and $q_Y$. Define $\Delta=q_Y-q_X$. Then

$$
\lVert v+\Delta\rVert
= D + u^\top\Delta +
\frac{\lVert\Delta-u(u^\top\Delta)\rVert^2}
{\lVert v+\Delta\rVert+D+u^\top\Delta}.
$$

The rationalized final term avoids subtracting two orbital ranges. It is also the distance missed by first-order steering. [The tests](test_wave.py) compare the resulting phasors with direct element-to-element Euclidean norms.

At a transmitter, $u^\top\Delta=-u^\top q_X$ when the receiver is fixed. For a displaced receiver and fixed source, $u^\top\Delta=+u^\top q_Y$. If each aperture uses **its own outward look direction** toward the other end, the receiver looks along $-u$. Thus both local steering factors have the form $e^{-ik q^\top u_{\rm look}}$. In the separable LEO-to-RIS matrix, the scalar belongs to the transmit column and the receive row holds the second factor without an extra conjugation.

The first LEO element is the specified orbital point. Its rectangular pitch is 0.25 m. Its local normal is the inward radial direction and its first transverse axis is the projected global $x$ axis. The RIS normal points at its user. Its first axis is projected global $z$, with second axis equal to the cross product of the normal and the first. Subsurface pitch is 1 m. The last column index varies fastest. The RIS grid has five rows and $M/5$ columns.

| Profile | GEO scalar sign in the column | RIS element displacement | Terminal phase |
| --- | --- | --- | --- |
| signed, previous state bank | negative | $-q$ | plane |
| scalar | positive | $-q$ | plane |
| plane, analytical control | positive | $q$ | plane |
| sphere, primary | positive | $q$ | spherical |
| center | positive | $q-\bar q$ | spherical |

Here $q=i e_1+j e_2$ m, with zero-based indices, and $\bar q$ is the average over that grid. Reversing the two axes can be an indexing convention. With a centered array it merely permutes the elements in reverse order and the commands must be permuted too. With a **fixed first corner**, it changes the centroid as well. The sign of the previous RIS factor by itself is therefore insufficient evidence of a physical error. The scalar control interprets that factor as a reversed grid.

The main convention associates the declared RIS position with element zero, in line with the original phase reference. The centered case interprets exactly that coordinate as the centroid. These are two plausible reconstructions under incomplete placement metadata. Neither is a measured installation.

## A curved terminal wave and a command transformation

The RIS normal is aligned to this user's reference ray. The first-order terminal phase is constant over the panel. The exact distances and correction angles are

$$
d_p=\lVert U-(R+q_p)\rVert=\sqrt{D_{RU}^2+\lVert q_p\rVert^2},
\qquad \alpha_p=k(d_p-D_{RU}).
$$

The phase increment can span many cycles. For a plane-wave command $\phi_p$, apply $\phi'_p=\phi_p e^{-i\alpha_p}$ on the spherical model. Then $e^{ikd_p}\phi'_p=e^{ikD_{RU}}\phi_p$. This preserves the specular sum for **every** incident source, including the GEO. Each terminal has its own independently commanded panel. The diffuse terminal field is independent and circular, so diagonal rotations preserve its distribution. The second and fourth moments and all power constraints are invariant under the same command map. This is a bijection on the continuous unit torus. It does not imply that a particular uncalibrated command will work on both models.

The `sphere` solver optimizes the actual spherical channel. Its three starts are expressed in plane coordinates, then rotated. The analytical `plane` control maps each resulting solution back. A second check transports earlier commands forward. Both directions are tested numerically on all states. No fresh plane optimum is inferred from a command held unchanged. The invariance can fail with quantization, multiuser panel sharing, nonuniform attenuation or more general spatial correlations.

## Remaining approximations

The main solve keeps the far-field separable LEO and GEO links. The terminal link uses spherical phase. To test the approximation, [the dense replay](wave_paths.py) also applies the exact remainder to every LEO-to-user, LEO-to-protected-terminal, LEO-to-RIS and GEO-to-RIS element path. The LEO-to-RIS matrix $B$ is then generally nonseparable. This replay keeps the same reference gains. It does not reoptimize for the curved orbital rays.

For clarity, condition on the random terminal field. Let $\mu$ be the mean effective channel, $w_r$ its specular reflected part, $C=v_r B B^H$ the extra covariance from its terminal variance $v_r$, $f$ the average conditional white variance and $v_A$ the incident diffuse variance. Write $N$ for the transmit dimension and $r$ for the mean terminal field. The second moment is $Q=\mu\mu^H+C+fI$. For fast matching, put $q=\lVert\mu\rVert^2+\operatorname{tr} C$. The needed fourth moment is

$$
\begin{aligned}
E\lVert h\rVert^4
={}&q^2+\lVert C\rVert_F^2+2\mu^H C\mu\\
&+2(N+1)\big[q f + v_A v_r(\operatorname{tr}C + 2\operatorname{Re}(\mu^H w_r))\big]\\
&+N(N+1)\big[f^2+v_A^2 v_r(M v_r+2\lVert r\rVert^2)\big].
\end{aligned}
$$

The mixed term retains the dependence induced by the shared terminal field. At zero remainder the dense evaluator must match the original factored moment calculation. For AP and statistical matching the held design consists of the actual deterministic beam vectors. Fast matching keeps its saved nonnegative power coefficients and adapts the beam to the observed channel as usual.

For a held policy with maximum satellite-power fraction $a$ and protected-terminal fraction $b$, the feasible replay multiplies **every** transmit power by $\eta=1/\max(1,a,b)$. If $S$ is desired power, $I$ transmit-dependent interference and $Z$ additive noise plus GEO interference, the new ratio is $S/(I+Z/\eta)$. Raw scores and resource fractions remain available. Reduction is a conservative feasible construction. Fixed-phase bounds from the primary model are not applied to changed models.

The retained terminal reference power gain is $0.02^2\times10$. It is an empirical model parameter. No inverse-distance amplitude variation, element pattern or incidence-dependent efficiency is imposed across the panel. The inverse-range variation and minimum incident direction cosine in [paths.csv](paths.csv) help gauge that limitation. The array pitches correspond to 10 and 40 wavelengths. The calculation cannot establish realizable sidelobes, hardware efficiency or field performance.

## What can be recovered by updating only the transmitter?

Two different tests address this question. [Command transfer](wave_transfer.py) evaluates the earlier element-indexed commands under the primary geometry. The first policy holds the deterministic transmit vectors or fast coefficients. The second retains the same RIS command and solves the AP beam or MR power problem again on the new channel. The third uses the primary solution from the independent phase search. Each is normalized by the same method's direct-link result.

[Orbital reallocation](orbit_power.py) starts from the primary phases and changes the long orbital paths to exact element distances. Each deterministic stream keeps its original unit direction $v$. The AP directions follow from the nominal prices even for streams with zero power. Statistical matching keeps the nominal mean direction. A fast stream remains matched to its realized channel with a reoptimized slow coefficient. Normalize each stream's transmit covariance to unit expected power,

$$
C_i=v_i v_i^H \quad\text{or}\quad C_i=Q_i/\operatorname{tr}Q_i.
$$

For receiver $u$, stream $i$ contributes $\operatorname{tr}(Q_u C_i)$ per watt when the stream and channel are independent. For the same user's fast stream use $E\lVert h_i\rVert^4/\operatorname{tr}Q_i$ instead. Its desired power per watt is $\operatorname{tr}Q_i$. A deterministic stream's desired power is $|\mu_i^H v_i|^2$. The protected receiver sees $\operatorname{tr}(\Psi C_i)$ per watt with $\Psi$ evaluated on the exact protected path.

These linear coefficients define a new max-min power problem. The [stored watts and prices](orbit-weights.csv) reconstruct the [new allocations](orbit.csv). The first index on each watts column is the satellite and the second is the user. Empty positions represent absent satellites. The first resource price is for protection and the remainder are satellite-power prices. The dual interval applies to these fixed directions and phases. No joint exact-distance optimum is claimed.

## Verifying a narrow power interval

[The power solver](../power.py) stores a feasible lower bound $L$ and a dual upper bound $U$ for each fixed set of phases. A small optimizer residual is insufficient to establish a tight interval. To reduce occasional gaps, [the additional price check](wave_prices.py) uses a feasibility problem at a specified target. It runs only on a final power step outside the usual interval tolerance. It preserves the original score, upper bound, gap, stop information and trial selection.

For one candidate stream, let $s$ be its vector of desired powers and $a$ its vector of total received powers, each normalized by the corresponding additive noise plus GEO term. Let $c$ collect the fractions of the GT and satellite budgets. Write $t$ and $\rho$ for the nonnegative user and budget prices, each summing to one. At target SINR $v$ define $\xi=v/(1+v)$. The condition

$$
(s-\xi a)^\top t - \xi c^\top \rho \leq 0
$$

is linear in the prices for a fixed beam. If it holds for every admissible beam, the dual upper bound is at most $v$. For MR the stream statistics are fixed, so all inequalities are available together. For AP, separate a violating direction using the maximizing beam of each stream at the current prices, add the associated linear inequalities and solve for new prices. The linear program maximizes the smallest slack after scaling each row by its original positive denominator. It need not hit the target to improve the bound.

The target is $L+10^{-8}\max(1,L)$. The AP loop permits at most 32 rounds, checking the actual maximum over all directions again each time and recomputing feasible powers. MR retains the original powers. The correction requires a smaller measured gap and may lose at most $10^{-9}\max(1,L)$ of the original value to rounding. The final certificate still uses $(U-L)/\max(1,U)\leq 2\times10^{-7}$ with a $10^{-9}$ allowance for reversed roundoff. The bank reports angle-stop misses separately from these final power checks.

## Reference height and visibility

The 6,378 km radius specifies the nominal ground **phase centers**. Treating that same sphere as opaque terrain could put some elements of the positive-index panel below the surface. The model does not specify a mounting height. To make the clearance requirement explicit, the path audit computes the closest point on every direct, incident, reflected and protection segment. For endpoints $a,b$, the closest point to Earth's center is

$$
a+t(b-a),\qquad t=\operatorname{clip}_{[0,1]}
\left(\frac{-a^\top(b-a)}{\lVert b-a\rVert^2}\right).
$$

The three clearance columns give the largest deficit below the nominal radius for each layout. Thus one possible smooth-terrain interpretation puts the common phase-center radius 10 m above an opaque sphere. That check leaves the coordinates and carrier phases untouched. It demonstrates clearance in an idealized scene. No actual ground height or terrain map was available.

## 中文要点

- 接收式为 $h^H w$，物理场取 $e^{-ikD}$ 时，信道列中所有直达和串联路径都应使用 $e^{+ikD}$。保存的相位是物理反射系数的共轭。此前有符号方向版本中，GEO 两段与公用末段的标量符号不统一，改变了直达与反射的相对相位。
- 从发射单元和接收单元的真实坐标展开距离后，两端若都以各自朝向另一端的方向余弦表示，局部响应都取负号。原来 RIS 两个入射项的共轭可以解释成反向布阵。以中心为锚点时反向对应单元重排，以角点为锚点时还改变了阵面中心。这里分别列出角点、反向角点、中心三种设定。
- 约 111 m 的末段相位曲率很大。单用户独占一块连续可调 RIS，且保持原增益和独立圆对称散射假设时，可以对每个单元补偿相位。补偿同时作用于所有入射场，因此可行域和目标一一对应。原样照搬相位时没有这项保证。
- 若固定相位功率步上下界未能收紧，增加线性价格约束复核。匹配波束直接检查全部约束，自适应波束逐轮加入当前价格下最不利的方向。修正保留原有起点选择与收敛记录，重新核算实际上下界。
- 6,378 km 表示地面参考相位中心的地心距离。若直接把这个球面当成不透明地面，部分阵元可能在地下。路径表逐段核算了三种布局所需的净空。让相位参考面高于平滑地面 10 m 是一种可见性解释，坐标和相位计算均保持原值。这项检查没有引入实测安装高度或地形。
- 主优化对卫星长链路保留可分离远场近似。附加复评按每个单元的实际路径构造完整矩阵，固定确定性波束或双时间尺度功率系数，再对超出功率或保护门限的结果统一缩放。该实验没有重新优化全部球面长链路，也没有把经验增益替换成实测硬件模型。
