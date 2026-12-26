# 有限坐标下的单值连续响应

[有限余维方程](wide_finite.md)可以进一步化成连续有限维残差求零。这里证明的是**消去的无限维变量在指定球中唯一**。不要求相位、两种力、第一阶复测试和下游平均测试的五条实标量方程预先成立。没有找到使完整残差为零的坐标，也没有验证有限维 Jacobian 的可逆性。

## 参数和残差

沿用[有限余维构造](wide_finite.md)的全部记号。固定原五个参数（$d,\mu,\lambda,\omega$ 和第一阶实修正系数）在各自的闭区间，按未作最终时间平移的相位书写。再取
$$
 p\in E\ominus(E_s\oplus E_c).
$$
这是一个有限维空间。下述条件给出一块明确的坐标域，其中包含 $p=0$ 的相对邻域。记 $P_h=I-P$，$D_o=\{2X<r<4X\}$。要求
$$
 \begin{gathered}
 \|p\|_2\le10^{-4},\quad\|\nabla p\|_2\le .01,\quad \|p\|_4\le10^{-7},\\
 \|p\|_{2,D_o}+\|\nabla p\|_{2,D_o}+\|p\|_{4,D_o}\le10^{-14},\\
 \|P_h\operatorname{dev}([U,p]+p\otimes p)\|_2\le10^{-9}.
 \end{gathered}
$$
速度改成 $B_{\rm tot}+p$。定义 $G_p=P\mathcal N(B_{\rm tot}+p)-L(A+\mathcal Cq)$，保留 $Lp$ 在 $G_p$ 中。将原 $\operatorname{div}F(u)$ 改为
$$
 \mathcal F_p(u)=\operatorname{div}F(u)+
 P\operatorname{div}\{1_{D_o}[p\otimes e_1-\nu\nabla p+
 [W+Y(u),p]+p\otimes p]\}+1_{D_o}\omega\partial_\theta p .
$$
$D_o$ 外边界处必须留意黏性跳跃。这里 $p$ 在全平面补零，$1_{D_o}\nabla p$ 在 $r>2X$ 上正好是补零场的弱梯度。再取散度时保留接口分布。时间项没有均值。

相应平面方程为 $Lq=-\Pi(\mathcal F_p(v)+\operatorname{div}T_a)$，内域泛函为 $J_p=G_p-\mathcal F_p(v)+L((\mathcal C-I)q)$。同时要求 $La+J_p$ 在 $E_c$ 上为零，物理弱式在 $E_s$ 及全域高频上为零。在[原闭球](wide_finite.md)内，且远处高频二、四范数在 $r>R$ 均不超过 $V=3\cdot10^{-6}$ 时，这些方程有唯一解 $(v,w,a,q)$。

称所有原有限参数和 $p$ 为 $\xi$。对每个允许的 $\xi$，取这个唯一解的全域物理残差。原跨接口恒等式给
$$
 \langle P\mathcal N(B_{\rm tot}+p),\varphi\rangle
 =\langle La+J_p,\mathcal H\varphi\rangle ,
$$
因为 $J_p$ 在 $r>2X$ 上消失。取原有限组泛函在测试空间上的一组极大无关子集，选取使配对矩阵为单位阵的固定光滑紧支撑低频无散测试 $\varphi_i$。得到有限个实数
$$
 \mathcal R_i(\xi)=\langle\mathcal N(B_{\rm tot}+p),\varphi_i\rangle .
$$
线性代数保证所需测试存在，也可以从光滑稠密族中选可逆配对矩阵后作线性组合。$\mathcal R=0$ 等价于此族场的全部无散动量弱式。原五行若需同时满足，可直接追加相应的标量残差。第一谐波仍非零，因为[第一阶矩](wide_joint.md)的模原来大于一，其改变量至多 $10^{-4}\sqrt{3.462}$。因此找到允许域内的零点将给出非稳态周期弱解。这里没有断言所有真解均在这族场中。

## 一致存在性

使用[原两次逼近](wide_far.md)，五个参数固定，省去原标量端面，$p$ 固定。下面和[脚本](wide_graph.py)核验变化量。

* 在内域球面上，$Lp$ 的代价不超过 $.02\cdot.01+.0001+9\cdot.0001\cdot2h$。与 $U-e_1$ 交叉的代价至多 $.00082$，其余速度乘积的增量小于 $2\cdot10^{-9}$。外段 $\mathcal F_p$ 的增量按下文处理。因此原来 $.00932$ 的界仍有充分余量。近壁球面上 $\nabla p$ 与 $\nabla w$ 正交，$\|p\|_{2,S_1}<4\cdot10^{-8}$，故除以薄层球半径后的新增线性代价小于 $5\cdot10^{-8}$。非线性用 $|U|<.034$ 和上述乘积界，原端面仍向外。
* 平面新增应力二范数小于 $10^{-12}$，由 $D_o$ 上的小量条件、$|W|<.004$ 和 $\|Y(u)\|_{4,D_o}<.001$ 得到。其平均第二列转 $5/3$ 范数至多乘 40。新增时间项二范数小于 $10^{-12}$，用[零阶乘子 800](far.md)。连同原 $A,T_a$ 的误差，新增应力预算取 $6\cdot10^{-12}$ 即可。
* 高频新增应力不超过 $10^{-9}+\sqrt2\cdot.00866\cdot10^{-7}<2.3\cdot10^{-9}$，这里 $.00866$ 覆盖 $v,w,\mathcal Cq,A$ 的四范数和。故高频球仍向外。原全应力 $.01$ 界及[逐环证明](wide_annuli.md)中 100 和 $4\cdot10^{-5}$ 的两处界保持（内段额外混合范数至多 $2.3\cdot10^{-9}\sqrt\pi R/4$）。外段递推的常数项改为 $2.31\cdot10^{-9}$，四十步后上界小于 $2.42\cdot10^{-6}$，仍能解除临时限制。

## 两个乘积界

令 $\mathcal E$ 为[原高频能量](wide_high.md)。对实高频 $f$ 有
$$
 \|f\|_4^2\le191\mathcal E(f)^2,\qquad
 \|f\|_{L^2_\theta L^4_x}^2\le16\mathcal E(f)^2 .
$$
先在空间上对 $|g|^2$ 用平面等周不等式。按层集表示，Minkowski、等周不等式和余面积公式给
$\||g|^2\|_2\le\int|\nabla |g|^2|/(2\sqrt\pi)$，因而 $\|g\|_4^2\le\|g\|_2\|\nabla g\|_2/\sqrt\pi$，复向量同样适用。零延拓并对相位积分得到第二界，常数为 $1/(2\sqrt{17\pi\alpha\beta})$。

对正频部分 $b$，按[正频卷积证明](band.md)换入新的空间常数，有 $\|b\|_4^2\le\mathcal E(b)^2/(2\sqrt{\alpha\beta})$。写 $u=|b|^2,y=b\cdot b$，则 $|f|^2=2u+y+\bar y$。$y$ 仅有正频，$\int y^2=0$，而 $u$ 的正频二范数至多为其总二范数的 $1/\sqrt2$。故 $\|f\|_4^4\le(6+4\sqrt2)\|b\|_4^4$。由 $\mathcal E(b)^2=\mathcal E(f)^2/2$ 得第一界。

另对实无散场 $b$，其对称梯度的空间算子范数在时空中的二范数为 $\|\nabla b\|_2/2$，因为对称梯度迹为零，且分部积分使其 Frobenius 范数平方积分等于全梯度的一半。因而以 $f$ 测试 $[b,f]$ 的散度，绝对值至多 $\|\nabla b\|_2\|f\|_4^2/2$，其中 $b$ 输运 $f$ 的配对抵消。旋转测试的附加项另按去迹应力估计。

## 唯一性

假设同一 $\xi$ 有两个解。将它们的差除以下列量的最大值，以 $\delta$ 表示归一化后的差
$$
 \mathcal E(\Delta v),\quad\|\nabla\Delta w\|_2/12,\quad
 \|\nabla\Delta a\|_2/10^4,\quad
 \|\Delta m\|_4,\ \|\Delta m_2\|_2,\ \|\nabla\Delta m\|_2,\quad
 \|\Delta z\|_2,\ \|\Delta z\|_4,\ \|\nabla\Delta z\|_2 .
$$
若解不同，至少一行达到一。二次型的差使用两解的中点和归一化差，中点仍在球内。下文未加 $\delta$ 的因子表示中点。由前文
$$
 \begin{gathered}
 \|\delta v\|_4<14,\quad\|\delta v\|_2<3.5,\quad \|\nabla\delta v\|_2<16,\\
 \|\delta w\|_4<.76,\quad \|\delta A\|_4<1.3\cdot10^{-6},
 \quad\|\delta A\|_2\le9e\,10^4,\quad\|\delta T_a\|_2<3\cdot10^{-8},\\
 \|\mathcal C\delta q\|_4\le7.42 .
 \end{gathered}
$$

### 高频行

设 $\mathcal E(\delta v)=1$，以旋转后的 $\delta v$ 作测试。$U$ 对应的线性部分下界仍为一。$v$ 自乘的差由上节对称梯度估计及旋转附加项控制，代价至多
$$
 (.5+\tau\sqrt2)\,191\cdot.0003/\sqrt\alpha<.735 .
$$
$\mathcal Cq$ 的逐相位空间四范数小于 $.00316$，梯度二范数小于 $.0005$。这是在[截断估计](wide_finite.md)中用 $\sqrt{32}$ 乘振荡项上界得到的。故其与 $\delta v$ 的配对用混合范数，代价至多
$$
 .5\cdot.0005\cdot16+\tau\sqrt2\cdot.00316\cdot4/\sqrt\alpha .
$$
余项均按应力二范数乘 $16.2$。记 $P_0=.00096,\ b=.007,\ c=.00475,\ T=\sqrt{66}\cdot.00121$。由[薄层交叉估计](wide_wall.md)，$w,\delta v$ 贡献至多 $Tb\cdot16$。$\delta w$ 与 $U,w,v$ 合计贡献至多
$$
 12(\sqrt2\cdot.0051 P_0+\sqrt{33}P_0 b+Tc).
$$
这里对两低频薄层场逐时用空间四次界，再将一项的梯度时间最大值以 $\sqrt{33}$ 倍二范数控制。$\mathcal C\delta q$ 只在 $r>R$ 非零，故与 $v,\mathcal Cz$ 的交叉至多 $\sqrt2\cdot7.42(V+3.71O)$，与均值交叉不进高频。所有含 $A,p$ 的剩余项至多
$$
 \sqrt2\big[(10^{-7}+1.3\cdot10^{-10})(14+7.42+.76)
 +1.3\cdot10^{-6}\cdot.00866+4.1\cdot9e\,10^4\big].
$$
脚本合计后小于 $.838$，矛盾。

### 薄层行

设 $\|\nabla\delta w\|_2=12$。以 $\delta w$ 测试，除以 12 后自身黏性为 $.24$。$\delta A$ 的黏性配对由正交消失，$\mathcal Cq$ 在此为零。其余项按下式估计
$$
 \begin{aligned}
 &\sqrt2\cdot.034(P_0\cdot12+2P_0\cdot16)
 +\sqrt{33}P_0 b\cdot12+\sqrt2\cdot.00504\cdot14\\
 &\qquad +T(b\cdot16+c\cdot12)+.0001<.105.
 \end{aligned}
$$
依次为 $U$ 交叉、薄层自乘、高频自乘、薄层与高频交叉，末项覆盖 $\delta A$ 的线性项和全部含 $A,p$ 的乘积，由上一行的界即足够。

### 内域行

设 $\|\nabla\delta a\|_2=10^4$，除以此值后自身黏性为 200。测试归一化到梯度一，二范数至多 $e$。$\delta w$ 的黏性配对为零。$\|\nabla(\mathcal C-I)\delta q\|_2<3$，由盘内 $\|\delta q\|_{2,r<X}<8000$、截断估计 $212\cdot8000/X$ 加原梯度界 2 得到。$\|\mathcal C\delta q\|_{2,D}\le7.42\cdot8000$。所以 $L((\mathcal C-I)\delta q),L\delta w$ 合计代价小于一。$U-e_1$ 与 $\mathcal C\delta q$ 交叉移去测试导数后小于一，其余与 $U-e_1$ 的交叉用 $2\cdot4.1(3.5+12P_0+9e\,10^4)<30$。修正间乘积的差至多 $2\cdot.009(14+.76+7.42+.000002)<1$。$\mathcal F_p(v)$ 的差中，$W$ 与 $\delta q$ 交叉至多 $4\cdot2.6X^{-1/8}$，$W$ 与 $\delta v$ 在低频消失，剩余乘积至多 $2\cdot.006\cdot17$ 加 $W,\delta A$ 的交叉，合计小于三。故该行亦不可能达到最大值。

### 全平面行

采用[逐环证明](wide_annuli.md)中 $w,h_*,t_*,s_*,D_*$ 的远场含义。$\delta v+\delta z$ 在外段二、四范数至多 15。固定 $p$ 的线性项在差中消失。含 $A,p$ 的交叉及 $\delta T_a$ 额外应力二范数至多
$$
 \epsilon=3\cdot10^{-8}+2(M+O+V)\cdot1.3\cdot10^{-6}
 +2\cdot1.31\cdot10^{-10}\cdot16+2s_*\cdot9e\,10^4<4\cdot10^{-8}.
$$
此处 $p$ 仅在 $D_o$ 使用，四范数小于等于 $10^{-14}$。乘积中 $A,\delta A$ 的自交叉也由 $1.31\cdot10^{-10}$ 的余量覆盖。令
$$
 \begin{aligned}
 C&=2w,\quad D=2(s_*+D_*),\\
 Q&=2M+30(V+O)+\epsilon,\quad
 T_*=M+M^{.6}J^{.4}+30(V+O)+40\epsilon,\\
 Y&=2(s_*+M)+2O+30(V+O)+\epsilon.
 \end{aligned}
$$
$Q,T_*$ 分别控制去掉纯尾流交叉后的均值应力二范数、第二列 $5/3$ 范数，后一项用竖直分量二、四范数插值。$Y$ 控制振荡应力。按相同两列乘子，三项平均界及振荡界为
$$
 \sqrt{CD/\sqrt2}+6Q+22(h_*+t_*+T_*),\quad C+Q,\quad
 D+50(s_*+1/\sqrt X+Q),\quad 200Y .
$$
分别小于 $.630,.711,.184,.912$，梯度振荡界取 $50Y$。所有可能达到一的行均已排除，故解唯一。

## 连续性

令有限参数收敛，在原闭球中抽取弱收敛子列。固定有限维空间中的 $p$ 在 $H^1$ 强收敛。与[原极限](wide_far.md)相同，局部时空强二范数收敛保证所有紧支撑测试的二次配对收敛，平面方程按分布取极限。原外段范数约束弱闭，极限仍在同一类内。唯一性将子列结论提升为整个序列的弱连续性和局部强二范数连续性。因此有限个 $\mathcal R_i$ 以及原五个标量残差均连续。这里没有把差分端面界解释为某个离散迭代的收敛率。
