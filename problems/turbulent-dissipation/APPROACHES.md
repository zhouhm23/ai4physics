# 三维定常体力驱动湍流的耗散常数上界

## 问题与结果

在三维周期盒内考虑不可压缩 Navier–Stokes 方程。用固定长度 $L$ 和均方根速度 $U$ 无量纲化，$R=UL/\nu$，体力写成 $F\phi(x)$，其中 $F>0$，$\phi$ 为定常光滑无散零均值场，$\|\phi\|_2=1$。积分按体积归一化，尖括号表示体积及统计平均，$\langle|u|^2\rangle=1$。取满足统计平均动量方程和能量不等式的流动，记

$$
\beta=\epsilon L/U^3=R^{-1}\langle|\nabla u|^2\rangle
\le Fa,\qquad a=\langle u\cdot\phi\rangle\in[0,1].
$$

以下结论适用于使上述关系成立的长时间平均，包括平均动量方程的端点项消失的情形。记 $G=\|\nabla\phi\|_{\infty,F}$ 为逐点 Frobenius 范数的上确界，$D=\|\Delta\phi\|_2$。

1. 任意上述体力满足 $\beta\le(\sqrt6-2)G+D/R$。
2. 若 $(\phi\cdot\nabla)\phi$ 是梯度场，则 $\beta\le(2\sqrt2/9)G+D/R$。
3. 对下文定义的任意 ABC 体力，取 $L=1/k_f$，其中 $k_f$ 是物理角波数，则
   $$
   \boxed{\beta<0.30970+1.008/R.}
   $$
   取波长 $L_f=2\pi/k_f$ 时，同一结论为 $\beta_f<0.30970(2\pi)+1.008(2\pi)^2/R_f$。与原先的 $0.31193+1.002/R$ 相比，新界在 $R>2.691$ 时更小。进一步的界 $\beta<0.30705+1.017/R$ 见 [improved.md](improved.md)；它在 $R\ge3.4$ 时小于本界，在 $R\ge3.1$ 时小于 $0.31193+1.002/R$。

这些都是输入功率 $Fa$ 的上界。前两项取较小值时无需增加黏性项。第三项与第二项比较，极限系数由 $2\sqrt2/9\approx0.314270$ 进一步降低，黏性项略大。这里的 $L$ 为指定的外部尺度，不等同于速度场的积分尺度。

## 任意体力的投影估计

对任意定常无散测试场 $\psi$ 满足 $\langle\phi\cdot\psi\rangle=1$，由平均动量方程得

$$
F=-\langle u\cdot(u\cdot\nabla)\psi\rangle-R^{-1}\langle u\cdot\Delta\psi\rangle .
$$

先取 $\psi=\phi$。因 $\langle\phi\cdot(u\cdot\nabla)\phi\rangle=0$，对任意实数 $b$ 可在非线性项的第一个因子中使用 $w=u-b\phi$。由于 $\nabla\phi$ 无迹，张量 $w\otimes u$ 只需保留无迹部分。逐点取 Frobenius 范数，平均后应用 Cauchy–Schwarz 不等式，得到

$$
\begin{aligned}
|\langle w\cdot(u\cdot\nabla)\phi\rangle|
&\le G\left\langle\sqrt{|u|^2|w|^2-(u\cdot w)^2/3}\right\rangle\\
&\le G\sqrt{\langle|u||w|\rangle^2-\langle u\cdot w\rangle^2/3}\\
&\le G\sqrt{1-2ab+b^2-(1-ab)^2/3}.
\end{aligned}
$$

第二行将根号内拆成 $|u||w|\pm(u\cdot w)/\sqrt3$ 两个非负因子的积。取 $b=2a/(3-a^2)$，乘以 $a$，非线性系数为 $\sqrt{2a^2(1-a^2)/(3-a^2)}$。其最大值在 $a^2=3-\sqrt6$ 处取得，等于 $\sqrt6-2$。这证明第一项。

若 $(\phi\cdot\nabla)\phi$ 是梯度场，写 $u=a\phi+v$，则非线性项仅剩 $\langle v\cdot(v\cdot\nabla)\phi\rangle$，其绝对值至多为 $\sqrt{2/3}\,G(1-a^2)$。利用 $\max_{0\le a\le1}a(1-a^2)=2/(3\sqrt3)$ 即得第二项。

## ABC 驱动的三次谐波估计

### 场与归一化

取 $L=1/k_f$，盒长均为 $2\pi$ 的正整数倍。以 $(i,j,l)$ 表示 $(1,2,3)$ 的三个循环排列，记 $e_i$ 为坐标方向，实数 $A_i$ 满足 $\sum_i A_i^2=1$。令

$$
\phi=\sum_i A_i(e_j\cos x_i+e_l\sin x_i),\qquad
H=\tfrac13\sum_i A_i(-e_j\cos3x_i+e_l\sin3x_i).
$$

这包括任意相移后的坐标平移，镜像反射也保持结论。两场均无散，$\nabla\times\phi=-\phi$，故 $(\phi\cdot\nabla)\phi=\nabla|\phi|^2/2$。直接得到 $G=D=1$，$\|\phi\|_2=1,\ \|H\|_2=1/3$。取 $\eta=1/25$，$b=24/25$，$\psi=\phi+\eta H$。不同谐波正交，故 $\langle\phi\cdot\psi\rangle=1$ 且 $\|\Delta\psi\|_2=\sqrt{1+9/625}<1.008$。

### 逐点二次型

下面证明所有单位向量 $n$ 都满足

$$
|n\cdot(n\cdot\nabla)\psi|\le b\sqrt{2/3}.
$$

在第 $i$ 个坐标导数中，令 $\theta=x_i+\pi/2$。去掉 $A_i$ 后，在 $(e_j,e_l)$ 平面内该导数为

$$
v+\eta(\cos3\theta,-\sin3\theta)=b v+2\eta\cos2\theta\,\widetilde v,
\quad v=(\cos\theta,\sin\theta),\quad\widetilde v=(\cos\theta,-\sin\theta).
$$

设平面单位向量 $d=(\cos\alpha,\sin\alpha)$，并记 $\delta=\theta-\alpha$。该导数与 $d$ 的内积为 $b\cos\delta+2\eta\cos2\theta\cos(\theta+\alpha)$。由积化和差，

$$
F=\cos\delta+\eta\cos(4\alpha+3\delta)
=b-2\sin^2(\delta/2)+2\eta\cos^2(2\alpha+3\delta/2).
$$

$\delta$ 增加 $\pi$ 时 $F$ 变号。令 $c=|\cos2\alpha|$，$u=|\sin(\delta/2)|$。由 $|\sin3t|\le3|\sin t|$，

$$
|\cos(2\alpha+3\delta/2)|\le c+|\sin(3\delta/2)|\le c+3u.
$$

因此 $F\le b-2u^2+2\eta(c+3u)^2$。取 $\eta=1/25$，恒等式

$$
\tfrac{25}{8}c^2+50u^2-2(c+3u)^2=\tfrac98\bigl(c-\tfrac{16}{3}u\bigr)^2\ge0
$$

给出 $2\eta(c+3u)^2\le c^2/8+2u^2$，故 $F\le b+c^2/8$。上界 $b+c^2/8$ 与 $\delta$ 无关，同一估计也控制 $-F$，从而

$$
|F|\le b+\tfrac18 c^2.
$$

置 $p_i=n_i^2,\ V=\sum_i(p_i-1/3)^2,\ C=1/8$。取 $d=(n_j,n_l)/\sqrt{1-p_i}$，则 $c=|p_j-p_l|/(1-p_i)\le1$，因而 $c^4\le c^2$。再对系数 $A_i$ 用 Cauchy–Schwarz，得到

$$
|n\cdot(n\cdot\nabla)\psi|^2
\le b^2(2/3-V)+(2bC+C^2)S,
\qquad
S=\sum_i\frac{p_i(p_j-p_l)^2}{1-p_i}.
$$

若 $p_i=1$，相应项取零。对非负 $x,y,z$ 且 $x+y+z=1$，有

$$
3V-S=\sum_{\mathrm{cyc}}\frac{(y+z-x)(y-z)^2}{y+z}.
$$

当分母均非零时，乘以 $(y+z)(z+x)(x+y)$ 后，分子等于

$$
2\bigl[xy(x+y)(x-y)^2+yz(y+z)(y-z)^2+zx(z+x)(z-x)^2\bigr]\ge0.
$$

若某个分母为零，例如 $y=z=0$、$x=1$，则 $S=0$。故 $S\le3V$。又

$$
b^2-3(2bC+C^2)=\frac{154725}{1000000}>0,
$$

因此 $|n\cdot(n\cdot\nabla)\psi|\le b\sqrt{2/3}$。

### 非线性混合项

仍写 $u=a\phi+v$。纯 $\phi$ 项对任何无散 $\psi$ 都为零，涉及 $\nabla\phi$ 的混合项也为零。涉及 $\nabla H$ 的两个混合项合并并分部积分，等于

$$
a\eta\langle v\cdot[(\phi\cdot\nabla)H-(\nabla\phi)^T H]\rangle,
\qquad (\nabla\phi)_{ij}=\partial_j\phi_i .
$$

令 $Q_i=\partial_i\phi\cdot H$，从中删去仅由轴 $i$ 上的谐波相乘产生的 $A_i^2\sin(4x_i)/3$，所得向量记作 $Q^\circ$。删去部分是周期梯度，故与 $v$ 的内积积分为零。由频率正交性，

$$
\|(\phi\cdot\nabla)H\|_2^2=\tfrac12\sum_i A_i^2(1-A_i^2)\le1/3,
\qquad
\|Q^\circ\|_2^2=\tfrac1{36}\sum_i A_i^2(1-A_i^2)\le1/54 .
$$

第一式中，$\phi_i\partial_iH$ 的每个频率在轴 $i$ 上的绝对分量为 3，在另一轴上为 1，不同 $i$ 的支撑不交。第二式中，$\partial_i\phi$ 与轴 $j\ne i$ 的三倍频场只有一个共同分量，平方平均为 $A_i^2A_j^2/36$。最后利用 $\sum A_i^4\ge1/3$。

### 标量最大化

令 $M=b\sqrt{2/3}$，$T=\eta(1/\sqrt3+1/\sqrt{54})$。代入动量方程得

$$
Fa\le M a(1-a^2)+T a^2\sqrt{1-a^2}+1.008/R .
$$

令 $a_0=1/\sqrt3$。第一项相对其最大值的损失为 $M(a+2a_0)(a-a_0)^2$。函数 $a^2\sqrt{1-a^2}$ 在 $[0,a_0]$ 上递增，且在 $(0,1)$ 上导数不超过 $2a\sqrt{1-a^2}\le1$。因此前两项之和至多为

$$
b\frac{2\sqrt2}{9} + T\frac{\sqrt{2/3}}{3}+\frac{T^2}{8Ma_0}<0.30970.
$$

这完成证明。与 $0.31193+1.002/R$ 相比，两界之差为 $0.00223-0.006/R$，故 $R>2.691$ 时新界更小。运行 python -I -B verify.py 可复核代数估计中的有理数比较。程序不承担函数空间推导的验证。

## 文献基准与边界

Doering 与 Foias，Energy dissipation in body-forced turbulence（2002，https://doi.org/10.1017/S0022112002001386 ）给出了依赖驱动力形状的耗散上界。Linkmann，Effects of helicity on dissipation in homogeneous box turbulence（2018，https://arxiv.org/abs/1808.09946 ）式 (2.7)–(2.8) 的未平滑测试场对应 $G+D/R$，式 (4.6) 明确使用 Frobenius 范数。本文第一项在相同归一化下把该显式系数由 1 降至 $\sqrt6-2$，不声称逐一优于所有可能的平滑测试场。

对于全螺旋 ABC 体力，Linkmann 式 (4.8)–(4.9) 以驱动力波长计的高雷诺数上界为 $2\pi$，黏性项系数为 $(2\pi)^2$。本文第三项在相同长度下将高雷诺数系数降至 $0.30970(2\pi)$ 以下。此比较针对所列显式界。特殊的单向剪切流还有额外结构，本文不声称在每个退化情形都最优。未确立全球优先权，也未证明不依赖体力形状和长度定义的统一常数。
