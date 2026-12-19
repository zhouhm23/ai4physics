# 圆柱外域 Hopf 分岔的有限秩谱验证定理

## 目标与范围

取直径与来流速度为单位，$\Omega=\{r>1/2\}$，$\nu=1/R$，$R=Re$。设已有经验证的稳态分支 $U_R$，在闭矩形 $B=[R_-,R_+]\times[\omega_-,\omega_+]$ 上 $\omega_->0$，$U_R$ 对 $R$ 连续可微，取值于 $W^{1,\infty}$。假设无散、无滑移，且 $U_R\to e_x,\ \nabla U_R\to0$ 在无穷远一致成立。这里的 $U_R$ 是物理总速度。

下文将非零频率的核排除和简单特征值横截穿越归结为有限矩阵、局部系数包络及对偶范数残差。只需对不利的有限个方格作有限秩补偿。试函数空间始终是整个外域的空间。没有在人工外边界施加条件。

与 [Galdi 2015，定理 4.1](https://arxiv.org/abs/1506.02945) 对照，稳态算子的条件 (H1) 及相应函数空间正则性须单独验证。本定理针对 (H2)、(H3)。以黏性时间取代对流时间会把特征值乘以 $R$，不改变非零虚轴共振关系或横截性。若来流方向取反，同时反射轴向坐标即可。

## 线性算子与高频截断

取 $V=H^1_{0,\sigma}(\Omega;\mathbb C^2)$，内积对第一变量线性，$V'$ 表示反对偶。设

$$
 \langle A_R(z)v,w\rangle
 =\nu(\nabla v,\nabla w)+z(v,w)
 +((U_R\cdot\nabla)v,w)+(Jv,w),\qquad J=\nabla U_R .
$$

写 $S=(J+J^T)/2,\ W=(J-J^T)/2$，$s=\|S(x)\|_{\rm op},\ w_0=\|W(x)\|_{\rm op}$。若 $A_R(i b)v=0$ 且 $v\ne0$，由实部与虚部有

$$
 \nu\|\nabla v\|_2^2\le\int s|v|^2,\qquad
 b\|v\|_2^2\le\||U_R|v\|_2\|\nabla v\|_2+\int w_0|v|^2.
$$

可用以下任一一致上界 $H$ 排除所有 $k\omega>H$ 的谐波：

$$
 H=\sup_R\left(\|U_R\|_\infty\sqrt{\|s\|_\infty/\nu}
                      +\|w_0\|_\infty\right).
$$

更细的空间联合包络是对任意固定 $\tau>0$ 取

$$
 H_\tau=\sup_{R,x}\left[
 \frac{\tau |U_R(x)|^2}{4\nu}
 +\sqrt{(s(x)/\tau)^2+w_0(x)^2}\right].
$$

事实上，令 $D=(1-i\tau) A_R(i b)$。由于 $S$ 实对称无迹，$W$ 实反对称，$S-i\tau W$ 的特征值为 $\pm\sqrt{s^2+\tau^2 w_0^2}$。对流项实部为零，其旋转后贡献下界为 $-\tau\int |U_R||v||\nabla v|$。配方得 $\Re\langle Dv,v\rangle\ge\tau(b-H_\tau)\|v\|_2^2$。此处的 $H_\tau$ 允许把高剪切低流速的近壁区与低剪切高速区分别估计。给出任一认证上界 $H_*$ 后，仅须检验 $2\le k\le \lfloor H_*/\omega_-\rfloor$ 的共振。

## 有限秩补偿定理

以下固定 $b=k\omega$，包括 $k=1$。对不同 $k$ 可分别选择 $\tau$。取 $0<\varepsilon<1$、$\alpha>0$，定义

$$
 M(x)=\left(\alpha-\tau b+\frac{\tau^2|U_R(x)|^2}{4\varepsilon\nu}\right)I
       -S(x)+i\tau W(x).
$$

假设在互不重叠的有限个正方形 $Q_j$ 以外，$M\preceq0$。这总能通过充分小的正 $\tau$、$\alpha$ 和充分大的覆盖区实现，因为远场只须严格满足
$\alpha-\tau k\omega_-+\tau^2R_+/(4\varepsilon)<0$。例如取 $\tau=2\varepsilon k\omega_-/R_+$ 和 $\alpha=\varepsilon(k\omega_-)^2/(2R_+)$。

在 $Q_j\cap\Omega$ 上给出与参数无关的 Hermitian 上界 $M\preceq P_j$，其中 $P_j\succeq0$。可取一个中心矩阵加认证的算子范数误差乘单位矩阵，再把负特征值置零。允许 $P_j$ 只有秩一或零。设边长为 $h_j$，要求

$$
 \max_j h_j^2\|P_j\|_{\rm op}/\pi^2 \le (1-\varepsilon)/(2R_+)=:\rho .
$$

以零延拓到圆柱内部，定义

$$
 \|v\|_V^2=\rho\|\nabla v\|_2^2+\alpha\|v\|_2^2,\qquad
 (Cv)_j=|Q_j|^{-1/2}P_j^{1/2}\int_{Q_j}v,\qquad
 E=\bigoplus_j {\rm ran}\,P_j .
$$

**结论。** $T=D+C^*C:V\to V'$ 是同构，$\|T^{-1}\|\le1$。此外，$\|C\|\le(\max_j\|P_j\|_{\rm op}/\alpha)^{1/2}$。

**证明。** 对流项用掉 $\varepsilon\nu\|\nabla v\|_2^2$ 后，

$$
 \Re\langle Dv,v\rangle\ge
 (1-\varepsilon)\nu\|\nabla v\|_2^2+\alpha\|v\|_2^2
 -\sum_j\int_{Q_j}v^*P_j v.
$$

方格零均值 Poincaré 常数为 $h_j/\pi$，可直接由余弦级数得到。对 $P_j^{1/2}v$ 作均值正交分解，末项之和至多 $\|Cv\|^2+\rho\|\nabla v\|_2^2$。穿过圆柱的方格仍适用，因为零迹保证零延拓属于 $H^1$。由复 Lax–Milgram 定理即得同构和逆界。$C$ 的范数界由 Cauchy 不等式得到。

## 非共振的矩阵证书

记 $G=T^{-1}$。$D$ 可逆当且仅当 $K=I_E-CGC^*$ 可逆。确实，$Dv=f$ 等价于 $v=Gf+GC^*y,\ Ky=CGf,\ y=Cv$。反之若 $Ky=0$ 且 $y\ne0$，则 $GC^*y$ 是非零核向量。

只需构造任意显式近似列 $Z:E\to V$。若 $\|TZ-C^*\|\le\eta$，则 $\|K-(I_E-CZ)\|\le\|C\|\eta$。对一个数值逆矩阵 $L$ 验证

$$
 \|I_E-L(I_E-CZ)\|+\|L\|\|C\|\eta<1
$$

即严格排除该谐波。这一步不要求近似列满足截断域问题，也不要求格点离散谱逼近真谱。所有范数均取相应 Hilbert 范数。列残差上界的平方和开根可用作 $\eta$。

## 基频、代数单重与横截性

选固定的 $g\in V'$ 和有界线性泛函 $\ell:V\to\mathbb C$。取 $k=1$，设

$$
 \mathcal B=\begin{pmatrix}D&g\\ \ell&0\end{pmatrix},
 \qquad H(y,c)=C^*y-gc,\qquad Fv=(Cv,-\ell v).
$$

这里 $F:V\to E\oplus\mathbb C$，$H:E\oplus\mathbb C\to V'$。定义
$K_b={\rm diag}(I_E,0)-FGH$。给定 $\mathcal B(v,c)=(f,j)$，代入 $y=Cv$，可得

$$
 K_b(y,c)=F G f+(0,j),\qquad v=Gf+GH(y,c).
$$

因此对 $Z$ 认证 $\|TZ-H\|\le\eta$，置 $\widehat K_b={\rm diag}(I_E,0)-FZ$。若

$$
 q=\|I-L\widehat K_b\|+\|L\|\,\|F\|\eta<1,
$$

则 $\mathcal B$ 一致可逆。用直和的欧氏范数，以下上界成立：

$$
 \|\mathcal B^{-1}\|\le M_B
 :=1+(1+\|H\|)\frac{\|L\|}{1-q}(1+\|F\|).
$$

令 $(v,c)=\mathcal B^{-1}(0,1)$。在矩形内求解单个复标量 $c(R,\omega)=0$。若找到零点且

$$
 \det\frac{\partial(\Re c,\Im c)}{\partial(R,\omega)}\ne0,
$$

则 $i\omega$ 是代数单特征值，穿越虚轴的实部导数非零。

**证明。** 固定 $\tau$，在 $z=i\omega$ 附近以 $D=(1-i\tau)A_R(z)$ 代入，同一加边框问题局部对 $z$ 全纯。零点处 $\ell v=1$，任何核向量减去 $v$ 的适当倍数都落入 $\ker\ell$，由加边框可逆性知核为一维。对 $z$ 求导得

$$
 D v_z + g c_z=-(1-i\tau)J_0 v,\qquad \ell v_z=0,\qquad
 \langle J_0 v,w\rangle=(v,w).
$$

若有广义特征向量，则 $Du=-(1-i\tau)J_0v$ 可解，减去 $\ell(u)v$ 可加上归一化条件，迫使 $c_z=0$。但 $c_\omega=i c_z$ 且上述行列式非零。相应特征值分支满足

$$
 \Re z'(R)=-\Re(c_R/c_z)
 =-\frac{\det\partial_{(R,\omega)}(\Re c,\Im c)}{|c_z|^2}\ne0 .
$$

此处弱特征向量也是强特征向量。因 $U_R,\nabla U_R$ 有界，移项后得到有 $L^2$ 右端的 Dirichlet Stokes 方程，光滑外域 Stokes 正则性给出 $H^2$ 速度。非零虚轴特征值的孤立性也可用 Galdi 命题 3.3。

## 零点的有限误差检验

记 $x=(R,\omega)$，$f_0(x)=(\Re c,\Im c)$。取矩形中心 $x_0$、半宽对角矩阵 $P$、实可逆预条件矩阵 $Y$。若

$$
 \sup_{x\in B}\|I-P^{-1}Y f_0'(x)P\|_\infty
 +\|P^{-1}Y f_0(x_0)\|_\infty<1 ,
$$

则归一化坐标下的映射 $x\mapsto x-Y f_0(x)$ 严格压缩并把矩形映入内部，零点存在、唯一，且 Jacobian 可逆。

中心值与导数都可用残差验证。令 $X=(v,c)$，用 $\widehat X,\widehat X_j$ 近似 $X,\partial_j X$，则

$$
 e=M_B\|(0,1)-\mathcal B\widehat X\|,\quad
 \|X-\widehat X\|\le e,\quad
 \|\partial_jX-\widehat X_j\|
 \le M_B(\|\mathcal B\widehat X_j+\mathcal B_j\widehat X\|
 +\|\mathcal B_j\|e).
$$

$\mathcal B_j$ 只有左上块非零。写 $\dot U=\partial_R U_R$，可用

$$
 \|\mathcal B_\omega\|\le\sqrt{1+\tau^2}/\alpha,\qquad
 \|\mathcal B_R\|\le\sqrt{1+\tau^2}
 \left(\frac{1}{R_-^2\rho}
 +\frac{\|\dot U\|_\infty}{\sqrt{\rho\alpha}}
 +\frac{\|\nabla\dot U\|_{\infty,\rm op}}{\alpha}\right).
$$

所有残差向量的 $V'$ 部分若能表示成
$(r,w)+(Q,\nabla w)$，其范数至多
$(\|r\|_2^2/\alpha+\|Q\|_2^2/\rho)^{1/2}$。可加任意使表示合法的压力梯度来减少残差，因为试函数无散。用光滑紧支撑流函数的旋转梯度构造列，使零边界和无散精确成立。若 $g$ 也有紧支撑的 $L^2$ 向量及散度表示，则这些列的残差仅需在有界区域积分。尾流仍通过 $M\preceq0$ 的全域验证进入证明。

## 当前结论

得到的是充分条件及其误差常数。尚无已验证的圆柱稳态分支、(H1) 逆界、具体矩阵残差和穿越矩形，因而尚未证明分岔。即使在临界雷诺数完成局部分岔，仍需证明非稳态分支延拓到 $R=100$ 并控制其周期，才能给出目标 Strouhal 数区间。

## 高频截断计算

运行 python -I -B hopf_cutoff.py INPUT.json。输入结构见脚本首部。每个区域给出总速度模、应变矩阵算子范数及反对称矩阵算子范数的独立上界，全部区域须覆盖整个外域和参数矩形。程序用有理数计算两个高频上界，平方根以整数外包，取较小者后输出仍需检验的最高谐波序号。搜索不依赖最优性，每一个候选旋转参数都给出合法上界。运行 python -I -B hopf_cutoff.py --test 可核对三个算术例子；这些例子不代表物理流场。程序不验证输入包络本身。
