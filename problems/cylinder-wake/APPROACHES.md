# 圆柱无界外域周期涡街的必要条件：时间频谱必为无限集

## 问题与定理

在圆柱外域 $\Omega=\{r>b\}\subset\mathbb R^2$ 考虑无体力不可压 Navier–Stokes 方程

$$
 u_t+(u\cdot\nabla)u+\nabla P=\nu\Delta u,\qquad
 \nabla\cdot u=0,\qquad u|_{r=b}=0,\qquad
 \lim_{r\to\infty}u=U e_x ,
$$
其中 $b,\nu,U>0$，压力为单值函数。取直径定义 $Re=2bU/\nu$。半径和来流速度均为一时，目标 $Re=100$ 对应 $\nu=1/50$，若最小周期为 $T$，则 $St=2/T$。

**定理。** 设解光滑至壁面，并以时间 $T$ 为周期。若速度在时间上仅有有限多个非零 Fourier 系数，则速度稳态。因此任何非稳态周期涡街都必须具有无限多个时间谐波。结论适用于所有正黏度，无需假设尾流对称性或空间截断。

## 流函数与壁面解析性

反设非稳态速度的时间谱包含在 $[-N,N]$ 中，时间基频 $\omega=2\pi/T$。定义
$$
 \psi(r,\theta,t)=\int_b^r u_\theta(\rho,\theta,t)\,d\rho .
$$
由不可压条件与壁面条件，$u_r=-\psi_\theta/r,\ u_\theta=\psi_r$，且 $\psi=\psi_r=0$ 于壁面。取旋度得
$$
 \partial_t\Delta\psi+
 r^{-1}\{\psi_r(\Delta\psi)_\theta-\psi_\theta(\Delta\psi)_r\}
 =\nu\Delta^2\psi. \tag{1}
$$
这里 $\Delta=\partial_r^2+r^{-1}\partial_r+r^{-2}\partial_\theta^2$。

有限时间谱意味着取 (1) 的 $-N,\dots,N$ 次时间系数可得有限个实未知量的解析椭圆系统，复数按实虚部拆开并利用共轭关系。主部为对角双调和算子，非线性至多三阶，壁面条件为函数值和法向一阶导数均为零。边界解析，局部极坐标已经展平边界。对非零切向频率 $\xi$，冻结系数后法向衰减解为 $(A+By)e^{-|\xi|y/b}$，其中 $y=r-b$。两个边界条件强制 $A=B=0$，故满足补条件。由 Morrey 第 6.7 节的内部和边界解析性定理，每个时间系数均在内部以及壁面解析。这里只用有限子系统取得解析性，以下仍将使用 (1) 的全部时间系数，包括超出原谱的方程。

写
$$
 \psi=\sum_{n=-N}^N e^{in\omega t}\sum_{p\ge2} c_{pn}(\theta)y^p .
$$
解析性和连通性保证存在某个 $n>0$ 的非零系数，否则速度稳态。也必有某个随 $\theta$ 变化的系数，否则 $\psi_\theta$ 在壁面邻域恒为零，解析延拓到整个外域，与来流的径向分量 $U\cos\theta$ 矛盾。

## 最高权重的方程

令
$$
 \lambda=\max_{c_{pn}\not\equiv0}\frac n{p+1}>0,\qquad
 d(p,n)=\lambda(p+1)-n.
$$
由于正时间频率仅有限多个，最大值存在。非零系数的 $d$ 均非负。令
$A_p=c_{p,\lambda(p+1)}$，当下标非整数或越界时约定为零。多项式
$F(y,\theta)=\sum_{p=2}^M A_p(\theta)y^p$
只含 $d=0$ 的项，$A_M\not\equiv0$。

将 (1) 中 $y^{j-4}e^{in\omega t}$ 对应的方程编号为 $(j,n)$。四阶径向导数保留 $d$，其他线性项增加至少 $\lambda$。非线性中，径向总导数阶数至多三。两项 $y^p,y^q$ 的三阶部分给 $j=p+q+1$，其 $d$ 恰等于两输入的 $d$ 之和。其余项因少一次径向求导或多乘一项正次幂，均增加至少 $\lambda$。因此取 $d=0$ 得精确多项式恒等式
$$
 b\nu F_{yyyy}=F_y F_{yy\theta}-F_\theta F_{yyy}. \tag{2}
$$
当 $\lambda(j+1)$ 非整数时，(2) 对应两边的系数均自动为零。

## 最高权重只能是二次径向项

比较 (2) 的 $y^{2M-3}$ 项得到 $2M(M-1) A_M A_M'=0$，其中撇号指角导数。故 $A_M$ 为非零常数。

若 $M\ge4$，记 $z=A_{M-1}(\theta)$。断言所有 $A_p$ 都是 $z$ 的常系数多项式。对 $p=M-2,\dots,2$ 依次比较 $y^{M+p-3}$ 项。等式左侧为零。右侧涉及 $A_p$ 的部分为
$$
 M A_M[p(p-1)-(M-1)(M-2)]A_p'.
$$
系数非零。其余项仅含指标大于 $p$ 的两个因子，其中恰有一个角导数。由归纳假设，其和为 $Q(z)z'$，$Q$ 为多项式。取多项式原函数并加积分常数即得断言。即使 $z$ 是复值或常数也不需除以 $z'$。

于是 (2) 右边每个系数都是某个周期函数的角导数，角平均为零。左边的 $y^{M-4}$ 系数为非零常数 $b\nu M(M-1)(M-2)(M-3)A_M$，矛盾。

若 $M=3$，在壁面取原动量方程切向分量，利用无滑移条件得
$$
 b^{-1}P_\theta=\nu(\psi_{rrr}+b^{-1}\psi_{rr})\quad(r=b).
$$
取时间频率 $4\lambda$ 并沿圆周积分。由于 $c_{2,4\lambda}=0$ 且压力单值，得到 $6\int_0^{2\pi}A_3\,d\theta=0$，与 $A_3$ 为非零常数矛盾。因此 $M=2$，即 $F=A_2 y^2$，$A_2$ 为非零常数。

## 排除最先出现的角向变化

在所有随角度变化的系数中选 $d$ 最小的项，若并列选 $p$ 最大的项，记为 $c_{pn}$。这样的选择存在，因为 $\lambda>0$ 且时间频率有界。记最小值为 $D>0$。

考察 (1) 编号为 $(p+3,n+3\lambda)$ 的方程，其 $d=D$。线性项没有角向变化，因保留 $d$ 的项超过所选最大次数，而其余项来自 $d<D$ 的径向系数。非线性各项至少含一个角导数，故输入中至少一项随角度变化，其 $d\ge D$。于是另一项必须满足 $d=0$，且只能取三阶径向主项。唯一可能的配对为 $c_{pn}$ 与 $A_2$。乘以 $b$ 后非线性贡献为
$$
 2 A_2 p(p-1)c_{pn}'(\theta).
$$
该项为非零且角平均为零的函数，不能与常数抵消。矛盾，定理得证。

## 结论边界和依据

该结果排除了有限谐波精确解。它未排除带无限尾项的解，也未给出 $Re=100$ 非稳态轨道存在性或 $St$ 区间。有限谐波数值近似仍可作为严格验证的起点，验证必须控制尾项。

- C. B. Morrey Jr., Multiple Integrals in the Calculus of Variations (1966)，第 6.7 节，特别是定理 6.7.6′，[原文](https://www.math.sci.hokudai.ac.jp/~jimbo/morrey.pdf)。仅依赖有限解析椭圆系统的局部解析性。
- L. Ridgway Scott, The Strouhal Prize (2025)，[问题说明](https://people.cs.uchicago.edu/~ridg/prizes/strouhalprize.pdf)，用于无界域、边界条件及雷诺数约定。
- G. P. Galdi, On Bifurcating Time-Periodic Flow of a Navier-Stokes Liquid past a Cylinder (2015)，[预印本](https://arxiv.org/abs/1506.02945)。该文给出局部分岔的充分条件，本文没有验证其谱假设或从临界点延拓至 $Re=100$。
