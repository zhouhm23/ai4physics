# 带均匀注入和抽吸的平板剪切流耗散上界

## 问题与结论

以板距和两壁切向速度差为长度、速度单位，令 $R=Re,\ q=\tan\theta$。在水平双周期层 $0<z<1$ 中考虑不可压 Navier–Stokes 方程，黏度 $1/R$，无体力，压力水平周期。下壁和上壁速度分别为 $(1/2,0,-q)$ 和 $(-1/2,0,-q)$。尖括号表示全域平均。对所有时间存在的光滑解，或满足下文扰动能量不等式的有限初能量弱解，定义

$$
 \epsilon=\limsup_{T\to\infty}\frac1{RT}\int_0^T\langle|\nabla u|^2\rangle\,dt.
$$

**定理。** 任意水平周期、$R\ge10000$ 均有

$$
 \epsilon\le \frac{10329}{1000000}+\frac{1253}{200}q^2 .
$$

当 $0\le\theta\le2^\circ$ 时，$q=\tan\theta<34921/1000000$，右端小于 $0.01797$。若只用 $q<0.035$，右端小于 $0.01801$。这是与 Lee、Wen、Doering (2019) 式 (9) 相同的耗散量，其速度单位为黏度除以板距，因而原式多出的两个 $R$ 因子由速度平方抵消。文献式 (14) 中的 Doering、Spiegel、Worthing (2000) 严格界在此范围至少为 $1/(2\sqrt2)$。这是计算机辅助证明，没有证明最优性。

新界的 $q^2$ 系数 $1253/200=6.265$ 大于上一版双指数 Hilbert–Schmidt 界的 $5687/1000=5.687$。两式都是 $q^2$ 的一次函数，交点在 $q=\sqrt{1119/578000}\approx0.04399984$，对应注入角约 $2.519^\circ$。因此新界只在这个交点以内更小。在题目所取的 $0\le\theta\le2^\circ$ 内，新界对每个角都小于 $0.01839$ 版。在 $q=0.044$ 处，新公式已经略大于上一版。对更大的 $q$，应改用上一版或三次层的公式。

上一版双指数背景层的证书仍然保留：同一雷诺数范围有

$$
 \epsilon\le \frac{1431}{125000}+\frac{5687}{1000}q^2 ,
$$

且 $0\le\theta\le2^\circ$ 时右端小于 $0.01839$，按 $q<0.035$ 则小于 $0.01842$。该式的 $q^2$ 系数大于三次背景层的 $9585997/2307200\approx4.1548$，交点在 $q\approx0.06017$，对应约 $3.44^\circ$。因此 $0.01839$ 版只在该交点以内小于三次层的界。三次背景层的证书仍然保留：同一雷诺数范围有

$$
 \epsilon\le \frac{259081}{15244000}+\frac{9585997}{2307200}q^2 ,
$$

且 $0\le\theta\le2^\circ$ 时右端小于 $0.02209$。该式的两个系数都小于二次背景层的对应系数，因此对每个 $q$ 都不比二次层的界差。

二次背景层的证书也仍然保留：同一范围有

$$
 \epsilon\le \frac{69169}{4058700}+\frac{5741027}{1304000}q^2 ,
$$

且 $0\le\theta\le2^\circ$ 时右端小于 $0.02244$。下面先给出该二次层的证明，再给出三次层的改进，然后给出双指数背景层与 Hilbert–Schmidt 估计，最后给出体区极小能量、Schatten-4 范数与新的背景剖面。

## 背景场和能量估计

取 $\delta=83/(2R)$，令 $\phi$ 在下壁层为 $(1-z/\delta)^2/2$，在上壁层为 $-(1-(1-z)/\delta)^2/2$，层外为零。令 $v=u-\phi e_x+qe_z$，则 $v$ 无散、壁面为零。记 $E=\langle|\nabla v|^2\rangle,\ K=\langle|v|^2\rangle/2$。扰动方程乘 $v$ 并分部积分，得到

$$
 K'+E/R\le -\langle\phi' v_1v_3\rangle
 +q\langle\phi'v_1\rangle-R^{-1}\langle\phi'\partial_z v_1\rangle.
$$

光滑解取等号。弱解只要求上式在从零到几乎所有终点的积分意义成立。设 $m$ 为 $v_1$ 的水平平均，$E_*$ 为所有非零水平波数对 $E$ 的贡献。下文证明

$$
 |\langle\phi'v_1v_3\rangle|\le \frac{163}{263R} E_* . \tag{1}
$$

由于 $v_3$ 的水平平均恒为零，且 $E-E_*\ge\int_0^1|m'|^2dz$，将 $263/100$ 倍能量不等式加到实际耗散上，得到

$$
 \frac{\langle|\nabla u|^2\rangle}{R}+\frac{263}{100}K'
 \le \frac1R\int_0^1 \Bigl\{\phi'^2-\frac{163}{100}m'^2
 -\Bigl(\frac{63}{100}\phi'+\frac{263}{100}Rq\phi\Bigr)m'\Bigr\}\,dz .
$$

记 $\lambda=263/100$。配方后利用 $\int\phi'\phi=0,\ \int\phi'^2=2/(3\delta),\ \int\phi^2=\delta/10$，右端至多为

$$
 \frac1R\Biggl\{\frac2{3\delta}\Biggl(1+\frac{(\lambda-2)^2}{4(\lambda-1)}\Biggr)
 +\frac{\lambda^2 R^2 q^2\delta}{40(\lambda-1)}\Biggr\}.
$$

代入 $\delta=83/(2R)$ 即得定理中的两个系数。时间平均后初值项趋零，终值项可舍去。

## 单壁上的点值估计

固定水平波矢，模长 $k>0$。从任一壁向内量距离 $r$。用 $w,b$ 表示法向速度和水平垂直波矢方向的复振幅。沿波矢分量为 $\pm i w'/k$，其中导数对 $r$ 取。于是 $w=w'=b=0$ 在壁面成立。设

$$
 F=w''/k+2w'+kw,\quad B=b'+kb,\qquad
 J(d)=\int_0^d (|F|^2+|B|^2)\,dr .
$$

对 $r\le d$，$w,w'/k,b$ 分别由 $F,F,B$ 在 $[0,r]$ 上与下列核作因果卷积得到

$$
 kh e^{-kh},\quad (1-kh)e^{-kh},\quad e^{-kh}.
$$

令 $x=kr$。第一和第三个核的平方积分分别为

$$
 H=\frac{1-(1+2x+2x^2)e^{-2x}}{4k},\qquad G=\frac{1-e^{-2x}}{2k}.
$$

第二个核的平方积分为 $[1-(1-2x+2x^2)e^{-2x}]/(4k)\le G$，由 $e^{2x}\ge 1+2x$ 即得。记 $U$ 为流向振幅，它是 $\pm i w'/k,b$ 按实方向余弦的线性组合。作为作用于 $(F,B)$ 的泛函，$U,w$ 的范数分别至多 $\sqrt G,\sqrt H$，其表示向量的内积为纯虚数。将输入乘单位复数使 $w$ 实，在实 Hilbert 空间中，$\Re U,\Re w$ 两实泛函正交。因此由 Bessel 不等式

$$
 |\Re(U\overline w)|\le \tfrac12 \sqrt{GH}\,J(d)
 =\tfrac r2 \rho(kr) J(d),\quad
 \rho(x)=\sqrt{\frac{(1-e^{-2x})[1-(1+2x+2x^2)e^{-2x}]}{8x^2}} .
$$

由 $|\phi'|=(1-r/\delta)/\delta$，每侧壁层的积分贡献绝对值至多

$$
 \frac{\delta}{12} A(k\delta)J(d),\qquad
 A(t)=\int_0^1 6s(1-s)\rho(ts)\,ds,\qquad d\ge\delta.
$$

## 两壁合并与波数覆盖

记该波矢的梯度能量为

$$
 E_k=\int_0^1 \big(|w''/k|^2+2|w'|^2+k^2|w|^2+|b'|^2+k^2|b|^2\big)\,dr.
$$

展开平方并分部积分，$J(d)$ 等于上述积分截到 $d$，再加端点项

$$
 2|w'|^2/k+2k|w|^2+2\Re(w'\overline w)+k|b|^2 .
$$

记 $\beta=3912/21829$。若 $k\le74$，两侧各取 $d=1$，故两项合计为 $2E_k$。由核的积分表达式有 $\rho(x)\le x/\sqrt3$，故 $2A(k\delta)\le74\delta/\sqrt3<\beta$。这里 $\delta\le83/20000$，因为 $R\ge10000$。

若 $k>74$，在同一物理截面 $z\in[\delta,1-\delta]$ 分割，两侧分别取 $d=z,1-z$。交叉项因导数反向抵消。对截面位置均匀平均，两项之和至多

$$
 E_k+\frac{\int_0^1(4|w'|^2/k+4k|w|^2+2k|b|^2)\,dz}{1-2\delta}
 \le E_k\left(1+\frac4{k(1-2\delta)}\right).
$$

下节给出 $A(t)<1699/10000$，与括号相乘小于 $\beta$。故两种情况下壁层总贡献均至多 $(\delta/12)\beta E_k=(163/263)E_k/R$。Parseval 求和得到 (1)。估计对每个方向均成立，未假设流向平移不变性。

## 有理数证书

在本目录运行 python -I -B verify.py。仅用标准库。核积分经 $h=rs$ 换元给出

$$
 \rho(x)/x=\left(\int_0^1 e^{-2xs}ds\int_0^1s^2e^{-2xs}ds\right)^{1/2}.
$$

该量递减，且至多 $1/\sqrt3$。因此 $t\le1/2$ 时 $A(t)\le t/(2\sqrt3)$，$t\ge7$ 时由 $\rho(x)\le1/(\sqrt8 x)$ 得 $A(t)\le3/(\sqrt8 t)$。

中间区间按 $t,s$ 步长 $1/1000,1/2000$ 分块。对每块令 $a$ 为乘积 $ts$ 的最小值向下取整至 $1/4000$ 的倍数，$b$ 为其最大值。用 $0.578b$ 和 $b\rho(a)/a$ 中较小者上界整个块，后者仅在 $a>0$ 时使用。用 67 阶 Taylor 多项式从下方估计 $e^{-2a}$，两因子均由此向上估计。平方根按 $10^{-9}$ 单位用整数平方根向上包住。每个小区间的权重 $6s(1-s)$ 精确积分。程序得到中段最大包络 $679285901103309863/4000000000000000000<1699/10000$。最后使用 $\pi<22/7,\ \tan x\le x/(1-x^2/2)$ 在所需角度验证 $q<0.035$，并由 $\sqrt2<99/70$ 核对改进比例。本次复算环境为 Python 3.12.3。

## 三次背景层

取 $\delta=d/R$，$d=111/2$。当 $R\ge10000$ 时 $\delta\le111/20000<1/2$。令 $\phi$ 在下壁层为 $(1-z/\delta)^3/2$，在上壁层为 $-(1-(1-z)/\delta)^3/2$，层外为零。两端壁面条件成立，且在 $z=\delta$ 与 $z=1-\delta$ 处函数值和一阶导数都为零，故 $\phi\in C^1$ 且分片光滑。能量不等式和扰动分解与上文相同。

以 $s=r/\delta$ 表示到最近壁面的归一化距离。直接积分得

$$
 \int_0^1|\phi'|^2\,dz=\frac9{10\delta},\qquad
 \int_0^1\phi^2\,dz=\frac{\delta}{14},\qquad
 \int_0^1\phi'\phi\,dz=0.
$$

最后一式来自下壁的 $-1/8$ 与上壁的 $1/8$ 相消。靠近任一壁面时 $|\phi'|=(3/2)(1-s)^2/\delta$。点值估计和两壁合并只涉及扰动，与背景层形状无关，仍用上文的核。每侧贡献至多为

$$
 \frac{\delta}{12}C(k\delta)J,\qquad
 C(t)=\int_0^1 9s(1-s)^2\rho(ts)\,ds.
$$

这是因为 $(3/2)(1-s)^2\cdot(s/2)$ 对 $s$ 积分后，与 $C(t)$ 的系数比恰好是 $1/12$。

取 $\lambda=509/200$，由 $1-1/\lambda=d\beta/12$ 确定 $\beta$。需要两侧贡献之和至多 $\delta\beta E_k/12$。当 $0\le t\le1/4$ 时，由 $\rho(x)\le x/\sqrt3$ 得 $C(t)\le 3t/(10\sqrt3)$。当 $t\ge9$ 时，由 $\rho(x)\le1/(\sqrt8\,x)$ 得 $C(t)\le3/(\sqrt8\,t)<1256/10000$。在 $1/4\le t\le9$ 上，`verify_cubic.py` 把 $t$ 按步长 $1/500$、$s$ 按步长 $1/800$ 分块。每块用 $\rho(x)/x$ 递减，把 $\rho(ts)$ 上界为 $0.578b$ 与 $b\rho(a)/a$ 中的较小者，其中 $a$ 是该块 $ts$ 下端点向下取到 $1/4000$ 的倍数，$b$ 是上端点；$a=0$ 时只取前一项。$\rho(a)$ 用球算术向上估计，权重 $9s(1-s)^2$ 精确积分。全部块给出 $C(t)<1256/10000$。

波数分界取 $k=91$。当 $k\le91$ 时，$k\delta\le91\cdot111/20000$，程序在覆盖该范围的块上核对 $2C(t)<\beta$；$t\le1/4$ 则用上面的递增上界，并用 $1.732<\sqrt3$。当 $k>91$ 时，上文的两壁合并给出因子 $1+4/(k(1-2\delta))$，它不超过 $k=91$ 且 $\delta$ 取最大值时的同一因子。程序核对

$$
 \frac{1256}{10000}\left(1+\frac4{91(1-2\cdot111/20000)}\right)<\beta.
$$

这两项对 $\delta$ 递增，故只需在最大 $\delta$ 处核对。Parseval 求和后，产生项绝对值至多 $(1-1/\lambda)E_*/R$。

将 $\lambda$ 倍能量不等式加到实际耗散上，对平均流配方。交叉项因 $\int\phi'\phi=0$ 消失，得到

$$
 \epsilon\le
 \frac{9}{10d}
 \left(1+\frac{(\lambda-2)^2}{4(\lambda-1)}\right)
 +
 \frac{\lambda^2 d}{56(\lambda-1)}q^2.
$$

代入 $d$ 与 $\lambda$ 即得定理中的两个系数。与上文相同，$0\le\theta\le2^\circ$ 时 $q<0.035$，右端小于 $0.02209$。

在本目录运行 `python -B verify_cubic.py`。需要 Python 3 与 `python-flint`，请保留断言。原来的 `verify.py` 仍只依赖标准库，并继续核验 $0.02244$ 的结论。本次复算环境为 Python 3.12.3 与 python-flint 0.9.0。

## 双指数背景层与 Hilbert–Schmidt 估计

取

$$
 \kappa_1=\frac72,\quad \kappa_2=40,\quad c_1=\frac3{50},\quad c_2=\frac{47}{50},\quad d=797,\quad \lambda=\frac{223}{100}.
$$

令 $\delta=d/R$。当 $R\ge10000$ 时，$\delta\le797/10000<1/2$。在 $[0,1]$ 上定义

$$
 h(s)=c_1\frac{e^{-\kappa_1 s}-e^{-\kappa_1}}{1-e^{-\kappa_1}}+c_2\frac{e^{-\kappa_2 s}-e^{-\kappa_2}}{1-e^{-\kappa_2}}.
$$

则 $h(0)=1$，$h(1)=0$，且 $p(s)=-h'(s)>0$，$\int_0^1 p=1$。背景场取

$$
 \phi(z)=\begin{cases}
 \tfrac12 h(z/\delta),&0\le z\le\delta,\\
 0,&\delta<z<1-\delta,\\
 -\tfrac12 h((1-z)/\delta),&1-\delta\le z\le1.
 \end{cases}
$$

壁面条件 $\phi(0)=1/2$、$\phi(1)=-1/2$ 成立。$h(1)=0$ 使 $\phi$ 连续。但 $p(1)>0$，故 $\phi'$ 在 $z=\delta$ 与 $z=1-\delta$ 处跳跃。背景场属于 $H^1(0,1)$，并且分片光滑，它在层边界上不是 $C^1$。扰动能量不等式只要求 $\phi\in H^1$：分部积分 $\int\phi' m=-\int\phi m'$ 用到 $m(0)=m(1)=0$ 与 $\phi$ 连续，不需要 $\phi''$。非线性项 $\int\phi' v_1 v_3$ 在 $\phi'\in L^\infty$ 时对 $H^1$ 扰动有意义。

直接积分得

$$
 \int_0^1|\phi'|^2\,dz=\frac{I_1}{\delta},\qquad
 \int_0^1\phi^2\,dz=I_0\delta,\qquad
 \int_0^1\phi'\phi\,dz=0,
$$

其中 $I_1=\frac12\int_0^1 p(s)^2\,ds$，$I_0=\frac12\int_0^1 h(s)^2\,ds$。交叉项为零，因为 $\phi(0)^2=\phi(1)^2$。

沿用前文的能量配方。只要非零水平波数满足

$$
 |\langle\phi' v_1 v_3\rangle|\le\frac{1-1/\lambda}{R}E_*,
$$

就有

$$
 \epsilon\le\frac{\lambda^2}{4(\lambda-1)}\left(\frac{I_1}{d}+I_0 d\, q^2\right).
$$

### 单壁算子

固定水平波矢，模长 $k>0$，方向角为 $\alpha$。从任一壁向内量距离 $r$。沿用前文的 $F$、$B$、$J(\delta)$，以及因果核。流向振幅是 $b$ 与 $w'/k$ 按方向余弦的线性组合。作 $r=\delta s$、$t=k\delta$、$f(v)=\sqrt{\delta}\,F(\delta v)$、$g(u)=\sqrt{\delta}\,B(\delta u)$，则 $\|f\|^2+\|g\|^2=J(\delta)$。定义

$$
 (K_b g)(s)=\int_0^s e^{-t(s-u)}g(u)\,du,
$$

$$
 (K_w f)(s)=\int_0^s t(s-v)e^{-t(s-v)}f(v)\,dv,
$$

$$
 (K_{w'} f)(s)=\int_0^s\bigl(1-t(s-v)\bigr)e^{-t(s-v)}f(v)\,dv.
$$

于是 $b=\sqrt{\delta}\,K_b g$，$w=\sqrt{\delta}\,K_w f$，$w'/k=\sqrt{\delta}\,K_{w'} f$。在壁层内 $-\phi'=p(s)/(2\delta)$。记 $P$ 为乘以 $p$ 的算子，并令

$$
 T_b=K_b^* P K_w,\qquad T_w=K_{w'}^* P K_w,\qquad S_w=\pm\frac i2(T_w-T_w^*).
$$

$T_b$ 与 $T_w$ 的核为实，故 $S_w$ 自伴。流向振幅中 $\pm i\,w'/k$ 的符号随壁面取向改变，$S_w$ 的符号与它一起选取，使单壁产生项等于

$$
 \int_0^\delta(-\phi')\operatorname{Re}(U\overline w)\,dr
 =\frac\delta2\Bigl(\sin\alpha\,\operatorname{Re}\langle g,T_b f\rangle+\cos\alpha\,\langle f,S_w f\rangle\Bigr).
$$

右端是 $L^2(0,1)\oplus L^2(0,1)$ 上自伴算子

$$
 \mathcal M_\alpha=\begin{pmatrix}\cos\alpha\, S_w&\frac12\sin\alpha\, T_b^{T}\\ \frac12\sin\alpha\, T_b&0\end{pmatrix}
$$

的二次型。因此该积分的绝对值至多 $(\delta/2)\|\mathcal M_\alpha\|_{\mathrm{op}}J(\delta)$。

### 两条引理

定义反酉对合 $J(f,g)=(\overline f,-\overline g)$。由核的实性与纯虚性，

$$
 J\mathcal M_\alpha J=-\mathcal M_\alpha.
$$

若 $\mathcal M_\alpha x=\mu x$ 且 $\mu\neq0$，则 $\mathcal M_\alpha(Jx)=-\mu(Jx)$。非零特征值成对出现，故

$$
 2\|\mathcal M_\alpha\|_{\mathrm{op}}^2\le\|\mathcal M_\alpha\|_{HS}^2=\cos^2\alpha\,\|S_w\|_{HS}^2+\frac12\sin^2\alpha\,\|T_b\|_{HS}^2.
$$

第二条引理对任意非负权重成立。记 $\Delta=s_2-s_1\ge0$，以及

$$
 J_m(s)=\int_0^s(th)^m e^{-2th}\,dh.
$$

对 $s_1\le s_2$，因果核的 Gram 核为

$$
 (K_b K_b^*)(s_1,s_2)=e^{-t\Delta}J_0,
$$

$$
 (K_w K_w^*)(s_1,s_2)=e^{-t\Delta}(J_2+t\Delta J_1),
$$

$$
 (K_{w'}K_{w'}^*)(s_1,s_2)=e^{-t\Delta}\bigl[(J_0-2J_1+J_2)-t\Delta(J_0-J_1)\bigr],
$$

$$
 (K_w K_{w'}^*)(s_1,s_2)=e^{-t\Delta}\bigl[(J_1-J_2)-t\Delta J_1\bigr],
$$

$$
 (K_w K_{w'}^*)(s_2,s_1)=e^{-t\Delta}\bigl[(J_1-J_2)+t\Delta(J_0-J_1)\bigr].
$$

代入 Hilbert–Schmidt 积分后，$t\Delta$ 的一次项与二次项相消，得到

$$
 \|T_b\|_{HS}^2-2\|S_w\|_{HS}^2
 =2\iint_{0\le s_1\le s_2\le1}p(s_1)p(s_2)e^{-2t\Delta}\bigl(J_1^2+t\Delta\, J_0 J_1\bigr)\,ds_1\,ds_2\ge0.
$$

两式合起来，对一切方向角都有 $\|\mathcal M_\alpha\|_{\mathrm{op}}\le\frac12\|T_b\|_{HS}$，从而单壁贡献的绝对值至多 $(\delta/4)\|T_b\|_{HS}J(\delta)$。

### 有理上界与两壁合并

$\|T_b\|_{HS}^2$ 的被积函数非负。把 $p$ 延拓到 $[0,\infty)$，并把积分域扩到 $0\le s_1\le s_2<\infty$，得到上界 $F(t)$。对指数权逐项积分，

$$
 F(t)=t^2\sum_{i,j=1}^2 w_i w_j\kappa_i\kappa_j\left[
 \frac{8(2A_{ij}^2+11A_{ij}t+16t^2)}{A_{ij}(A_{ij}+2t)^3(A_{ij}+4t)^3(B_j+2t)}
 +\frac{2(3A_{ij}+8t)}{A_{ij}(A_{ij}+2t)^2(A_{ij}+4t)^2(B_j+2t)^2}
 \right],
$$

其中 $w_i=c_i/(1-e^{-\kappa_i})$，$A_{ij}=\kappa_i+\kappa_j$，$B_j=\kappa_j$。各项在 $t>0$ 时为正。

两壁贡献之和至多 $(\delta/4)\|T_b\|_{HS}\bigl(J_{\mathrm{bot}}(\delta)+J_{\mathrm{top}}(\delta)\bigr)$。前文的两种合并给出

$$
 J_{\mathrm{bot}}(\delta)+J_{\mathrm{top}}(\delta)\le W(t)E_k,
 \qquad
 W(t)=\min\left(2,\ 1+\frac{4\delta_{\max}}{t(1-2\delta_{\max})}\right),
$$

其中 $\delta_{\max}=797/10000$。$W$ 随 $t$ 不增。令 $\gamma=4(1-1/\lambda)/d=492/177731$。若对一切 $t>0$ 有 $F(t)W(t)^2<\gamma^2$，则每个波矢的产生项绝对值至多 $(1-1/\lambda)E_k/R$。Parseval 求和得到所需的非线性估计。

`verify_hs.py` 用 128 位球算术核对这一不等式。$0<t\le1/10$ 时，把 $F$ 的分子放到 $t=1/10$、分母放到 $t=0$，并使用 $W\le2$。$t\ge100$ 时，用 $(A+2t)^3(A+4t)^3(B+2t)\ge1024 t^7$ 与 $(A+2t)^2(A+4t)^2(B+2t)^2\ge256 t^6$，并使用 $W(100)$。中间区间 $[1/10,100]$ 由 2790 个首尾相接的有理区间覆盖；区间包络碰到 $\gamma^2$ 时二分。每个区间上用该区间左端点的 $W$，因为 $W$ 不增。程序同时给出 $I_1$、$I_0$，并核对

$$
 \frac{\lambda^2 I_1}{4(\lambda-1)d}<\frac{1431}{125000},\qquad
 \frac{\lambda^2 I_0 d}{4(\lambda-1)}<\frac{5687}{1000}.
$$

在本目录运行 `python -B verify_hs.py`。需要 Python 3 与 `python-flint`，请保留断言。`review/` 中的脚本用有限元广义特征值做数值对照，需要 NumPy 与 SciPy；它们不代替上述证书。原来的 `verify.py` 与 `verify_cubic.py` 仍然保留。

## 体区极小能量与 Schatten-4 估计

这一版保留上一节的单壁块算子，并改三处：两壁合并改用体区上的精确极小能量，算子范数改用 Schatten-4 估计，背景剖面改为

$$
 p(s)=\frac1Z\Bigl((1+47s)e^{-50s}+\frac9{400}e^{-9s/2}\Bigr),\qquad s\in[0,1],
$$

其中 $Z$ 使 $\int_0^1 p=1$。取 $d=646$，$\lambda=43/20$。当 $R\ge10000$ 时，$\delta=d/R\le646/10000<1/2$。令 $h(s)=\int_s^1 p$，背景场仍在下壁层取 $\frac12 h(z/\delta)$，在上壁层取 $-\frac12 h((1-z)/\delta)$，体区为零。$h(1)=0$ 使背景场连续。$p(1)>0$，故一阶导数在 $z=\delta$ 与 $z=1-\delta$ 处跳跃。背景场属于 $H^1(0,1)$，在层边界上不是 $C^1$。能量不等式仍只要求 $H^1$。记 $I_1=\frac12\int_0^1 p^2$，$I_0=\frac12\int_0^1 h^2$。交叉项 $\int\phi'\phi=0$。能量配方与前文相同，只要非零波矢满足产生项绝对值至多 $(1-1/\lambda)E_k/R$，就有

$$
 \epsilon\le\frac{\lambda^2}{4(\lambda-1)}\left(\frac{I_1}{d}+I_0 d\, q^2\right).
$$

### 体区上的两壁合并

从壁面向内，分部积分给出

$$
 J_{\mathrm{bot}}(\delta)+J_{\mathrm{top}}(\delta)
 =E_{[0,\delta]}+E_{[1-\delta,1]}
 +k\bigl(|b_{\mathrm{bot}}|^2+|b_{\mathrm{top}}|^2\bigr)
 +k\bigl(Q_{\mathrm{bot}}+Q_{\mathrm{top}}\bigr).
$$

体区长度 $L=1-2\delta$。令 $y=k(z-1/2)$，$x=kL$，$a_0=x/2$。在体区上，给定边界值时，$\int(|b_y|^2+|b|^2)\,dy$ 的极小值由 $b_{yy}-b=0$ 达到。奇偶分解后，最坏比值是偶模态，等于 $\coth(a_0)$。因此

$$
 |b(-a_0)|^2+|b(a_0)|^2
 \le\coth(a_0)\int_{-a_0}^{a_0}(|b_y|^2+|b|^2)\,dy.
$$

对 $w$，把体区函数分成满足 $(D_y^2-1)^2 w=0$ 的双调和部分和 $H_0^2$ 余项。能量在这两部分之间正交，故体区能量不小于具有相同边界迹的双调和场的能量。再按奇偶分解。偶、奇基底取

$$
 e_1^{(s)}(y)=e^{-(a_0-y)}+s e^{-(a_0+y)},\qquad
 e_2^{(s)}(y)=(a_0-y)e^{-(a_0-y)}+s(a_0+y)e^{-(a_0+y)},
$$

其中 $s=\pm1$。能量和边界项 $Q$ 在这组基底下都是 $2\times2$ 矩阵。记 $e=e^{-x}$，则

$$
 E_s=\begin{pmatrix}4&-2\\-2&4\end{pmatrix}+\Delta E_s,
$$

而 $E_0$ 的最小特征值是 $2$。对 $x\ge4$，把 $\Delta E_s$ 与 $Q_s-E_s$ 的每个元素取绝对值上界，得到 Frobenius 上界 $\eta_E(x)$ 与 $\eta_Q(x)$。这些上界里出现的 $e$、$xe$、$e^2$、$xe^2$、$x^2e^2$ 在 $x\ge4$ 时都递减，且 $\eta_E(4)<0.32<2$。于是

$$
 \frac{v^T Q_s v}{v^T E_s v}\le 1+\frac{\eta_Q(x)}{2-\eta_E(x)}.
$$

同一范围里，这个 $w$ 的因子大于 $\coth(x/2)$。再与恒成立的 $J_{\mathrm{bot}}+J_{\mathrm{top}}\le2E_k$ 合并，定义

$$
 W(x)=\begin{cases}
 2,&0<x<4,\\
 \min\bigl(2,\ 1+\eta_Q(x)/(2-\eta_E(x))\bigr),&x\ge4.
 \end{cases}
$$

$W$ 单调不增。因为 $x=kL\ge t(1-2\delta_{\max})/\delta_{\max}$，对一切 $R\ge10000$ 都有

$$
 J_{\mathrm{bot}}(\delta)+J_{\mathrm{top}}(\delta)
 \le W\Bigl(t\frac{1-2\delta_{\max}}{\delta_{\max}}\Bigr)E_k.
$$

独立复核时，用 Gauss 求积重算了 $E_s$ 与 $Q_s$，与上述矩阵的最大偏差小于 $10^{-12}$；在抽查的 $x\ge4$ 上，广义特征值不超过 $W(x)$。

### Schatten-4 范数

单壁产生项仍是 $\mathcal M_\alpha$ 的二次型。反酉对合给出非零特征值成对出现，因此

$$
 2\|\mathcal M_\alpha\|_{\mathrm{op}}^4\le\operatorname{tr}(\mathcal M_\alpha^4).
$$

直接展开得到

$$
 \operatorname{tr}(\mathcal M_\alpha^4)
 =\cos^4\alpha\,\operatorname{tr}(S_w^4)
 +\cos^2\alpha\sin^2\alpha\,\operatorname{tr}(S_w^2 T_b^T T_b)
 +\frac18\sin^4\alpha\,\operatorname{tr}\bigl((T_b^T T_b)^2\bigr).
$$

$S_w$ 的非零特征值也成对出现，故 $\operatorname{tr}(S_w^4)\le\frac12\|S_w\|_{HS}^4$。交叉项用 Cauchy–Schwarz，并记 $\|T_b\|_{S_4}^4=\operatorname{tr}((T_b^T T_b)^2)$。于是

$$
 \|\mathcal M_\alpha\|_{\mathrm{op}}^4
 \le\frac14\cos^4\alpha\,\|S_w\|_{HS}^4
 +\frac1{2\sqrt2}\cos^2\alpha\sin^2\alpha\,\|S_w\|_{HS}^2\|T_b\|_{S_4}^2
 +\frac1{16}\sin^4\alpha\,\|T_b\|_{S_4}^4.
$$

令 $\gamma=4(1-1/\lambda)/d$。若同时有

$$
 \|T_b\|_{S_4}W<\gamma,\qquad
 2\sqrt2\,\|S_w\|_{HS}^2 W^2<\gamma^2,
$$

则对一切方向角都有 $2\|\mathcal M_\alpha\|_{\mathrm{op}}W<\gamma$。右端在代入上述两个条件后不超过

$$
 \Bigl(\frac1{32}\cos^4\alpha+\frac18\cos^2\alpha\sin^2\alpha+\frac1{16}\sin^4\alpha\Bigr)\gamma^4
 \le\frac1{16}\gamma^4.
$$

随机矩阵上核对了迹公式、特征值配对，以及这两个条件对 $2\|\mathcal M_\alpha\|_{\mathrm{op}}$ 的控制。

### 有理延拓与证书

把 $p$ 延拓到 $[0,\infty)$。$T_b$ 的核非负，故 $\|T_b\|_{S_4}^4$ 延拓后不减，记该上界为 $G(t)$。$\|S_w\|_{HS}^2$ 的被积核含 $J_0J_2-J_1^2\ge0$，延拓后记为 $H(t)$。小 $t$ 与大 $t$ 仍用 Hilbert–Schmidt 上界 $F(t)W^2<\gamma^2$，它同样对一切方向角成立。

`s4/verify_s4.py` 用 128 位球算术核对全波数。$0<t\le1/4$ 时，$F W^2/\gamma^2\le0.697576$。$t\ge80$ 时，该比值不超过 $0.367572$。中间区间 $[1/4,80]$ 验证了 212 个区间：$\max G W^4/\gamma^4\le0.996600$，四次方根不超过 $0.999149$，峰值在 $t\approx10.90$；$\max 2\sqrt2\, H W^2/\gamma^2\le0.949504$。程序同时给出 $I_1$、$I_0$，并核对 $A<10329/1000000$、$B<1253/200$。

在 `problems/injection-dissipation` 运行 `python -B s4/verify_s4.py`。需要 Python 3 与 `python-flint`，请保留断言。`s4/review/` 中的脚本做公式抽查和有限元对照，需要 NumPy 与 SciPy；它们不代替上述证书。有限元加密后的外推比值约 $0.99703$，证明上界约 $0.99915$，余量很薄。原来的 `verify.py`、`verify_cubic.py` 与 `verify_hs.py` 仍然保留。

## 依据和范围

- C. R. Doering, E. A. Spiegel, R. A. Worthing, Energy dissipation in a shear layer with suction, Physics of Fluids 12 (2000), 1955–1968，式 (5.2)，https://doi.org/10.1063/1.870443 。
- H. Lee, B. Wen, C. R. Doering, Improved upper bounds on the energy dissipation rate for shear flow with injection and suction, Physics of Fluids (2019)，式 (7)–(9)、(14)、(22) 及图 3，https://doi.org/10.1063/1.5109059 。

上述证明严格实现了 2019 年工作的数量级改进，未验证原文离散最优化值、最优背景场或层流稳定性。比较针对正注入角的上述文献严格基准。零角只作公式极限检验。检索未确定全球最优纪录。
