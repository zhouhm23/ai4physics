# 带均匀注入和抽吸的平板剪切流耗散上界

## 问题与结论

以板距和两壁切向速度差为长度、速度单位，令 $R=Re,\ q=\tan\theta$。在水平双周期层 $0<z<1$ 中考虑不可压 Navier–Stokes 方程，黏度 $1/R$，无体力，压力水平周期。下壁和上壁速度分别为 $(1/2,0,-q)$ 和 $(-1/2,0,-q)$。尖括号表示全域平均。对所有时间存在的光滑解，或满足下文扰动能量不等式的有限初能量弱解，定义

$$
 \epsilon=\limsup_{T\to\infty}\frac1{RT}\int_0^T\langle|\nabla u|^2\rangle\,dt.
$$

**定理。** 任意水平周期、$R\ge10000$ 均有

$$
 \epsilon\le \frac{259081}{15244000}+\frac{9585997}{2307200}q^2 .
$$

当 $0\le\theta\le2^\circ$ 时，右端小于 $0.02209$。两个系数都小于下文二次背景层给出的对应系数，因此对每个 $q$ 都不比该式差。这是与 Lee、Wen、Doering (2019) 式 (9) 相同的耗散量，其速度单位为黏度除以板距，因而原式多出的两个 $R$ 因子由速度平方抵消。文献式 (14) 中的 Doering、Spiegel、Worthing (2000) 严格界在此范围至少为 $1/(2\sqrt2)$。这是计算机辅助证明，没有证明最优性。

二次背景层的证书仍然保留：同一范围有

$$
 \epsilon\le \frac{69169}{4058700}+\frac{5741027}{1304000}q^2 ,
$$

且 $0\le\theta\le2^\circ$ 时右端小于 $0.02244$。下面先给出该二次层的证明，再给出三次层的改进。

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

## 依据和范围

- C. R. Doering, E. A. Spiegel, R. A. Worthing, Energy dissipation in a shear layer with suction, Physics of Fluids 12 (2000), 1955–1968，式 (5.2)，https://doi.org/10.1063/1.870443 。
- H. Lee, B. Wen, C. R. Doering, Improved upper bounds on the energy dissipation rate for shear flow with injection and suction, Physics of Fluids (2019)，式 (7)–(9)、(14)、(22) 及图 3，https://doi.org/10.1063/1.5109059 。

上述证明严格实现了 2019 年工作的数量级改进，未验证原文离散最优化值、最优背景场或层流稳定性。比较针对正注入角的上述文献严格基准。零角只作公式极限检验。检索未确定全球最优纪录。
