# 圆管 Poiseuille 流非轴对称正规模的显式稳定区

## 问题与结果

圆管半径和中心速度均为一，基流 $V(r)e_z=(1-r^2)e_z$，黏度 $1/R$，壁面无滑移。考察时间增长率 $s$、实轴向波数 $k$、整数角波数 $n$ 的正规模 $e^{st+ikz+in\theta}$。记 $m=|n|\ge 1,\ a=|k|R$。

**定理。** 令 $d=\max(19,m^2)$。满足以下任一条件时，所有此模态的特征值均有 $\Re s<-k^2/R$。

$$
 R<d,\qquad a\le \frac{69d}{190},\qquad
 a\le \frac{m^3}{20}.
$$

第二项还可以替换为一对同时满足的条件

$$
 2(a/d)(1+a/d)<m,\qquad 5a/(2d)<m. \tag{1}
$$

特别地，$m=1$ 时允许 $a\le6.9$。证明只用截面能量估计和保散度的试函数。

## 弱形式

假设存在 $\Re s\ge-k^2/R$ 的非零特征模。将其速度分为水平截面二分量 $h=(h_r,h_\theta)$ 和轴向标量 $w$，设 $u=(h,w)$。下文使用单位圆盘上的 $L^2$ 范数，横向导数 $\nabla$ 对向量按 Cartesian 分量求导。记

$$
 \beta=k^2+R\Re s,\quad \gamma=R(\Im s+kV),\quad
 D(f)=\|\nabla f\|^2+\beta\|f\|^2,\quad X^2=D(h),\quad Y^2=D(w).
$$

记 $B(f,g)=\int\nabla f:\overline{\nabla g}+(\beta+i\gamma)f\cdot\bar g$，积分涵盖两项。任取零边界试函数 $v$ 满足 $\operatorname{div}_\perp v_h+ikv_z=0$，线性化方程给出

$$
 B(u,v)=2R\int r h_r\bar v_z. \tag{2}
$$

定义 $Lw=r w e_\theta$。因 $\operatorname{div}_\perp Lw=inw$，$h+(k/n)Lw$ 具有零截面散度。分部积分得 $\|\nabla Lw\|^2=\int r^2|\nabla w|^2$，从而 $D(Lw)\le Y^2$。由 (2) 的纯水平测试

$$
 B(h,h)=-(k/n) B(h,Lw). \tag{3}
$$

## 截面不等式

有 $D(f)\ge m^2\|f\|^2$，这里 $f=h,w$。事实上 $h$ 的两圆偏振分量 $(h_x\pm i h_y)/\sqrt2$ 角阶为 $m-1,m+1$（顺序可换）。对角阶 $\ell\ge m-1$ 的径向振幅 $b$，展开 $\int_0^1|b'-\ell b/r+mr b|^2 r\,dr\ge0$，得横向梯度能量至少为 $(2m(\ell+1)-m^2)\int|b|^2r\,dr$。

还需要以下两式

$$
 \int r |h_j|\,|w|\le XY/d,\qquad j=r,\theta . \tag{4}
$$

$d=m^2$ 的估计直接成立。要得到常数 19，先证明角阶 0 和 2 的标量梯度能量与质量之比分别至少为 $23/4,26$。对两对 $(\ell,\lambda)$，正函数

$$
 f(r)=r^\ell\sum_{j=0}^\infty
 \frac{\ell!(-\lambda r^2/4)^j}{j!(\ell+j)!}
$$

在 $0<r\le1$ 上严格为正。截到 $j=7$ 后余和由交错级数判别非负，七次多项式在变量 $r^2$ 上的 Bernstein 系数全部为正，见 verify.py。逐项微分给出 $-(rf')'+\ell^2 f/r=\lambda rf$，因此梯度能量减去 $\lambda$ 倍质量等于 $\int f^2 |(b/f)'|^2r\,dr$，先对光滑正则模态积分，再用稠密性。角阶增大时势项增加，故两圆偏振分量适用上述两个下界。由加权 Cauchy 不等式，

$$
 \|h_j\|^2\le (4/23+1/26)X^2/2.
$$

另一方面，令 $t=r^2,\ b(t)=w(r)$ 表示径向振幅，$\|\nabla w\|^2/\|r w\|^2$ 至少为
$4\int_0^1(t|b'|^2+|b|^2/(4t))dt / \int_0^1 t|b|^2 dt$。
设 $g=\sqrt t\, b$，分子括号内的积分即为 $\int|g'|^2$，两端 $g=0$。故比值至少 $4\pi^2>39$。合并得 (4)。

在 (2) 取 $v=u$ 得

$$
 X^2+Y^2\le |B(u,u)|\le S:=2RXY/d.
$$

因此 $X,Y>0,\ R\ge d$。

## 长波条件

设 $\delta=|k|/m$。若 $\gamma$ 变号，$|\gamma|\le a$，由 (3)、(4) 得 $X^2\le\delta XY(1+a/d)$。结合 $Y^2\le S$ 即与 (1) 第一式矛盾。

若 $\gamma$ 不变号，设 $y=\int|\gamma|\,|h|^2/X^2,\ t=\int|\gamma|\,|w|^2/Y^2$。由 (3) 和 Cauchy 不等式，

$$
 X\sqrt{1+y^2}\le\delta Y(1+\sqrt{yt}),\qquad
 Y^2\sqrt{1+t^2}\le |B(u,u)|\le S.
$$

两式合并得

$$
 1\le \frac{2a}{md}
 \frac{1+\sqrt{yt}}{\sqrt{1+y^2}\sqrt{1+t^2}}
 \le \frac{2a}{md}\frac{1+\sqrt{yt}}{1+yt}\le \frac{5a}{2md},
$$
与 (1) 第二式矛盾。

## 大角波数条件

设 $a\le m^3/20$。定义实函数 $\eta=\gamma/\sqrt{m^4+\gamma^2}$ 和加权质量 $P(f)=\int|\gamma|\,|f|^2$。有

$$
 |\eta|\le1,\quad |\gamma|\le\eta\gamma+m^2,\quad
 |\eta'|\le0.1m,\quad |\eta''|\le0.11m^2,\quad
 |\gamma\eta'|\le0.1m^3.
$$

这是由 $|\gamma'|,|\gamma''|\le2a$ 及 $x/\sqrt{1+x^2}$ 的一阶、二阶导数绝对值均不超过一得到的。

为恢复散度约束，定义 $C=(i/n)r\eta'h_r e_\theta$。其截面散度为 $-\eta'h_r$。有

$$
 \|C\|\le0.1\|h\|,\qquad D(C)^{1/2}\le0.51 X .
$$

具体地，径向导数范数至多 $0.1\|\partial_r h\|+0.21m\|h\|$，角导数除以半径后的范数至多 $\sqrt{1+m^2}\,0.1\|h\|\le0.2m\|h\|$。将第一项与质量项用欧氏范数合并，余项用 $m\|h\|\le X$。此外 $|\int\gamma h\cdot\bar C|\le0.1m^2\|h\|^2$，故 $|B(h,C)|\le0.61X^2$。

取 $v=\eta u+(C,0)$，由 (2) 虚部，乘积法则产生的导数项至多 $0.1D(u)$。于是

$$
 P(u)\le S+(1+0.1+0.61)D(u)\le2.71S.
$$

再取水平试函数 $\eta h+C+(k/n)\eta Lw$，轴向分量为零。其散度为零。利用 $D(\eta Lw)^{1/2}\le1.1Y$，由虚部得

$$
 P(h)\le1.71X^2+\delta\left(1.1XY+\sqrt{P(h)P(w)}\right).
$$

同时 (3) 给出 $X^2\le\delta(XY+\sqrt{P(h)P(w)})$。设 $Z=X^2+P(h)$，合并得

$$
 Z\le4\delta\left(XY+\sqrt{P(h)P(w)}\right)
 \le4\delta\sqrt Z\sqrt{Y^2+P(w)}
 \le8\delta\sqrt{ZS}.
$$

因此 $X\le8\delta\sqrt S$。用 $Y\le\sqrt S$ 得 $S\le16aS/(md)\le0.8S$，矛盾。

## 文献对照及边界

- P.-O. Åsén, G. Kreiss, Resolvent bounds for pipe Poiseuille flow, J. Fluid Mech. 568 (2006), 451–471，https://doi.org/10.1017/S0022112006002618 。[学位论文收录全文](https://www.csc.kth.se/utbildning/forskar/avhandlingar/doktor/2007/AsenPerOlov.pdf) 中定理 4.2 的 (4.14c) 为 $a\le m^2/16$。本文在特征值排除意义下扩大了该区域，未给出原文同类的预解算子范数常数。
- Q. Chen, D. Wei, Z. Zhang, Linear stability of pipe Poiseuille flow at high Reynolds number regime, https://arxiv.org/abs/1910.14245 ，定理 1.1 要求轴向周期与黏度满足 $(L_z+1)/R\le c_0<1$。本证明允许任意实轴向波数，包括 $0<a\le1$，这时相应波长 $2\pi R/a$ 超出该定理的周期条件。

脚本 python -I -B verify.py 验证截面多项式和数值常数。其余为解析论证。本结果只覆盖所列区域。未证明任意 $R,k,n$ 的线性稳定，亦未处理非线性转捩。

非轴对称扰动的能量商至少为 81.5，见 [energy.md](energy.md)。轴对称扰动的能量商至少为 150，见 [axisym.md](axisym.md)。全体扰动的能量商至少为 81.5。显式试验场给出 $R_E<81.52$，见 [upper.md](upper.md)，因此 $81.5\le R_E<81.52$。轴上级数余项的归纳上界见 [remainder.md](remainder.md)，它不依赖相邻系数比单调，并且不超过原证书加入的余项。这些阈值是能量方法的结论，不是谱临界雷诺数。它们在本文已经适用的参数范围内弱于上面的谱估计。
