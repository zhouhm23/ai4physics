# 滑移壁 Kolmogorov 流的有限雷诺数耗散上界

## 命题

考虑三维不可压缩 Navier–Stokes 流动。以板间距和均方根速率为单位，记 $R=U_{\rm rms}\ell/\nu$，$s=R^{-1}$。水平方向 $x,z$ 取任意周期，$0<y<1$。两壁上 $v=\partial_y u=\partial_y w=0$。体力为 $F\phi(y)e_x$，其中 $F>0$，$\phi=\sqrt2\cos\pi y$。压力水平周期，无额外平均压降。

记 $\langle\cdot\rangle$ 为体积及统计平均，$\langle|\boldsymbol u|^2\rangle=1$。假设平均动量方程成立且满足能量不等式

$$
\beta=\epsilon\ell/U_{\rm rms}^3=s\langle|\nabla\boldsymbol u|^2\rangle
\le F a,\qquad a=\langle\phi u\rangle .
$$

这包括满足上述条件的统计稳态解和具有相应平均及消失端点项的长时间平均。定义 $B=\pi^2/\sqrt{216}$。下文证明

$$
\boxed{\quad \beta<B+0.25/R\quad(R\ge1000),\qquad
\beta<B-0.10/R\quad(R\ge10^5).\quad}
$$

同一估计也适用于输入功率 $Fa$。下表还给出中间区间和更高雷诺数的加强结果。第二式严格降低了有限 $R$ 的上界，对 $\limsup_{R\to\infty}\beta$ 仍只给出 $B$。

## 全三维应力估计

设 $\lambda>0$，有界函数 $V\ge0$ 满足对每个复值 $b\in H^1_0(0,1)$

$$
\int |b'|^2\ge \int V|b|^2 .
$$

若实乘子 $|\Psi|\le1+\sqrt{2\lambda V}$，则每个非零水平波向量 $(k_x,k_z)$ 的速度系数 $(p,b,c)$ 满足

$$
2\operatorname{Re}\int\Psi p\bar b\le
(1+\lambda k^2)\int(|p|^2+|b|^2+|c|^2),\qquad k^2=k_x^2+k_z^2.
$$

事实上，令 $m=\Psi/(1+\lambda k^2)$。由 $b'=-i(k_xp+k_zc)$，取相位变换得

$$
\int V|b|^2\le\int |(e^{ik_x\int_0^y m}b)'|^2
\le k^2\int(|p-mb|^2+|c|^2).
$$

而 $(1+\lambda k^2)^2(1+V/k^2)\ge 1+2\sqrt{2\lambda V}+2\lambda V$，故 $m^2\le1+V/k^2$。展开平方即得结论。该论证不需要限制流向波数，也不需要截断频谱。

记 $U(y)$ 为 $u$ 的水平和统计平均，$U=a\phi+U_\perp$，$r=\|U_\perp\|_2$。水平零模的 $v$ 恒为零。求和并平均，非零模能量至多为 $1-a^2-r^2$，水平梯度平方平均至多为 $\beta/s$，从而

$$
2\langle\Psi uv\rangle\le1-a^2-r^2+\lambda\beta/s .
$$

## 势函数和乘子

令 $X=\cos^2(\pi y)$，$P(X)=0.402+0.095X$，$h(X)=0.77+0.75X+0.05X^2$，并取

$$
q=\pi[\cot(\pi y)-\sin(\pi y)\cos(\pi y)P(X)],\qquad V=\pi^2 h(X)^2 .
$$

展开 $\int |b'-qb|^2\ge0$ 可得上述一维估计，因为

$$
10^6 [(-q'-q^2)/\pi^2-h^2]
=10^6[1+(4X-1)P-2X(1-X)P'-X(1-X)P^2-h^2]
=5100+6396X+15724X^2-7645X^3+6525X^4>0 .
$$

先取紧支撑光滑函数，再由稠密性延拓有界势的估计，即可避开端点奇性。

取 $\lambda=5s^2$，$z=s^{1/3}$，$\delta=z^2$，并定义

$$
L=\min(1,y/\delta,(1-y)/\delta),\quad
G=1+9.93s h(X),\quad\Psi=LG .
$$

因 $9.93<\pi\sqrt{10}$，此乘子满足应力估计。令 $\Phi=\sqrt2\sin(\pi y)/\pi$，$A=\int\Phi\Psi$，$A_0=\int\Phi=2\sqrt2/\pi^2$。加权平均 $\int\Phi X^j/A_0=1/(2j+1)$，故 $\int\Phi h/A_0=1.03$。令 $H=1+9.93s\cdot1.57$，则 $G\le H$，$|G'|\le27s$。两壁使用 $\sin(\pi y)\le\pi\min(y,1-y)$ 得

$$
A/A_0\ge1+9.93\cdot1.03s-H\pi^2\delta^2/6
\ge1+(10.2279-1.7z)s.
$$

由三角不等式 $\|\Psi'\|_2\le H\sqrt{2/\delta}+27s$，当 $R\ge1000$ 时 $s^2\|\Psi'\|_2^2\le2.1sz$。核验时可用 $\sqrt{2/\delta}=\sqrt2/z$，故应检查 $2(H+27sz)^2<2.1$。

## 平均动量方程与标量优化

积分平均流向动量方程，利用壁面条件得 $\overline{uv}-sU'=F\Phi$。乘以 $\Psi$ 并分部积分，由 $\int\Psi'\phi=\pi^2 A$ 得

$$
FA\le(1-a^2-r^2+5s\beta)/2+s\pi^2 A a+s\|\Psi'\|_2r .
$$

消去 $r$ 的二次项。取 $K=1/(2A_0)$，$D=1+ts$，每行给出对所有超过或等于右述下限的雷诺数成立的上界 $B+d/R$。参数取

| $R$ 下限 | $t$ | $d$ | $z$ 上限 |
|---|---|---|---|
| 1000 | 10.055 | 0.25 | 0.1 |
| 2000 | 10.09 | 0.15 | 0.08 |
| 8000 | 10.142 | 0 | 0.05 |
| 100000 | 10.19 | -0.10 | 0.022 |
| 1000000 | 10.21 | -0.14 | 0.01 |

由 $A/A_0\ge D$ 和 $0\le a\le1$，记 $b_*=Fa$，则

$$
D b_* \le K a(1-a^2)+s[D\pi^2a^2+Ka(2.1z+5b_*)].
$$

因 $D>5sK$，只需证明以 $b_0=B+ds$ 替换 $b_*$ 时右侧严格小于左侧。记替换后方括号为 $J(a)$，$a_0=1/\sqrt3$。有

$$
B-Ka(1-a^2)=K(a+2a_0)(a-a_0)^2\ge2(a-a_0)^2,
\quad \frac{|J(a)-J(a_0)|}{|a-a_0|}\le1.578D\pi^2+K(2.1z+5b_0)<22\quad(a\ne a_0) .
$$

因此右侧至多为 $B+s[J(a_0)+484s/8]$。左侧为 $B+s(tB+dD)$。由 $0.671<B<0.672,\ K<1.75,\ 1<Ka_0<1.008$ 和表中端点，逐行得到

$$
tB+dD-D\pi^2/3-1.008(2.1z+5b_0)-484s/8
>0.001.
$$

取端点时以 $0.672+\max(d,0)/R_{\min}$ 控制 $b_0$，以 $d+\min(0,d)t/R_{\min}$ 控制 $dD$ 的下界。这证明了表中各行。运行 python -I -B verify.py 可用标准库有理数复核多项式恒等式及数值不等式。程序依赖 Machin 公式和反正切交错级数。函数空间推导由上文给出，未做形式化验证。

## 比较范围

Doering、Eckhardt 与 Schumacher 的 Energy dissipation in body-forced plane shear flow（2003，https://arxiv.org/abs/nlin/0308025 ）研究此归一化下的极限界。Petrov、Lu 与 Doering 的 Variational bounds on the energy dissipation rate in body-forced shear flow（2004 年预印本，https://arxiv.org/abs/physics/0409041 ）第 4.2 节式 (28) 给出此前严格界 $B+5(6\pi^2)^{1/5}/(4^{4/5}R^{4/5})$。表中上界均在各自区间内严格改进此界。

后文图 6 的 $B+2.158/R^{1.28}$ 是数值趋势参考线。对 $R\ge1000$ 取表中可用的最小上界，严格低于该表达式。前两段只需检查 $0.25^{25}2000^7<2.158^{25}$ 与 $0.15^{25}8000^7<2.158^{25}$，其余各段直接成立。这不能据以推断图中所有离散优化值，也未证明原变分问题的最优值。2025 年论文 Bounds on dissipation in three-dimensional planar shear flows: reduction to two-dimensional problems（https://arxiv.org/abs/2503.04005 ，第 4 节）在 Waleffe 流中用耗散下界控制另一种摩擦系数，不能与此处的耗散因子直接比较。未确立全球优先权。
