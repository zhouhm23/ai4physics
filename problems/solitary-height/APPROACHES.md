# 孤立水波的统一高度上界与停滞极限波区间

## 命题和适用范围

对二维、无旋、不可压、无表面张力的纯重力孤立水波，设水平平底以上静水深为 $h$，极限波峰相对静水面的高度为 $H$。考虑标准对称单峰、波峰停滞且其余位置相对水平速度严格同号的孤立波。以下证明

$$
\boxed{0.66273 < a:=H/h <0.88019912.}
$$

上界等价于该类极限波的 $F<1.3268$，其中 $F=c/\sqrt{gh}$。不要求极限波唯一，也不把极限波的波速视作所有孤立波中最大的波速。

采用 Lokharu 与 Weber，An improved upper bound for the Froude number of irrotational solitary water waves（JFM 2026，https://doi.org/10.1017/jfm.2026.11273 ，下列编号按 https://arxiv.org/pdf/2502.18181v2 ）第 2 节的标准孤立波性质及式 (22) 引用的 Amick 斜率界。具体用到远场速度一致趋于匀速，表面在右半边单调下降，速度连续至边界，$F>1$，以及除波峰外 $|\eta'|<0.60443$。该文在式 (8) 后说明涵盖极限波。以下换用 $h=g=1$ 的归一化。

## 守恒量

取底床 $y=0$，波峰 $z_c=iR$，$R=1+a$。将相对速度整体反号，记为 $(U,V)$，使 $U>0$ 于流体内部，远场趋于 $(F,0)$。记 $W=U-iV$，这是 $z=x+iy$ 的全纯函数。由自由表面 Bernoulli 条件及波峰停滞，

$$
F^2=2a,\qquad |W(x+i\eta(x))|^2=2(R-\eta(x)).
$$

设 $q(y)=U(0,y)$。对称性给出 $V(0,y)=0$。质量通量与水平动量通量分别给出

$$
\int_0^R q\,dy=F,\qquad
\int_0^R q^2\,dy=1+2F^2-R^2=2a-a^2 .
$$

第二式由常量 $\int_0^\eta[(U^2-V^2)/2+R-y]\,dy$ 在波峰及无穷远的值相等得到，对应所引文献式 (15)。严格 Cauchy–Schwarz 不等式给出 $F^2<R(2a-a^2)$，故 $1/2<a<1$。

## 复速度的上包络

取 $\alpha=0.543671$，$K=1.03457$，则 $\tan\alpha>0.60443$，$2\sin\alpha<K$。主张整个流体内

$$
|W(z)|^2\le K|z-z_c|.
$$

首先 $|W|\le F$。自由表面上由 $\eta\ge1$ 得此界，底床上 $W$ 实值，可将速度沿底床反射延拓后在双倍流域用最大模原理，远场用一致极限。于是底床上 $|W|^2\le 2a<R$。自由表面上 $0\le R-\eta(x)\le |x|\tan\alpha$，故 $2(R-\eta)\le2\sin\alpha\,|z-z_c|$。

为处理波峰的奇点，置 $\zeta=i(z-z_c)$，其实部为正。对每个 $\varepsilon>0$，考虑

$$
\frac{W^2}{\zeta}\exp(-\varepsilon\zeta^{-1/2}).
$$

主支满足 $\operatorname{Re}\zeta^{-1/2}\ge|\zeta|^{-1/2}/\sqrt2$，因而此函数在波峰趋于零，远场亦趋于零。最大模原理及 $\varepsilon\downarrow0$ 给出主张。

在波峰正下方有 $q^2\le K(R-y)$。取 $b=0.79$，则 $b^2/K<R$。在最上方厚度 $b^2/K$ 内估计平方残差，得

$$
2a-a^2-2bF+b^2 R=\int_0^R(q-b)^2dy
\ge\int_0^{b^2/K}(b-\sqrt{Kt})^2dt=\frac{b^4}{6K}.
$$

故 $P(F)=F^4/4-(1+b^2/2)F^2+2bF-b^2+b^4/(6K)\le0$。在 $F_0=1.3268$ 有 $P(F_0)>10^{-5}, P'(F_0)>0,P''(F_0)>0$，且 $P''$ 在正半轴递增。于是 $F<F_0$，给出所述上界。

## 复势条带中的速度比

以 $W$ 的原函数为复势，将波峰映至原点，除以 $F$ 后写作 $\xi-is$。右半流体映为 $\xi>0,\ 0<s<1$，自由面为 $s=0$，底床为 $s=1$，波峰竖线为 $\xi=0$。事实上，流函数沿每条竖线严格递增，端值相差 $F$。每条内流线是一张图，势沿流线对 $x$ 的导数为 $|W|^2/U>0$，且远场势趋于正无穷。对称性使势在波峰竖线上为零，由此得到上述一一映射。

令 $\vartheta=\arg W$，因 $U>0$ 取值于 $(-\pi/2,\pi/2)$。它在条带内调和，底床和波峰竖线上为零，远场趋于零，右半自由面上等于 $-\arctan\eta'\in[0,\alpha]$。比较函数为

$$
B(\xi,s)=\frac{2\alpha}{\pi}\arg\sin\!\left(\frac{\pi}{2}(s+i\xi)\right).
$$

正弦的实部为正，虚部为正，故该函数有界调和。它在 $s=0$ 上为 $\alpha$，在 $s=1$ 和 $\xi=0$ 上为零。最大值原理给出 $0\le\vartheta\le B$。这里可忽略唯一的角点 $(0,0)$，具体做法是在半径 $N$ 的截断域内加上正屏障 $\varepsilon\log(N/|\xi-is|)$ 控制角点，加上外圆周上 $|\vartheta|$ 的上确界，再依次令 $\varepsilon\downarrow0$、$N\to\infty$。

令 $Q(s)=q(y(s))/F$。在 $\xi=0,\ 0<s<1$ 处比较向内导数，由 $\log W$ 的 Cauchy–Riemann 方程得

$$
0\le\frac{d}{ds}\log Q(s)=\partial_\xi\vartheta(0,s)
\le\alpha\cot(\pi s/2).
$$

置 $p=2\alpha/\pi$，$f(s)=\sin^p(\pi s/2)$。故 $0<s<t<1$ 时

$$
1\le Q(t)/Q(s)\le f(t)/f(s).
$$

由于 $x+1/x$ 在 $x\ge1$ 上递增，将上式两边的比值分别与其倒数相加后在三角形 $0<s<t<1$ 积分，得到

$$
\left(\int_0^1 Q\right)\left(\int_0^1 Q^{-1}\right)
\le\left(\int_0^1 f\right)\left(\int_0^1 f^{-1}\right)
=\frac{\tan\alpha}{\alpha}.
$$

最后一步使用 $\int_0^1\sin^p(\pi s/2)\,ds=\Gamma((1+p)/2)/[\sqrt\pi\,\Gamma(1+p/2)]$ 及 Gamma 反射公式，因 $0<p<1$ 两积分收敛。由 $ds=-q\,dy/F$，左端恰为 $(1-a/2)(1+a)=1+a(1-a)/2$。设 $a_0=0.66273$。有 $\tan\alpha/\alpha<1+a_0(1-a_0)/2$，且 $a>1/2$，故 $a>a_0$。

## 包含非停滞波的统一上界

在同样的单峰对称、远场、斜率及正水平速度假设下，允许波峰速度非零。此时所有这样的孤立波均满足
$$
 H/h<0.894 .
$$
这里调用 Lokharu 与 Weber 定理 1 的 $F<1.3451$，原先直接用 Bernoulli 关系只给出 $a<1.3451^2/2=0.904647005$。停滞极限波的存在采用 C. J. Amick 与 J. F. Toland，On solitary water-waves of finite amplitude，Arch. Rational Mech. Anal. 76 (1981), 9–95，参见 https://doi.org/10.1007/s00205-023-01929-x 对文献 [6] 的说明。因此整个标准波族的高度上确界严格大于 $0.66273$，至多为 $0.894$，不要求上确界取得。

令 $D=F^2/2-a\ge0$。只需考虑 $a\ge0.894$，故 $0\le D<0.011$。本节 $R=1+a$ 仍为波峰纵坐标，Bernoulli 常数改为 $R+D$，故动量通量和质量通量分别给出
$$
 \int_0^R q^2dy=1+2F^2-2(R+D)R+R^2=F^2(1-a)+a^2,\qquad \int_0^R q\,dy=F.
$$
将上文复速度估计的参考点上移至 $i(R+\lambda D)$，取 $\lambda=2.5,\ K=1.08,\ m=0.60443$。在自由表面写 $t=R-\eta(x)\le m|x|$，则
$$
 |W|^2=2(t+D)
 \le 2[(1-\lambda^{-1})m|x|+\lambda^{-1}(t+\lambda D)]
 \le K|z-i(R+\lambda D)|.
$$
最后一步由 Cauchy–Schwarz 及 $4[(1-1/\lambda)^2m^2+1/\lambda^2]<K^2$。底床上反射估计仍给出 $|W|^2\le F^2<1.3451^2<R$。对 $D>0$ 时的 $W^2/(z-i(R+\lambda D))$ 直接用最大模原理，$D=0$ 用前述尖点屏障。得到 $q(y)^2\le K(R-y+\lambda D)$。

取 $b=0.78,\ t_0=\lambda D$。因 $t_0<b^2/K<R$，对波峰下厚度 $b^2/K-t_0$ 的部分积分，得到
$$
\begin{aligned}
 V(a,D)&=2(a+D)(1-a)+a^2-2b\sqrt{2(a+D)}+b^2(1+a)\\
 &=\int_0^R(q-b)^2dy\ge I(D)=\int_{t_0}^{b^2/K}(b-\sqrt{Kt})^2dt\\
 &= b^4/(6K)-b^2t_0+4bt_0\sqrt{Kt_0}/3-Kt_0^2/2 .
\end{aligned}
$$
但 $\partial_aV=2-2a-2D-2b/F+b^2<0$，$\partial_DV=2-2a-2b/F<0$，且 $I$ 递减。对 $D$ 的每个长度 $10^{-5}$ 的小区间 $[u,v]$，有 $V(a,D)\le V(0.894,u)$，因为降低 $a,D$ 时 $F$ 仍不超过原值。verify.py 对覆盖 $[0,0.011]$ 的 1100 块，以整数平方根将根式向下取整至 $10^{-12}$，严格验证
$$
 I(v)-V(0.894,u)>0.00024 .
$$
这与积分不等式矛盾，因此 $a<0.894$。

## 核验与比较

运行 python -I -B verify.py，用标准库有理数和正弦、余弦交错级数验证两端的标量不等式。解析论证未做形式化验证。

所引 Lokharu–Weber 定理 1 给出一般孤立波 $F<1.3451$，用于停滞波得到 $a<1.3451^2/2$。这里针对停滞波改善此上界。Hunter 与 Vanden-Broeck，Accurate computations for steep solitary waves（1983，https://doi.org/10.1017/S0022112083002050 ）报告的数值约为 0.83322。本文区间包含该值，但不足以认证四位小数。也未证明全部孤立波的最大波高一定由此类停滞波取得，未确立全球优先权。
