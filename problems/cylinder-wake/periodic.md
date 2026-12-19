# 圆柱无界外域的平均尾流与高时间谐波联合验证

## 结论

取圆柱半径和来流速度为一，$\nu=1/50$，即 $Re=100$。用 $\exp(in\omega t)$ 展开，以下只要求 $\omega\ge1/2$。给定满足下文范数条件的低时间模、壁面平均力和部分平均场，可以唯一补出指定球内的两组未知量：

- 平均速度在各向异性低空间频率盒内的部分，允许非零平均阻力所致的非平方可积奇性。
- $|n|\ge32768$ 的所有速度谐波，在真实无界外域求解，无滑移边界齐次，不设人工出流口。

这两组方程的联合收缩率小于 $0.626$。若初值为任意球内近似，直接计算一次迭代的差即可给出到精确尾项的误差。高时间模速度的非加权 $L^2$ 范数之和小于 $8.4\times10^{-11}$。这里的数字是**对给定输入范数的充分条件**，本目录没有经过核验的低模周期轨道。结尾列出尚需满足的剩余方程。

## 变量及输入条件

设 $\Omega=\{|x|>1\}$，将总速度延拓为圆内零，减去 $e_1$ 得扰动 $w$，各非零模直接作零延拓。无滑移使这一操作保持分布无散。对光滑解，延拓动量方程的额外源为壁面牵引分布，记平均源为 $g$，其空间 Fourier 变换为 $G$。压力可在圆内取常数。未满足边界方程的候选输入只作为部分方程的数据。

取 $\widehat f(k)=\int e^{-ik\cdot x} f(x)\,dx$，定义

$$
 \xi=\nu k,\qquad A_n(\xi)=\widehat w_n(\xi/\nu)/\nu,\qquad
 \rho(\xi)=\max\{\sqrt{|\xi_1|},|\xi_2|\},\qquad
 D(\xi)=|\xi|^2+i\xi_1.
$$

于是 $\|A_n\|_2=2\pi\|w_n\|_2$ 对平方可积模成立。$\rho$ 次可加，半径 $r$ 的盒体积为 $4r^3$，$|D|\ge\rho^2$。固定

$$
 \delta=2^{-32},\quad N=32767,\quad \lambda=(N+1)/2=16384,\quad
 \sigma=1/4096,\quad M=10,\quad E=3\cdot10^{-5}.
$$

全部输入满足实场的共轭对称性。无散条件仅施加于速度谱，壁面源 $G$ 不要求无散，在平均方程中对其施加无散投影。假设

1. $\rho(\xi)\le\delta$ 时 $|G(\xi/\nu)|\le5$。在 $\rho>\delta$ 已给定平均扰动谱 $A_0^>$，满足 $\rho^2|A_0^>|\le M$ 于 $\delta<\rho\le1$，且 $\|1_{\rho\ge1/4} A_0^>\|_2\le H=1000$。
2. 将 $A_0^>$ 在内盒补零，按上述 Fourier 约定逆变换得到 $w_0^>$。记 $U_0^>=e_1+w_0^>$ 在外域的限制，$U_n=w_n$ 为已给定的 $0<|n|\le N$ 外域速度。要求
$$
 \|U_0^>\|_\infty+\sum_{0<|n|\le N}e^{\sigma|n|}\|U_n\|_\infty\le4,
 \qquad\sum_{0<|n|\le N}\|U_n\|_2\le P=1000.
$$
3. 非零低模乘积在高时间模中的残差满足
$$
 Q=\sum_{|n|>N}e^{\sigma|n|}
 \left\|\sum_{\substack{j+l=n\\0<|j|,|l|\le N}} U_j\otimes U_l\right\|_2
 \le10^{-6}.
$$
例如，$\sum_{0<|j|\le N} e^{|j|/1024}\|U_j\|_4\le100$ 足够，因为此时 $Q\le10^4 e^{-24}<10^{-6}$。可直接估计 $Q$，无需这一附加条件。

未知量为 $X=1_{\rho\le\delta}A_0$ 及外域高时间模 $v_n$，采用闭球

$$
 \|X\|_*=\operatorname*{ess\,sup}_{0<\rho\le\delta}\rho^2|X|\le M,\qquad
 \|v\|_E=\sum_{|n|>N} e^{\sigma|n|} e(v_n)\le E,\quad
 e(f)^2=\nu\|\nabla f\|_2^2+\lambda\|f\|_2^2 .
$$

$X$ 取横向谱，即 $\xi\cdot X=0$；$v_n$ 属于外域无散 $H^1_0$。乘积空间用两范数分别除以 $M,E$ 后的最大值，记作 $\|\cdot\|_{\rm rel}$。低空间频率修正 $Y=\mathcal F^{-1}[\nu X(\nu k)]$ 在全平面连续且无穷远趋零，满足

$$
 \|Y\|_\infty\le Y_*=\frac{12\delta M}{(2\pi)^2\nu}<5\cdot10^{-8}.
$$

因为 $\int_{\rho\le R}\rho^{-2}\,d\xi=12R$。在高时间模方程中使用总平均速度 $U_0=U_0^>+Y$。暂不要求 $U_0$ 的迹为零，该约束须在剩余方程中同时施加。

## 低空间频率平均方程

令 $A_0=A_0^>+X$，非零时间模取上述输入和高模零延拓的谱。对 $0<\rho(\xi)\le\delta$，设 $\Pi_\xi=I-\xi\xi^T/|\xi|^2$，取映射

$$
 \mathcal T_0(X,v)(\xi)=
 \frac{\Pi_\xi}{D(\xi)}
 \left[
 G(\xi/\nu)-\frac{i}{(2\pi)^2\nu}
 \sum_j\int_{\mathbb R^2}(\xi\cdot A_j(p))A_{-j}(\xi-p)\,dp
 \right].
$$

这来自全平面延拓方程中 $\partial_1 w_0-\nu\Delta w_0$ 的 Fourier 符号及压力投影。平均谱在低频属于 $L^1$，其余部分属于 $L^2$。卷积可由截断后取极限解释，以下绝对估计在非零内盒给出代表元。无须将带拖曳的平均尾流假定在 $L^2$ 中。

### 平均场自作用的显式小量

设 $L=\log(1/\delta)$，$K_L=140+88L+16L^2$。对 $0<\rho(\xi)\le\delta$ 有

$$
 \int |(\xi\cdot A_0(p)) A_0(\xi-p)|\,dp
 \le M^2\delta K_L+\sqrt2\,\delta H^2. \tag{1}
$$

关键是无散性给出 $|(A_0)_2(p)|\le |p_1||A_0(p)|/|p|\le M/|p|$ 于 $\rho(p)\le1$。下文写 $q=\xi-p$。先记录任意平移盒上的估计

$$
 \int_{\rho(\xi-p)\le R}\frac{dp}{|p|}
 \le J(R):=4R^2(2+\log(1/R)),\qquad 0<R\le1 .
$$

逐坐标将区间居中只会增大该积分，因为核关于每一坐标的绝对值单调递减。居中后在第一象限按 $p_2\le p_1$ 和 $p_2>p_1$ 分开，用 $1/p_1$ 和 $1/p_2$ 控制，积分即得。

当 $\rho(p)\le2\delta$ 时 $\rho(q)\le3\delta$，因 $\xi\cdot A_0(p)=q\cdot A_0(p)$，被积函数至多为

$$
 M^2\left(\rho(p)^{-2}+\frac{1}{|p|\rho(q)}\right).
$$

第二项去掉 $M^2$ 后的积分至多为 $J(R)/R+\int_0^R J(t)t^{-2}dt=4R(5+2\log(1/R))$，其中 $R=3\delta$。故整段至多为 $M^2\delta(84+24L)$。

当 $2\delta<\rho(p)\le1/2$ 时 $\rho(p)/2\le\rho(q)\le1$，被积函数至多为

$$
 4M^2[\delta^2\rho(p)^{-4}+\delta |p|^{-1}\rho(p)^{-2}].
$$

第一项积分至多为 $24M^2\delta$。第二项用 $J(1)+\int_{2\delta}^1 2J(t)t^{-3}dt\le8+16L+4L^2$ 后至多为 $4M^2\delta(8+16L+4L^2)$。剩余 $\rho(p)>1/2$ 时两频率都在 $\rho>1/4$，直接用 Cauchy–Schwarz 和 $|\xi|\le\sqrt2\delta$。这就证明了 (1)。

估计 (1) 对两不同横向谱的双线性积也成立，只需分别取两个因子的界。对 $X$ 作差时，最外段不变。非零时间模的贡献由 Plancherel 与 Cauchy–Schwarz 控制，低模与高模在平均方程中没有混合项。因此以 $C=1/[(2\pi)^2\nu]$ 记，

$$
 \|\mathcal T_0\|_*\le5+C\delta(M^2K_L+\sqrt2 H^2)
 +\frac{\sqrt2\delta}{\nu}(P^2+E^2/\lambda)<5.02 ,
$$

$$
 \frac{\|\Delta\mathcal T_0\|_*}{M}\le
 \frac{2C\delta M^2 K_L+2\sqrt2\delta E^2/(\nu\lambda)}{M}
 \|(\Delta X,\Delta v)\|_{\rm rel}
 <0.001\|(\Delta X,\Delta v)\|_{\rm rel}
$$

其中最后的严格号针对不同输入。这里 $\Delta$ 表示两个候选值之差。

### 非平方可积的部分

对任意 $r=\rho(\xi)\le\delta$，估计 (1) 及平均方程的非线性估计中都可用 $r$ 替换 $\delta$。若壁面源是有限测度，支撑在单位圆上，则 $|G(\xi/\nu)-G(0)|\le\sqrt2 r\,\|g\|_{\rm TV}/\nu$。因而不动点满足

$$
 \rho^2\left|X-\frac{\Pi_\xi G(0)}{D(\xi)}\right|
 \le \sqrt2 r\|g\|_{\rm TV}/\nu
 +Cr(M^2 K_{\log(1/r)}+\sqrt2 H^2)
 +\frac{\sqrt2 r}{\nu}(P^2+E^2/\lambda).
$$

余项属于内盒 $L^2$，因为 $\int_0^\delta(1+|\log r|^4)\,dr<\infty$。当 $G_1(0)\ne0$ 时主项不属于 $L^2$。事实上在 $0<|\xi_2|\ll1,\ |\xi_1|\le\xi_2^2$ 上投影趋于水平投影，$|D|\le3\xi_2^2$，平方积分发散。这说明校正平均阻力必须连同 Oseen 奇性一起校正。

## 外域高时间模

给定 $X,v$ 后，把 $U_0,U_j,v_n$ 组合为总场 $u$。对 $|n|>N$，以 $B_n=(u\otimes u)_n$ 定义 $\mathcal T_n$ 为外域无散弱解

$$
 (in\omega-\nu\Delta)\mathcal T_n+\nabla p_n=-\nabla\cdot B_n,
 \qquad \mathcal T_n|_{|x|=1}=0 .
$$

把变分形式乘 $e^{-i\,\operatorname{sgn}(n)\pi/4}$，其实部在对角线上至少为 $e(f)^2/\sqrt2$。由复 Hilbert 空间的 Lax–Milgram 定理和右端范数估计得

$$
 e(\mathcal T_n)\le\sqrt{2/\nu}\|B_n\|_2=10\|B_n\|_2 .
$$

此处无需外域 Poincaré 常数。零延拓后有二维插值不等式 $\|f\|_4^2\le\sqrt2\|f\|_2\|\nabla f\|_2$。为核对常数，对光滑紧支撑向量分别沿两轴用 $|f|^2\le 2\int_{\mathbb R}|f||\partial_i f|dx_i$，两式相乘并积分，再用 Cauchy–Schwarz 及稠密性即可。故

$$
 \|v_j\otimes v_l\|_2\le e(v_j)e(v_l)/\sqrt{2\nu\lambda}.
$$

权重 $e^{\sigma|n|}$ 次乘。高模输出中，仅低模相乘产生的部分恰由 $Q$ 控制。设 $A=20(4+Y_*)/\sqrt\lambda$，$B=1/(\nu\sqrt\lambda)$，则

$$
 \|\mathcal T_{\rm high}\|_E\le10Q+AE+BE^2<2.88\cdot10^{-5}.
$$

对高模作差给出 $A+2BE$，对内盒谱作差只影响平均速度与高模乘积，故

$$
 \|\Delta\mathcal T_{\rm high}\|_E/E
 \le(A+2BE+20Y_*/\sqrt\lambda)\|(\Delta X,\Delta v)\|_{\rm rel}
 \le 0.626\|(\Delta X,\Delta v)\|_{\rm rel}.
$$

两个方程保持共轭对称性和无散性。上述闭球完备，故存在唯一联合不动点 $Z_*$。球内任意近似 $Z$ 都满足

$$
 \|Z-Z_*\|_{\rm rel}\le \frac{\|\mathcal T(Z)-Z\|_{\rm rel}}{1-0.626}.
$$

对于高时间模，评估右侧可以直接使用弱方程残差在 $e$ 范数下的对偶范数乘 $\sqrt2$，无需先精确求解外域线性方程。

## 回代及未完成的验证

记 $S=\sum_{|n|>N}\|v_n\|_2$。由于 $\sigma(N+1)=8$，

$$
 \sum_{|n|>N} e(v_n)\le Ee^{-8}<1.08\cdot10^{-8},\quad
 S\le Ee^{-8}/128<8.4\cdot10^{-11}.
$$

只由高时间模产生的平均应力的空间 $L^1$ 范数至多为 $S^2<7.1\cdot10^{-21}$。所有回到 $0<|n|\le N$ 的高低混合张量，其空间 $L^2$ 范数之和至多为 $8S$，因为平均速度乘高模不会回到低模。高高张量回到这些低模的 $L^2$ 范数之和至多为 $(Ee^{-8})^2/\sqrt{2\nu\lambda}$。内盒速度与非零低模混合项的相应界为 $2Y_* P$。以上张量取散度后可直接用于弱残差估计。

尚缺实际输入及剩余方程的解。须同时验证低模的外域方程及壁面迹，平均场在圆内的零速度延拓、平均源与壁面牵引的相容性，$\rho>\delta$ 的平均方程，适当远场正则性以及频率、相位条件。若第一时间模不为零，最小周期为 $2\pi/\omega$，于是 $St=\omega/\pi$。目前没有这样的频率包络，也没有从所有剩余方程的近似解到精确轨道的误差界。这里控制的是平均场中最奇异的低频部分及高时间模，不等于验证了有限半径下游截断。

同目录下运行 python -I -B periodic.py 可用有理数检查所列收缩与回代常数。脚本使用 $\pi>3$、$\sqrt2<3/2$、$e>2.7$。它不读取任何模拟数据。

问题尺度沿用本目录 APPROACHES.md 及 L. R. Scott, [The Strouhal Prize](https://people.cs.uchicago.edu/~ridg/prizes/strouhalprize.pdf) (2025)。本文从方程直接推导上述条件，没有借用临界雷诺数附近的分岔假设。
