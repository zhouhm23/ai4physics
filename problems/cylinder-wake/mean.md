# 圆柱平均模的外域 Oseen 边界逆与阻力区间

## 结论

在 $\Omega=\{r>1\}$ 取半径、来流速度及密度为一，$\nu=1/50$，即直径雷诺数 100。令 $w$ 为扰动速度，$e_1+w$ 为总速度。考虑
$$
 Lw+\nabla p=0,\qquad L=-\nu\Delta+\partial_1,\qquad
 \nabla\cdot w=0,\quad w|_{r=1}=b,\quad (w,p)\to0.
$$
对任意光滑圆周数据 $b$，存在唯一光滑且在远场一致衰减的解。无滑移即 $b=-e_1$。此时线性 Oseen 阻力 $D_O$ 满足
$$
 d<D_O<d+10^{-65},\qquad
 d=2.68707727328910977026588817654538512820009172735818508063316677776.
$$
本归一化下阻力系数和单位展长无量纲阻力相等。若零迹修正 $h$ 满足 $Lh+\nabla p_h=-\nabla\cdot F$ 及文末衰减条件，则
$$
 \|\nabla h\|_2\le50\|F\|_2,\qquad
 |\Delta D|\le11.592\|F\|_2
$$
（第二式要求壁面应力的附加水平合力为零）。这是 [周期问题](periodic.md) 平均方程中线性部分的逆估计，不能直接将 $D_O$ 当作非线性流动的阻力。

## 圆周模态表示

用 $V=w_1+iw_2$ 表示速度。极角记为 $\theta$。令 $a=1/(2\nu)=25$，$I_j,K_j$ 为两个标准修正 Bessel 函数，整数阶取 $I_{-j}=I_j,\ K_{-j}=K_j$。压强调和且衰减，故可由
$$
 V_H=\sum_{m\ge1}h_m r^{-m}e^{im\theta},\qquad p=-\Re V_H
$$
产生。该速度场无散、无旋且调和，满足 Oseen 方程。$m=1$ 允许径向通量及环量。剩余速度 $V_S=V-V_H$ 满足 $LV_S=0$。作变换 $W=e^{-a x_1}V_S$，得 $(\Delta-a^2)W=0$。其各角向系数仅能含 $K_m(ar)$，因为 $W_m=o(I_0(ar))$，而对每个固定 $m$，$I_m(ar)/I_0(ar)\to1$。后二者可由 $I_m$ 的圆周积分及指数权重向零角集中得到。于是
$$
 W=\sum_{m\in\mathbb Z}c_m K_m(ar)e^{im\theta}.
$$
$K_0(a)\le K_m(a)$，故由边界光滑性 $c_m\to0$。利用降阶恒等式
$(\partial_1-i\partial_2)(K_m(ar)e^{im\theta})=-a K_{m-1}(ar)e^{i(m-1)\theta}$，
无散性等价于
$$
 c_n-c_{n+1}+\overline{c_{-n}-c_{1-n}}=0 .
$$
因此 $c_{n+1}-\overline{c_{-n}}$ 为常数，取极限得零。记 $d_j=c_{-j}K_j(a)$，则
$$
 V_S=e^{a x_1}\sum_{j\ge0}
 \frac{d_j K_j(ar)e^{-ij\theta}+\bar d_j K_{j+1}(ar)e^{i(j+1)\theta}}{K_j(a)} .
$$

## 线性边界方程及严格逆界

以 $\beta_m$ 记 $b_1+ib_2$ 的 Fourier 系数，使用 $e^{im\theta}$。在所有非正频率 $-m$，$m\ge0$，边界条件为
$$
 \beta_{-m}=\sum_{j\ge0}
 \left[I_{m-j}(a)d_j+I_{m+j+1}(a)R_j\bar d_j\right],
 \qquad R_j=\frac{K_{j+1}(a)}{K_j(a)} .
$$
所有正频率再由 $h_m$ 逐个相减补齐。令 $T=(I_{m-j})$，$H=(I_{m+j+1})$，$R=\operatorname{diag}(R_j)$。实部和虚部分别用 $T+\sigma HR$，其中 $\sigma=+1,-1$。

令 $S$ 为单边下移算子，即 $(Sv)_0=0,(Sv)_{j+1}=v_j$，$S^*$ 为反向移位，$q=a/2,\ p_j=q^j/j!$。由 $I_m(2q)$ 的幂级数，
$$
 T=e^{qS^*}e^{qS},\quad
 T^{-1}=e^{-qS}e^{-qS^*},\quad
 (e^{-qS^*}H)_{mj}=\frac{q^{m+j+1}}{(m+j+1)!}.
$$
最后一式将阶乘级数按总次数分组，除零次外的交错二项式和均为零。再乘下三角指数，利用 $\sum_{l=0}^m(-1)^l\binom{m+j+1}{l}=(-1)^m\binom{m+j}{m}$，得到
$$
 B_\sigma=T^{-1}(T+\sigma HR),\qquad
 (B_\sigma)_{mj}=\delta_{mj}+\sigma(-1)^m \frac{q p_m p_j R_j}{m+j+1}.
$$

由 $K_j(t)=\int_0^\infty e^{-t\cosh s}\cosh(js)\,ds$，$K_j(t)$ 随非负整数阶递增。对 $j\ge1$，用 $K_{j+1}=K_{j-1}+2jK_j/t$ 得 $R_j\le j+2$。而 $\cosh s-1\le\sinh^2s/2$ 及对 $\sinh s\,e^{-a\cosh s}$ 的导数积分给出 $K_1-K_0\le K_1/(2a)$，故 $R_0<2$。

令 $N=180$，$\widetilde B_\sigma$ 只保留扰动 $B_\sigma-I$ 的 $0\le m,j\le N$ 块，其余为恒等。以下各个有限不等式由同目录 mean.py 用 640 位 Arb 球检查。$p_j$ 和 $(j+2)p_j$ 自第 181 项起的相邻比均小于 $1/10$。两者的尾和分别小于 $2\cdot10^{-133}$ 和 $4\cdot10^{-131}$，全和分别小于 $300000$ 和 $4000000$。于是被截掉的矩阵元素绝对值之和小于 $10^{-120}$。有限块的逆由 arb_mat.inv 包围，两种符号下的最大绝对行和与列和均小于 $10^{22}$。由 Neumann 级数，
$$
 \|B_\sigma^{-1}\|_{\ell^p\to\ell^p}\le 2\cdot10^{22},\qquad p=1,\infty .
$$
$\|T^{-1}\|\le e^a<10^{11}$。尽管此处系数逆界很大，下文直接计算阻力对偶泛函，使误差放大常数保持在个位数。

对光滑数据，$T^{-1}$ 保持快速衰减序列，因为移位的幂级数系数有各阶绝对矩。$B_\sigma-I$ 也将有界序列映入快速衰减序列。由方程得 $d_j$ 快速衰减，$h_m$ 同样如此。上文表示于是给出光滑解，且逆界排除了其他解。为核对远场，对 $j\ge1$，$\sqrt{t}e^t K_j(t)$ 随 $t$ 递减。上式积分以 $u=\sqrt{2t}\sinh(s/2)$ 换元后，除常数和高斯权重外只剩 $\cosh(js)/\cosh(s/2)$，该比值随 $s$ 递增。$K_0$ 用 $K_1$ 控制。由升降阶关系，每次固定阶数求导只引入关于 $j$ 的多项式增长。因此
$$
 |w|+|\nabla w|=O(r^{-1}+r^{-1/2}e^{-ar(1-\cos\theta)}),
 \qquad p=O(r^{-1}).
$$
这也保证大圆上 $|w|^2,|\nabla w|^2,|p|^2$ 的弧长积分趋于零。

## 阻力及其对偶系数

对任意 $r\ge1$，定义水平动量通量
$$
 \mathcal J(b)=\int_{|x|=r}(\cos\theta\,w_1-\nu\partial_r w_1+p\cos\theta)\,ds .
$$
由散度定理可知其与半径无关。调和部分的速度与压力项相消，导数项积分为零。其余部分每个 $j$ 有两个模态，各自贡献
$$
 \frac{\pi r\,\Re d_j}{K_j(a)}
 [I'_m(ar)K_m(ar)-I_m(ar)K'_m(ar)]
 =\frac{\pi}{a K_j(a)}\Re d_j,\quad m=j,j+1 .
$$
这里用到修正 Bessel 方程的 Wronskian 恒等式，亦可由 $I_m,K_m$ 在零附近的标准首项确定常数。于是
$$
 \mathcal J(b)=\ell^t\Re d,\qquad \ell_j=\frac{2\pi}{aK_j(a)} .
$$
在 $b=-e_1$ 时，对流项的圆周积分为零，且无滑移与无散性使 $(\nabla w)^T e_r=0$ 于壁面。故流体施于圆柱的水平力为 $D_O=-\mathcal J(-e_1)$。

定义 $\eta=B_+^{-t}\ell,\ g=T^{-1}\eta$。$T$ 对称，故
$$
 \mathcal J(b)=\sum_{j\ge0} g_j\Re\beta_{-j},\qquad D_O=g_0.
$$
设 $\eta_N$ 为有限逆转置乘截断的 $\ell$，向外补零。因 $K_{j+1}\ge 2jK_j/a$，$\ell$ 的尾部 $\ell^1$ 范数小于 $2/K_{181}(a)<2\cdot10^{-130}$。由程序核验 $\|\eta_N\|_1<3\cdot10^{11}$，有
$$
 \|\eta-\eta_N\|_1
 \le 2\cdot10^{22}\big(2\cdot10^{-130}+10^{-120}\cdot3\cdot10^{11}\big).
$$
$h=e^{-qS^*}\eta_N$ 有限支撑，$\|h\|_1<2\cdot10^6$。程序对 $e^{-qS}h$ 只保留移位次数 0 到 180，得到长度 361 的 $g_N$。因此
$$
 \|g-g_N\|_1\le 10^{11}\|\eta-\eta_N\|_1+2\cdot10^{-133}\cdot2\cdot10^6<10^{-74}.
$$
程序以该上界检查 $g_0$ 的严格区间与 $\|g\|_2<4.043$。相应地，任意光滑壁面误差满足
$$
 |\mathcal J(\Delta b)|
 \le4.043\left(\frac1{2\pi}\int_0^{2\pi}|\Delta b|^2\,d\theta\right)^{1/2}.
$$
此处控制的是含对流项的通量。非恒定壁面数据的水平力还需处理壁面对流通量。

## 散度型残差如何校正平均阻力

记上面 $b=-e_1$ 的解为 $w_O,p_O$。与 $w_O$ 作能量配对并在外圆取极限，上述衰减界保证远场边界项消失。壁面上 $w_O=-e_1$，从而
$$
 \nu\|\nabla w_O\|_2^2=D_O.
$$
取伴随解 $Z(x)=-w_O(-x),\ \pi_Z(x)=p_O(-x)$，则 $(-\nu\Delta-\partial_1)Z+\nabla\pi_Z=0$，壁面值为 $e_1$，$\|\nabla Z\|_2<11.592$。

设 $F$ 在闭外域上局部光滑，光滑修正 $h$ 满足 $\nabla\cdot h=0,\ h|_{r=1}=0$，
$$
 Lh+\nabla p_h=-\nabla\cdot F,\qquad F\in L^2(\Omega).
$$
假设沿同一列半径趋于无穷的大圆，$h,\nabla h,p_h,F$ 的圆周 $L^2(ds)$ 范数趋零。以 $h$ 作能量配对，先在有限环域上用 Cauchy–Schwarz 吸收梯度项，取极限即得 $\|\nabla h\|_2\le50\|F\|_2$。再与 $Z$ 配对，把导数转移到伴随解，上述圆周条件给出
$$
 \Delta D=\int_\Omega F:\nabla Z\,dx+
 \int_{r=1}e_1\cdot F e_r\,ds,\qquad
 \Delta D=\int_{r=1}e_1\cdot(\nu\partial_r h-p_h e_r)\,ds .
$$
这证明了给定衰减解的应力误差界。梯度逆界也给出无界域中的弱存在构造：在 $1<r<L$ 的齐次无散 $H^1_0$ 空间用 Lax–Milgram 求解，两边界项均为零，故梯度界与 $L$ 无关。零延拓后由固定内环的壁面 Poincaré 不等式得到各有界环域的一致 $H^1$ 界。取对角弱极限并在紧支撑无散测试上通过极限，得到零迹、有限梯度的弱解。此构造本身没有给出所需大圆衰减或一般数据的远场唯一性。

对足够正则且满足上述条件的周期解，取 $h=\langle w\rangle_t-w_O$，$F=\langle w\otimes w\rangle_t$。壁面 $F=e_1\otimes e_1$，其附加合力为零。于是平均阻力的误差可通过 $F$ 与 $\nabla Z$ 的配对估计。更一般地，以满足同一壁面条件的近似平均场代替 $w_O$ 时，应从 $F$ 中扣除该近似场已平衡的应力。这条恒等式没有校验周期轨道的其余方程或断言真实阻力与线性阻力接近。

## 复算

在本目录运行 `python -B mean.py`，使用 Python 3.11 和 python-flint 0.9.0。脚本只核验特殊函数、有限矩阵、尾界和区间端点；模式表示与连续残差界由上述推导给出。
