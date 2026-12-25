# 非零时间模的两项远场展开与能量余项

## 结论

设 $U=e_1+m+v$ 满足 [wake.md](wake.md) 的可积性、无散和延拓条件。$m$ 是平均扰动，$v$ 是全部非零时间模。只假设在某个固定圆以外，非零时间模满足无体力弱动量方程。黏度 $\nu$、角频率 $\omega$ 可为任意正常数。

以 $P$ 表示去掉时间均值，$L=\omega\partial_\theta+\partial_1-\nu\Delta$。定义
$$
 F=m\otimes v+v\otimes m+P(v\otimes v),\qquad
 \|f\|_E^2=\sum_{n\ne0}\int\big(|n||f_n|^2+|\nabla f_n|^2\big).
$$
$E$ 为全平面零时间均值空间，不附加无散条件。记 $E_j$ 为将 $f$ 乘以全部次数至多为 $j$ 的空间单项式后都属于 $E$ 的空间，取各范数之和。则有零时间均值向量 $c,b_1,b_2\in H^{1/2}(\mathbb T)$ 使得在充分大的圆外
$$
 v(z,\theta)=D(c)(z)+\sum_{j=1}^2\partial_j D(b_j)(z)+u(z,\theta),
 \qquad u\in E_2 ,
 \tag{1}
$$
其中 $D(a)=-\nabla(a\cdot z/(2\pi |z|^2))$，余项在全平面定义。第一项为 $r^{-2}$ 量级，第二项为 $r^{-3}$ 量级。余项的控制包含所有时间阶之和。下文给出系数表达式，无须假设逐点的空间衰减率。

特别地，时间采用归一化测度时
$$
 \int_{|z|>s}\int_{\mathbb T}|v|^2
   =\frac{\|c\|_{L^2(\mathbb T)}^2}{4\pi s^2}+o(s^{-3}).
 \tag{2}
$$
因为前两项的交叉积分由奇偶性为零，第二项尾部二范数为 $O(s^{-2})$，而余项为 $o(s^{-2})$。在 [lift.md](lift.md) 的 (2) 中，逐阶下极限可以改为极限与等号。对完整方程和那里构造的辅助场，$c_n=d_n/(in\omega)$ 都由第一项的尺度极限唯一确定。两者的力解释仍应区别。这里没有验证内区低模，也未给出 $E_2$ 范数的数值上界。

## 紧支撑源

$E$ 嵌入时空 $L^4$，见 [band.md](band.md)。故 $F\in L^2$，$Lv+\nabla\cdot F$ 属于 $E'$。在无散测试上，可将这一泛函表示为
$$
 H=A+\nabla\cdot B+|\partial_\theta|^{1/2}C
$$
其中三项的系数均为空间紧支撑的时空 $L^2$ 场，时间均值为零。

具体地，在包住例外区域的更大圆盘上取无散测试的流函数，扣去盘平均，乘固定光滑截断再取旋度。截断在例外区域的邻域为一，在大盘边界附近为零。由 Poincaré，所得速度的全域 $H^1$ 和 $L^2$ 范数分别受原速度的盘内相应范数控制，且操作逐时间模进行。差场支撑在方程成立处，故泛函值不变。这样对光滑紧支撑无散三角多项式，泛函只依赖于盘内的测试、空间梯度和时间半阶导数，且受三者的二范数控制。将此三元组的像空间上的泛函延拓到盘内二范数直和并作 Riesz 表示，零延拓即得 $H$。同一论证允许在该式中用时间有限和取极限。

以 $\Pi$ 表示空间无散投影。用紧支撑流函数的旋度测试即得
$$
 v=T(H-\nabla\cdot F),\qquad
 T_n(k)=\Pi(k)/(in\omega+ik_1+\nu|k|^2),\quad n\ne0 .
$$
在 $k\ne0$ 处由旋度恒等式得到，零点无额外项，因为等式两侧都是 $L^2$。记 $e=(|n|+|k|^2)^{1/2}$。分母模至少为常数乘 $e^2$，可按 $|k|\le\omega|n|/2$ 与补集分开。于是 $T:E'\to E$ 有界，$T\nabla\cdot:L^2\to E$ 有界。

## 两个加权估计

以下空间 Fourier 变换取 $e^{-ik\cdot z}$，$\langle z\rangle=(1+|z|^2)^{1/2}$。由 Plancherel，$E_j$ 等价于对至多 $j$ 阶的波数导数取权 $e$ 的谱二范数之和。零点附近以下导数估计也给弱导数：一阶求导时可用缩小到零的圆盘截断，二阶时先对一阶结果作同样操作。对任一局部 $L^2$ 函数，截断梯度乘该函数与光滑测试的积分趋零，因为截断梯度的二范数有界而环上函数的二范数趋零。

1. 若紧支撑源 $G$ 有 $H$ 的表示，且 $\widehat G$ 在零点的所有低于 $j$ 阶导数为零，则 $TG\in E_j$，$j=1,2$。在 $|k|\ge1$ 上，$T_n$ 及前两阶导数均为 $O(e^{-2})$，源的波数导数只增加紧支撑系数的空间矩及散度乘子的导数。低频上，$\widehat G_n$ 至二阶导数受 $\sqrt{|n|}a_n$ 控制，$a\in\ell^2$，由紧支撑和 Cauchy–Schwarz 即得。Taylor 估计对第 $l\le j$ 阶再给出 $|k|^{j-l}$，恰能抵消 $\Pi$ 的导数奇性。分母倒数及其导数在此均为 $O(|n|^{-1})$，结论成立。

2. 对零时间均值张量 $f$，有
$$
 \|T\nabla\cdot f\|_{E_1}\le C\|\langle z\rangle f\|_2 .
$$
原因是 $T_n(k)k_j$ 在原点附近的一阶导数有界，乘 $e$ 后仍一致有界。如果再有 $\int f\,dz=0$，则
$$
 \|T\nabla\cdot f\|_{E_2}\le C\|\langle z\rangle^2 f\|_2 .
 \tag{3}
$$
二阶波数导数的新奇性至多为 $C/|k|$。由消失矩与 $|e^{ix}-1|\le2|x|^{1/4}$，
$$
 \|\widehat f(k)\|_{\ell^2_n}
 \le 2|k|^{1/4}\|\,|z|^{1/4} f\|_{L^1_z L^2_\theta},
$$
右端由加权范数控制，足以使奇性平方可积。

还需 (3) 的一个变体。只要求 $\langle z\rangle f,\ |z|^2\nabla f\in L^2$、零积分及上述 $1/4$ 阶绝对矩有限，也有 $T\nabla\cdot f\in E_2$。对投影和分母求两次导数仍用消失矩，求一次时用 $\nabla_k\widehat f\in L^2$。剩下的二次导数在 $k_j\widehat f$ 上，直接用 $|z|^2\nabla f\in L^2$。这些估计在原点外先按分布使用，随后由前述截断去掉原点。

## 先提取第一项

选径向光滑紧支撑函数 $\phi$，积分为一。设
$$
 c_n=\widehat H_n(0)/(in\omega),\qquad Y=\Pi(c\phi).
$$
紧支撑源估计给出 $c\in H^{1/2}$。由二维对数势或径向积分，$Y=D(c)$ 在 $\phi$ 支撑圆外成立，在有界区域光滑于空间。$G=H-L(c\phi)$ 有上述紧支撑表示且零积分。因此
$$
 v-Y=TG-T\nabla\cdot F .
$$
将 $F$ 写成 $\mathcal B(v)$，线性算子为
$$
 \mathcal B(f)=P(m\otimes f+f\otimes m+v\otimes f).
$$
这里系数 $v$ 固定为已知场。$rY\in L^4$，故 $\langle z\rangle\mathcal B(Y)\in L^2$。取 $a=1_{r>K}$，把 $\mathcal B(v-Y)$ 的内段作为已知源。则 $v-Y$ 满足右端为 $E_1$ 中已知项加上
$$
 -T\nabla\cdot(a\mathcal B(v-Y))
$$
的仿射方程。在线性部分，$E$ 和 $E_1$ 到自身的算子范数均至多为 $C(\|am\|_4+\|av\|_4)$，由乘积估计及 $E$ 嵌入即可。取 $K$ 充分大，两空间都收缩。在 $E_1$ 内求解并用 $E$ 中唯一性得到 $v-Y\in E_1$。

## 再提取第二项

现在 $F$ 具有 $L^1_z L^2_\theta$ 意义下的 $1/4$ 阶绝对矩。对含 $v-Y$ 的乘积用加权二范数、另一个因子的四范数及 $|z|^{1/4}/\langle z\rangle\in L^4$。对 $mY$ 用 $|z|^{1/4}\langle z\rangle^{-2}\in L^{4/3}$，对 $v\otimes v$ 还可直接用 $\langle z\rangle v\in L^4$。记
$$
 F^0=\int F\,dz,\qquad
 (b_j)_n=\frac{-\int z_j H_n\,dz-(F^0_n)_{\cdot j}-\delta_{1j} c_n}{in\omega}.
$$
紧支撑分布的矩按测试理解。$b_j\in H^{1/2}$，令
$$
 Q=\Pi\sum_j b_j\partial_j\phi,\quad
 G_2=H-\nabla\cdot(\phi F^0)-L(c\phi+\sum_j b_j\partial_j\phi).
$$
径向性给出 $\int z_j\phi=0$，故 $\widehat G_2$ 在零点的值和一阶导数都消失。记 $\mathcal Z f=f-\phi\int f\,dz$，有
$$
 u=v-Y-Q=TG_2-T\nabla\cdot\mathcal Z F .
$$

先看包含已知场的部分。$\langle z\rangle^2(v\otimes v)\in L^2$，并且 $Q=O(r^{-3})$（在时间二范数中），故 $\langle z\rangle^2 m\otimes Q\in L^2$。这两类项去矩后应用 (3)。对于 $m\otimes Y$ 及转置，$\langle z\rangle$ 倍属于 $L^2$，二次权乘梯度也在 $L^2$，因为远处只需控制 $\nabla m$ 及 $m/r$。因此去矩后可用 (3) 的变体。

最后只剩 $\mathcal A(u)=m\otimes u+u\otimes m$。$u$ 已知属于 $E_1$，因为 $Q\in E_1$。内段 $(1-a)\mathcal A(u)$ 去矩后满足 (3)。外段的线性部分
$$
 -T\nabla\cdot\mathcal Z(a\mathcal A(\,\cdot\,))
$$
在 $E_1$ 和 $E_2$ 上的范数均为 $O(\|am\|_4)$。加权乘积用 Hölder，去矩项用
$$
 \big\|\int a\mathcal A(f)\,dz\big\|_{L^2_\theta}
 \le 2\|am\|_4\|\langle z\rangle f\|_2\|\langle z\rangle^{-1}\|_4 .
$$
增大 $K$ 后再由两个空间中的收缩与唯一性得到 $u\in E_2$。圆外 $Q$ 正是 (1) 中的第二项，证明完成。
