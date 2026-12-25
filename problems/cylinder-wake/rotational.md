# 下游振荡尾流的首个非势流项

## 结论

在 [multipole.md](multipole.md) 的假设下，进一步要求圆外平均方程成立，且平均扰动具有 [wake.md](wake.md) 的分解
$$
 m=W+h,\qquad W=dW_1+d'W_2,\quad h\in H^1 .
$$
包括满足该文假设的完整解，以及 [lift.md](lift.md) 的辅助解。记 $\mathcal I$ 为零均值时间函数上 $\omega\partial_\theta$ 的逆，$c_y$ 为前文偶极系数 $c$ 的竖直分量。写
$$
 A(\theta)=\frac{d}{2\pi}\mathcal I c_y,\qquad
 H(x,y)=(4\pi\nu x)^{-1/2}e^{-y^2/(4\nu x)}\quad (x>0).
$$
在下游条带 $S_s=\{s<x<2s\}$ 上有
$$
 v=D(c)+\sum_j\partial_j D(b_j)
       +e_1 A(\theta)x^{-2}H_y(x,y)+O_{L^2}(s^{-19/8}).
 \tag{1}
$$
二范数对空间与全部时间取，时间测度归一化。新项二范数量级为 $s^{-9/4}$，在 $A\ne0$ 时不能并入余项。其系数只取决于平均水平力和各阶竖直力。这里的力对辅助解仍按固定延拓理解。

以下证明用圆环 $C_s=\{s<r<2s\}$，可将其扩大到固定倍数。记 $O_s(s^{-\beta})$ 表示在该环上时空二范数为 $O(s^{-\beta})$。$E$ 的局部范数用 [multipole.md](multipole.md) 的被积式限制在环内。各式中的常数可依赖给定场。

## 平均余项的局部能量

先证
$$
 \|\nabla h\|_{L^2(C_s)}=O(s^{-3/8}).
$$
由热核积分和前文展开，$\|m\|_{L^2(C_s)}=O(s^{1/4})$，$|\nabla W|\le C/s$，$\partial_xK=O_s(s^{-3/4})$（$K$ 见 [far.md](far.md)），且 $\|v\|_{L^4(C_s\times\mathbb T)}=O(s^{-3/2})$。最后一式对两项势流直接成立，对 $E_2$ 余项用 $E$ 嵌入得到 $O(s^{-2})$。

在扩大环上取光滑截断 $\eta$，环内为一，第 $j$ 阶导数为 $O(s^{-j})$。用 $h=\nabla^\perp\psi$，扣去扩大环上的流函数平均值，以 $\nabla^\perp(\eta^2\psi)=\eta^2h+p$ 测试。流函数因全平面无散而单值。由 Poincaré，
$\|p\|_2+s\|\nabla p\|_2\le C\|h\|_{L^2(\text{扩大环})}$。测试可在扩大环内光滑逼近。除梯度外，平均方程为
$$
 (\partial_x-\nu\Delta)h+(m\cdot\nabla)m
   =\nu d\,\partial_x^2 K-\nabla\cdot[v\otimes v]_0 .
$$
与 $p$ 配对时对输运和应力分部积分，由全域 $\nabla h,m\otimes m\in L^2$，所有项为 $O(s^{-1})$。与 $\eta^2 h$ 配对，黏性截断项、匀流项以及 $(m\cdot\nabla)h$ 的贡献除主能量外也为 $O(s^{-1})$，后者用 $\int |m||h|^2<\infty$。剩下 $(m\cdot\nabla)W$ 的配对至多为 $Cs^{-1}s^{1/4}$，热核项移一次导数后为 $O(s^{-3/4})$，振荡应力项为 $O(s^{-3})$。即得所需估计。

## 逐环的线性估计

沿用前文 $T=L^{-1}\Pi$。对 $2<\beta<3$，记 $B_\beta$ 为 $L^2$ 加上所有 $s=2^j,\ j\ge0$ 的 $s^\beta$ 倍环上二范数的上确界，$E(\beta)$ 用 $E$ 作同样定义。用光滑扩大环截断及 $E$ 嵌入可将 $E(\beta)$ 的估计用于局部四范数。

下面两个映射有界：
$$
 T:f\in B_\beta\mapsto E(\beta)\quad
 (\int f=\int z_j f=0),\qquad
 T\nabla\cdot:g\in B_\beta\mapsto E(\beta)\quad(\int g=0).
 \tag{2}
$$
矩均为空间积分。说明常数不依赖时间截断。两个乘子的输出连同空间一阶导数和时间半阶导数在全域二范数上有界。其卷积核在 $|z|\ge1$ 的第 $l\le2$ 阶空间导数按时间 $\ell^2$ 算子范数分别至多为
$C|z|^{-2-l}$ 和 $C|z|^{-3-l}$。事实上在波数半径 $\lambda$ 的二进环上，任意 $j$ 阶乘子导数界在 $\lambda\le1$ 依次为 $C_j\lambda^{-j},C_j\lambda^{1-j}$，在 $\lambda>1$ 均至多为 $C_j\lambda^{-j}$。这是由前文分母下界及求导直接得到的逐阶一致界。乘光滑环分解、缩放并作八次分部积分，核导数界为对应零阶界乘 $C\lambda^{2+l}(1+\lambda|z|)^{-8}$，求和即得。

输入在 $r\ge s/2$ 的部分直接用全域估计。内侧部分对核作一次 Taylor 展开（第二个映射只取常数），被消去的矩换为外侧矩。外侧 $l=0,1$ 阶绝对矩以时间二范数计至多为 $Cs^{1+l-\beta}$，内侧二阶绝对矩至多为 $Cs^{3-\beta}$。乘上核界和环面积平方根 $O(s)$ 即得 (2)，第二个映射的 Taylor 余项只需内侧一阶绝对矩有界。小环直接用全域估计。这也证明对 $\mathcal Z g=g-\phi\int g$，$T\nabla\cdot\mathcal Z$ 可作用于一般 $B_\beta$ 输入。

## 提取下游项

沿用前文 $Y,Q,u,G_2$。取平滑 $\chi(x)$ 在 $x<1$ 为零，在 $x>2$ 为一。令
$$
 Z=A\nabla^\perp(\chi x^{-2}H-a\phi),\qquad
 a=\int\chi x^{-2}H .
$$
流函数零积分且可积，$Z$ 的零、一阶空间矩都为零（用扩大截断分部积分，或直接用高斯积分）。$LZ$ 同样如此。$Z$ 在环上水平分量为 $O_s(s^{-9/4})$，竖直分量、空间一阶及二阶导数均为 $O_s(s^{-11/4})$ 或更小。这里 $A\in H^{3/2}$。以下固定 $\beta=19/8$。

设 $\mathcal A(f)=m\otimes f+f\otimes m$。关键抵消为
$$
 f=LZ+\nabla\cdot\mathcal Z\mathcal A(Y)\in B_\beta .
$$
在大环上，$(m\cdot\nabla)Y=O_s(s^{-11/4})$，$(Y\cdot\nabla)h=O_s(s^{-19/8})$。在 $(Y\cdot\nabla)W$ 中，径向及环量势流导数贡献为 $O_s(s^{-3})$，热核的 $\partial_x H,\nabla K_2$ 贡献为 $O_s(s^{-11/4})$。只剩
$$
 d Y_2 H_y e_1=-\frac{d(c_y)}{2\pi x^2}H_y e_1+O_s(s^{-11/4})
$$
（右端主项按 $\chi$ 截断）。因 $x\ge r/2$ 时偶极场与轴上值的差至多为 $C|c||y|s^{-3}$，乘 $|y|$ 在高斯积分中只损失 $s^{1/2}$；其余区域指数小。该项恰被 $Z$ 的水平时间导数抵消。局部平方可积性由 $h\in H^1$ 和时间系数可积性得到。$f$ 的零阶与一阶矩也消失，散度项可用 $\mathcal Z\mathcal A(Y)$ 的可积性及零积分在扩大截断下验证。因此 $Tf\in E(\beta)$。

写 $w=u-Z$。由前文方程
$$
 w=TG_2-Tf-T\nabla\cdot\mathcal Z
 \big(P(v\otimes v)+\mathcal A(Q+Z)+\mathcal A(w)\big).
$$
$TG_2\in E(\beta)$：在紧支撑外用 (2) 的核展开证明，细节如下。将 $G_2$ 写成前文紧支撑的 $A_0+\nabla\cdot B_0+|\partial_\theta|^{1/2} C_0$，对第一和第三项在核中保留一次多项式，对第二项保留常数。额外时间半导数乘在 $T$ 的核上仍满足同一远处导数界，因 $|n|\lesssim e^2$，高波数最多多一阶，可再多作两次分部积分。所有保留项合计为零，正是 $G_2$ 的前两级矩条件。剩余核为 $O(r^{-4})$，故环上能量范数为 $O(s^{-3})$。

其余已知张量均在 $B_\beta$：振荡平方为 $O_s(s^{-3})$，$Q,Z$ 的时间二范数逐点为 $O(s^{-3})$，可乘 $\|m\|_{L^2(C_s)}$。把 $\mathcal A(w)$ 在固定大圆中的部分也作为已知项。余下外段线性算子在 $E(\beta)$ 的范数至多为常数乘 $m$ 的外段四范数，由 (2) 和局部嵌入得到。在 $E_1$ 中同样成立，见前文。因 $w\in E_1$ 且 $E(\beta)\subset E_1$，取圆充分大后由两次收缩的唯一性知 $w\in E(\beta)$。对 $r>s$ 的环界平方求和即得 (1)。

## 精确的余项阶与涡量

记 $u=v-Y-Q$。对任意时间阶分别有
$$
 \lim_{s\to\infty}s^{9/4}\|u_n\|_{L^2(S_s)}
 =|A_n|\left(\frac{1-2^{-9/2}}{(9/2)\,4\nu\sqrt{8\pi\nu}}\right)^{1/2}.
$$
这是因为 $\int |H_y|^2dy=(4\nu x)^{-1}(8\pi\nu x)^{-1/2}$。因此若 $A_n\ne0$，则 $r^\gamma u_n$ 在远处平方可积当且仅当 $\gamma<9/4$，上界用逐环估计，下界用互不相交的条带。这给出了减去前两项势流后精确的平方可积权重门槛。

对 $\zeta_n=\partial_x(v_n)_2-\partial_y(v_n)_1$，在 $1<X<2,\ \eta\in\mathbb R$ 上按分布有
$$
 s^{7/2}\zeta_n(sX,\sqrt s\,\eta)
 \longrightarrow -A_n X^{-2} H_{\eta\eta}(X,\eta).
$$
因为势流旋度为零，$s^3 u_n(sX,\sqrt s\,\eta)$ 由 (1) 强二范数收敛到 $e_1 A_n X^{-2}H_\eta$，纵向导数还多一个 $s^{-1/2}$。由二范数对偶性及高斯积分，
$$
 \liminf_{s\to\infty}s^{11/4}\|\zeta_n\|_{L^2(S_s)}
 \ge |A_n|\left(\frac{3(1-2^{-11/2})}{(11/2)\,16\nu^2\sqrt{8\pi\nu}}\right)^{1/2}.
$$
对已验证的辅助系统，$|d|>1.32167557,\ |(d_1)_y|>.15707563,\ \omega<.511$，故 $|A_1|=|d(d_1)_y|/(2\pi\omega^2)>.126$。取 $\nu=.02$，两个极限或下极限分别大于 .24 和 1.36。于是该场的第一谐波在任意充分远的下游条带上仍有非零涡量。该论断没有给出起算条带的显式距离，也未消除内区低模残差。
