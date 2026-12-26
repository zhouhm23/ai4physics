# 二阶平均尾流及其外段残差

对 [exterior.md](exterior.md) 中的中心场，设竖直平均力为零，水平力参数 $|d|\le1.4$，$\nu=1/50$。本页给出一个定常外段，消去 [wake.md](wake.md) 的热核自对流在水平方向的首项。在 $r>R\ge10^4$，扰动 $w$ 及选定压力 $p$ 满足
$$
 f=\partial_x w-\nu\Delta w+(w\cdot\nabla)w+\nabla p
 =\nabla\cdot S,\qquad
 \|S\|_2<128R^{-3/4},\quad \|S_{\cdot 2}\|_{5/3}<27 R^{-21/20}.
$$
相比之下，直接把热核平方放在第一列的二范数为 $\Theta(R^{-1/4})$（非零 $d$，以 $y/\sqrt x$ 换元）。这是对所构造外段的估计，不假设真实解已具有二阶展开。截断 $S$ 时还须处理圆上的通量。这里没有估计内区残差，也没有证明存在性。

## 无散构造

写 $b=2\sqrt\nu$，$s=x^{-1/2}$，$z=ys/b$，$G=e^{-z^2}$，$E=\operatorname{erf}z$，后三个变量及 $s$ 只在 $x>0$ 使用。令
$$
 A=\frac{d^2}{4\sqrt{2\pi\nu}},\qquad
 J=-A\operatorname{erf}(\sqrt2z)+\frac{A}{\sqrt2}G E,\qquad
 \phi=\operatorname{Re}(x+iy)^{-1/2}
$$
其中复幂取主支。对 [wake.md](wake.md) 的未截断水平力流函数 $\Psi_1$ 加一项，取
$$
 w=(\partial_y,-\partial_x)(d\Psi_1+\Psi),\quad
 \Psi=\begin{cases}
 s(J+AE)-A\phi E,&x>0,\\
 -A\operatorname{Im}(-x-iy)^{-1/2},&x\le0.
 \end{cases}
$$
两式在 $x=0,y\ne0$ 光滑衔接，因为 $J+AE$ 快速下降，$E$ 与 $\operatorname{sgn}y$ 的差亦然，且 $\operatorname{sgn}(y)\phi$ 是 $\operatorname{Im}(-x-iy)^{-1/2}$ 的局部延拓。单值流函数保证无散和每圆零净通量。二阶速度在远处属于 $H^1$，由以下分解中的 $O(r^{-3/2})$ 势流修正和局域于 $|y|\lesssim\sqrt x$ 的 $O(x^{-1})$ 高斯项及其导数即得。可将 $\Psi$ 乘内侧截断加入中心场，保留壁面条件。

设 $P_0=-d(x,y)/(2\pi r^2)$，在 $x>0$ 令 $P=P_0-AE(\phi_y,-\phi_x)$，在 $x\le0$ 取 $P=w$。选压力 $p=-P_1-|P|^2/2$。左半面 $P$ 无旋调和，故 $f=0$。右侧记 $D=s-\phi$，直接求导得
$$
\begin{aligned}
 w&=P+(H+B+U,K+V+W),\\
 H&=dsG/(b\sqrt\pi),\qquad K=Hys^2/2,\\
 B&=s^2J'/b,\qquad V=s^3(J+AE+zJ')/2,\\
 U&=ADs E'/b,\qquad W=ADs^2 z E'/2 .
\end{aligned}
$$
$H,K$ 满足热方程 $(\partial_x-\nu\partial_y^2)h=0$。由
$J'+2zJ=-2A(z\operatorname{erf}(\sqrt2z)+e^{-2z^2}/\sqrt{2\pi})$
可得
$$
 (\partial_x-\nu\partial_y^2)B
 =-\frac{s^4}{4b}(J'''+2zJ''+4J')
 =\frac{H^2}{2x}=-(H\partial_x+K\partial_y)H .
$$
这一步需要保留热核的竖直速度。

## 逐项上界

运行 [tail2.py](tail2.py) 可复核常数。以下说明程序中各个多项式的含义。从这里起多项式变量 $z$ 取原变量的绝对值。所有局域量的上界都省去公因子 $G$，两个局域量相乘时用 $G^2\le G$。五元组按值、$x,y,xx,yy$ 导数排列。对 $s^m h(z)$ 用 $|h|,|h'|,|h''|$ 的界代入 profile，使用 $z_x=-s^2z/2$（有符号变量），$z_y=s/b<4s$。product 逐项用乘积法则。具体有

* $J'=-\sqrt2 A(G^2/\sqrt\pi+zGE)$。对括号内两项求至二阶导，用 $|E|\le1$，$|E'|\le1.13G$，$|z|G\le1$（J3 最后一项）。又 $|J+AE|\le2AG$，因为 $\operatorname{erfc}(|z|)\le G$（在尾积分中平移）。由此得到 J1 到 J3 以及 V0 到 V2。$|d|/(b\sqrt\pi)<3$，$b<.3$。
* $D$ 不省略高斯因子，直接用 $\phi$ 的 $y$ 向 Taylor 界。对 $j=0,1,2$，$|\partial_x^j D|\le y^2(1/2)_{j+2}s^{5+2j}/2$，括号表示上升阶乘。另有 $|D_y|\le 3|y|s^5/4$，$|D_{yy}|\le3s^5/4$。
* $P$ 和一阶导数均不省略高斯因子。p、q 分别控制两个分量，px、py 各自同时控制两个分量的相应导数。用 $|\nabla\phi|\le s^3/2$，$|\phi_y|\le .225s^4 z$，各二阶导模不超过 $.75s^5$，径向场一阶导模不超过 $.224s^4$。$\zeta=\partial_xP_2-\partial_y P_1=A\nabla E\cdot\nabla\phi$ 与 $\Delta P$ 都含高斯因子，其界由 curl 和 lap 给出，利用 $\phi$ 调和。
* 设 $(u,v)=w-P$。压力抵消后，纯 $P$ 项为 $(-P_2,1+P_1)\zeta-\nu\Delta P$。再加 $(u\partial_x+v\partial_y)P$，以及 $(\partial_x-\nu\Delta+w\cdot\nabla)(u,v)$。最后一项按上节热方程和二次抵消式删除已相消部分。代码 j、l 分别为 $B+U,V+W$ 的界。两个分量绝对值界相加给出 $|f|\le G\sum c_{jk}s^j z^k$，精确有理运算验证 $j\ge5$ 且系数非负。

## 径向积分

对 $r\ge L^2$，取 $L=100$。由 $r\le x+|y|$ 得 $s\sqrt r\le1+.3z/L$。所以
$$
 |f|\le r^{-5/2}G\,Q(z),\qquad
 Q=\sum c_{jk}L^{5-j}(1+.3z/L)^jz^k .
$$
第一象限内 $z=\sqrt r\sin t/(b\sqrt{\cos t})$，$dz/dt\ge\sqrt r/b$，$\sin t\le bz/\sqrt r$。积分两个半象限，按 $\int_0^\infty z^m e^{-2z^2}dz=\Gamma((m+1)/2)2^{-(m+3)/2}$ 用球算术得
$$
 \|f(r,\cdot)\|_{L^2(dt)}<117r^{-11/4},\qquad
 \|f(r,\cdot)\sin t\|_{L^2(dt)}<38r^{-13/4}.
$$
取 $S=-r^{-1}(\int_r^\infty \rho f(\rho,t)\,d\rho)\otimes e_r$。逐行求散度即得 $f$。两角向范数相应变为 $156r^{-7/4}$ 与 $(38\cdot4/5)r^{-9/4}$ 的上界。前者按 $r\,dr$ 积分平方，后者先以 $(2\pi)^{1/10}$ 转角向 $L^{5/3}$ 再作径向积分，得到开头的常数。
