# 外圆两分量牵引力的完整检验

取 $R>1$，$D=\{r>R\}$，$\Gamma=\partial D$。以下给出在 $\Gamma$ 拼接内外两个解的等价检验。第一组标量矩只需要边界速度和外侧二次应力，第二组向量测试可以检出全部牵引力跳跃（压力常数除外）。两者都无需外侧压力或外侧速度的法向导数作为输入。外侧速度场本身仍需求解。

设两侧分别为光滑周期解，速度在圆上连续。外侧采用 [classical.md](classical.md) 的衰减条件，即扰动 $w=U-e_1$ 属于时空 $L^4$，速度扰动、压力及速度一阶导数在远处一致趋零，时间测度归一化。逐时间阶 $n$ 记 $u=w_n$，$F=(w\otimes w)_n$，$p$ 为压力系数，$a=n\omega$。在 $D$ 有
$$
 (ia+\partial_1-\nu\Delta)u+\nabla p+\nabla\cdot F=0,\qquad \nabla\cdot u=0.
$$
两侧都按同一方向定义 $T=p e_r-\nu\partial_r u$。下文配对为双线性。

## 显式标量矩

记 $\langle f\rangle=\pi^{-1}\int_{-\pi}^\pi f(t)\,dt$，$t$ 为极角。每个 $k\ge1$ 取 $(C,S)=(\cos kt,\sin kt)$ 或 $(\sin kt,-\cos kt)$。外侧牵引力满足
$$
\begin{aligned}
 \langle T_r C+T_t S\rangle
 &=\left\langle ia R u_r C/k-u_y S-F_{rr}C-F_{rt}S+
 \nu(k+1)(u_r C+u_t S)/R\right\rangle\\
 &\quad+\frac{k+1}{R^2}\int_R^\infty (R/r)^{k+2}
 \left\langle (F_{rr}-F_{tt})C+2F_{rt}S\right\rangle r\,dr .
\end{aligned} \tag{1}
$$
$u_y$ 是笛卡尔竖直分量。取 $h=-(R/k)(R/r)^k C$，以 $V=\nabla h=(R/r)^{k+1}(C,S)$（极坐标分量）测试。时间项由无散条件化为边界项，漂移项分部两次给出 $-\cos t\,u\cdot V+u_r\partial_1 h=-u_y S$。黏性项用 $\Delta V=0$ 和 $\partial_r V=-(k+1)V/R$。应力体积分是 $-\int_D F:\nabla^2 h$，代入极坐标 Hessian 再除以 $\pi R$ 即得。无穷远圆上的项都消失，包括 $k=1$ 时含 $h u_r$ 的项。

若体积分截在 $L\ge R$，余项模至多
$$
 \frac{\sqrt{k+1}}{\sqrt\pi R}(R/L)^{k+1}\|w\|_{L^4(r>L)}^2.
$$
这是因为角向二次型矩阵的特征值为 $\pm1$，先在实时间场上估计，再对径向权用 Cauchy–Schwarz。

## 同时检验两个分量

取任意复向量源 $f\in C_c^\infty(B_R)^2$。在全平面解
$$
 (ia-\partial_1-\nu\Delta)V+\nabla q=f,\qquad \nabla\cdot V=0
$$
用空间 Fourier 乘子（正变换指数取负号，$\rho=|\xi|$）
$$
 \widehat V=\frac{P\widehat f}{d},\quad P=I-\xi\xi^T/\rho^2,\quad
 d=\nu\rho^2+i(a-\xi_1),\qquad \widehat q=-i\xi\cdot\widehat f/\rho^2.
$$
对候选内侧牵引力 $T^-$ 计算
$$
 E(f)=\oint_\Gamma [(T^-+\cos t\,u+F e_r)\cdot V+
 \nu u\cdot\partial_r V-u_r q]\,ds +\int_D F:\nabla V .
 \tag{2}
$$
则 $E(f)=\oint_\Gamma g\cdot V\,ds$，其中 $g=T^--T^+$，$T^+$ 为外侧牵引力。外侧体积分在 $r>L$ 的误差至多 $\|w\|_{L^4(r>L)}^2\|\nabla V\|_{L^2(r>L)}$。

为证明 (2)，先在 Fourier 端用光滑低频截除 $1-\chi(\xi/\epsilon)$ 同时处理 $V,q,f$，$\chi$ 紧支撑且在零附近为一。此时测试迅速下降。在 $D$ 分部积分，法向为 $-e_r$，伴随压力项 $-\int_D u\cdot\nabla q$ 给出 $+\oint u_r q$，从而用 $T^+$ 替代 (2) 中的 $T^-$ 后结果为截除后源与 $u$ 的体积配对。该配对趋零，因为原源在盘内，删去部分的 $L^{4/3}$ 范数由卷积估计为 $O(\epsilon^{1/2})$。圆上的测试及导数一致收敛，梯度在全平面 $L^2$ 收敛。确实 $1/|d|$ 与 $\rho^2/|d|^2$ 在原点附近局部可积，即使 $a=0$，前者可用常数倍 $(|\xi_1|+\xi_2^2)^{-1}$，后者用 $1/(\nu|d|)$ 控制。

## 为什么没有漏掉切向跳跃

令 $G=g\,ds_\Gamma$，并定义
$$
 N^2=\int_{\mathbb R^2}\frac{\rho^2 |P\widehat G(-\xi)|^2}{|d|^2}\,\frac{d\xi}{(2\pi)^2}.
$$
若对所有上述源有 $|E(f)|\le b\|\nabla V\|_2$，则 $\nu N\le b$。特别地，所有 $E(f)=0$ 当且仅当 $g$ 是常数倍的 $e_r$。

证明如下。将 $\overline G$ 按 $x\mapsto(1-\delta)x$ 推入盘内，再以半径 $\delta R/2$ 的光滑单位质量非负核卷积，得到可用源 $f_\delta$。其 Fourier 变换逐点趋向 $\overline{\widehat G(-\xi)}$，并一致为 $O((1+\rho)^{-1/2})$。对光滑圆密度，此界只需在相位两个驻点各删去宽 $\rho^{-1/2}$ 的弧，余弧分部一次，端点和相位导数倒数的总变差均给出同阶界。故高频积分可用常数倍 $\rho^{-3}$ 控制，低频用上节估计。由支配收敛，
$$
 \|\nabla V_\delta\|_2\to N,\qquad
 \operatorname{Re} E(f_\delta)\to
 \operatorname{Re}\int\frac{|P\widehat G(-\xi)|^2}{d}\,\frac{d\xi}{(2\pi)^2}
 =\nu N^2 .
$$
于是得到所述界。对任意紧支撑光滑流函数 $\psi$，令 $Z=(\partial_y\psi,-\partial_x\psi)$。由 Fourier 配对和 Cauchy–Schwarz，
$$
 |\oint_\Gamma g\cdot Z\,ds|
 \le N\left(\nu^2\|\Delta\psi\|_2^2+\|ia\psi-\partial_1\psi\|_2^2\right)^{1/2}.
$$
$\psi$ 与 $\partial_r\psi$ 在圆上的迹可独立任取（在窄环用径向一次式乘截断）。故 $N=0$ 强制 $g_t=0$ 且 $g_r$ 为常数。反向由 $V$ 无散立即成立。

逐阶消去这个压力常数后，两侧弱式的界面积分相消，对流通量因速度连续也相消。因而在两侧方程、壁面及远场条件已满足的前提下，(2) 全部为零等价于完整拼接。若只知道有限个源的残差，不能直接推出对全部源的 $b$，也不能据此判定轨道存在。
