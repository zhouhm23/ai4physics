# 圆管 Poiseuille 流轴对称扰动的能量稳定阈值

## 问题与结果

记号与 [energy.md](energy.md) 相同。圆管半径和中心速度均为一，基流 $U=(1-r^2)e_z$，体元取 $r\,dr\,d\theta\,dz$。能量商为

$$
 R_E=\inf\frac{\int|\nabla u|^2}{\bigl|2\int r\,u_r u_z\bigr|},
$$

下确界取遍壁面为零、光滑、无散，并且产生项不为零的扰动。

**定理。** 对 Fourier 展开中只有轴对称分量的上述扰动，

$$
 R_E\ge 150.
$$

[energy.md](energy.md) 已给出不含轴对称分量的扰动满足 $R_E\ge 81.5$。梯度能量与产生项按 Fourier 模态相加，产生项的绝对值不超过各部分产生项绝对值之和。因此全体这类扰动满足 $R_E\ge 81.5$。能量等式对线性扰动和非线性扰动相同，因为无散且壁面为零时 $\int u\cdot(u\cdot\nabla)u=0$。故 $R<81.5$ 时

$$
 \frac{d}{dt}\frac12\int|u|^2
 \le-\Bigl(\frac1R-\frac2{163}\Bigr)\int|\nabla u|^2.
$$

这是能量方法的充分阈值，不是谱临界雷诺数。150 与 81.5 都不是已证明的最优常数，也不给出转捩振幅。显式试验场给出全体扰动的上界 $R_E<81.52$，见 [upper.md](upper.md)。原 [显式稳定区](APPROACHES.md) 在其适用范围内的谱结论继续成立。

## 环向速度

对轴向周期的光滑场，

$$
 \int|\nabla u|^2\,dV
 =\int|\operatorname{curl} u|^2\,dV+\int(\operatorname{div} u)^2\,dV.
$$

差是散度 $\partial_j(u_k\partial_k u_j-u_j\partial_k u_k)$。壁面上 $u=0$，该边界积分为零；轴向两端由周期性抵消。无散时梯度能量等于涡量平方积分。

$n=0$ 时

$$
 \omega_r=-\partial_z u_\theta,\qquad
 \omega_\theta=\partial_z u_r-\partial_r u_z,\qquad
 \omega_z=\frac1r\partial_r(r u_\theta).
$$

环向部分只含 $u_\theta$，子午部分只含 $u_r,u_z$。连续性 $ \partial_r(r u_r)+r\partial_z u_z=0$ 不含 $u_\theta$。产生项也不含 $u_\theta$。把 $u_\theta$ 置零不破坏无散条件和壁面条件，不改变产生项，并且不增大梯度能量。因此轴对称下确界只需在 $u_\theta=0$ 的子午场上考虑。

## $k=0$ 与大波数

$n=0$ 且轴向波数 $k=0$ 时，连续性给出 $(r u_r)'=0$。轴上正则要求 $r u_r$ 在 $r=0$ 为零，故 $u_r=0$，产生项为零。这类模态不进入商的下确界。

体积元中 $r\le 1$，故 $|2\int r u_r u_z|\le\int|u|^2$。纯轴向波数满足 $\int|\nabla u|^2\ge k^2\int|u|^2$，从而 $R_E\ge k^2$。$13^2=169>150$，所以 $|k|\ge 13$ 时 $R_E\ge 169>150$。下面只需排除 $0<|k|\le 13$ 且 $|p|\le 150$ 的正则壁面解。

## 模态方程与轴上展开

固定 $k\neq 0$。与 energy.md 相同，该模态空间上的商达到下确界。极小元满足

$$
 \Delta u+p\bigl(r u_z e_r+r u_r e_z\bigr)=\nabla\pi,
 \qquad \operatorname{div} u=0,
$$

壁面速度为零。取试验场为解本身，$p$ 等于带符号的商。因此若 $|p|\le 150$ 时不存在满足壁面条件的非零正则解，该模态的商大于 150。

$n=0$、$u_\theta=0$ 时，

$$
 u_r'+\frac{u_r}r+ik u_z=0,
$$

$$
 u_r''+\frac{u_r'}r-\frac{u_r}{r^2}-k^2 u_r+p r u_z=\pi',
$$

$$
 u_z''+\frac{u_z'}r-k^2 u_z+p r u_r=ik\pi.
$$

正则解可写成

$$
 u_r=\sum_{j\ge0}U_j r^{2j+1},\qquad
 u_z=\sum_{j\ge0}W_j r^{2j},\qquad
 \pi=\sum_{j\ge0}P_j r^{2j}.
$$

自由参数是 $W_0$ 与 $P_0$。连续性给出

$$
 U_j=-\frac{ik W_j}{2(j+1)}.
$$

轴向动量在 $r^{2j}$ 上给出

$$
 4(j+1)^2 W_{j+1}-k^2 W_j+p U_{j-1}=ik P_j,
$$

其中 $j=0$ 时没有 $pU$ 项，因为 $r u_r$ 从 $r^2$ 开始。径向动量在 $r^{2j-1}$ 上，对 $j\ge 1$ 给出

$$
 2j P_j=4j(j+1)U_j-k^2 U_{j-1}+p W_{j-1}.
$$

$j=0$ 的径向式自动成立：$u_r=U_0 r+\cdots$ 使 $u_r'/r$ 与 $u_r/r^2$ 的 $r^{-1}$ 项抵消。壁面条件是 $u_r(1)=u_z(1)=0$。两个自由参数给出两个正则解，射击矩阵是二阶。

## $k=0$ 处的归一化

原始参数 $(W_0,P_0)=(1,0)$ 与 $(0,1)$ 的壁面行列式在 $k=0$ 恒为零。原因是 $k=0$ 时 $U_j=0$，轴向递推又给出 $W_j=0$（$j\ge 1$），速度不依赖 $P_0$。这不是能量本征函数。$k=0$ 本身已由上一节排除。

归一化如下。

- 解 A：$(W_0,P_0)=(1,0)$，使用 $\hat u_r=u_r/k$，以及 $u_z$、$\pi$。
- 解 B：$(W_0,P_0)=(0,1)$，使用 $\hat u_r=u_r/k^2$、$\hat u_z=u_z/k$，以及 $\pi$。

由 $U_j=-ik W_j/(2(j+1))$，这些商在 $k=0$ 有极限。归一化系数满足

$$
 \hat U_j=-\frac{i\hat W_j}{2(j+1)},
$$

其中解 A 的 $\hat W_j=W_j$，解 B 的 $\hat W_j=W_j/k$。解 A 的递推是

$$
 4(j+1)^2 W_{j+1}=k^2 W_j-pk\hat U_{j-1}+ik P_j,
$$

$$
 2j P_j=k\bigl(4j(j+1)\hat U_j-k^2\hat U_{j-1}\bigr)+p W_{j-1}.
$$

解 B 的递推是

$$
 4(j+1)^2\hat W_{j+1}=k^2\hat W_j-pk\hat U_{j-1}+i P_j,
$$

$$
 2j P_j=k^2\bigl(4j(j+1)\hat U_j-k^2\hat U_{j-1}\bigr)+pk\hat W_{j-1}.
$$

二者对 $k$ 都是多项式，计算中不除以 $k$。

解 A 满足

$$
 \hat u_r'+\frac{\hat u_r}r+i u_z=0,\qquad
 k\,\Delta\hat u_r+p r u_z=\pi',\qquad
 \Delta u_z+p r k\hat u_r=ik\pi.
$$

解 B 满足

$$
 \hat u_r'+\frac{\hat u_r}r+i\hat u_z=0,\qquad
 k^2\Delta\hat u_r+p r k\hat u_z=\pi',\qquad
 \Delta\hat u_z+p r k\hat u_r=i\pi.
$$

轴向分量的 $\Delta$ 是 $\partial_{rr}+r^{-1}\partial_r-k^2$。径向分量还要再减去 $r^{-2}$ 倍的径向速度。归一化射击矩阵的两列是壁面值 $(\hat u_r^A(1),u_z^A(1))$ 与 $(\hat u_r^B(1),\hat u_z^B(1))$，行列式记为 $D(k,p)$。

对 $k\neq 0$，原始两列是 $(k\hat u_r^A,u_z^A)$ 与 $(k^2\hat u_r^B,k\hat u_z^B)$，故原始行列式等于 $k^2 D$。于是 $D=0$ 当且仅当存在满足壁面条件的非零正则解。$k=0$、$p=0$ 时两列是 $(-i/2,1)$ 与 $(1/16,i/4)$，故 $D=1/16$。`axisym.py` 在该点给出的区间包含 $1/16$。

## 对称

设 $(u_r,u_z,\pi)$ 是波数 $k$、参数 $p$ 的解。全部取复共轭，并把波数改成 $-k$，连续性与两个动量方程仍成立，因为共轭把 $ik$ 变成 $-ik$，而 $k^2$ 不变。实初始参数给出的壁面值随之共轭，行列式是否为零不变。

再取 $(u_r,-u_z,\pi)$，并同时改号 $k$ 与 $p$。连续性中 $ik u_z$ 不变。径向式中 $p u_z$ 与 $k^2$ 都不变。轴向式两端同时变号。壁面零条件保持。两者合起来，$k$ 改号或 $p$ 改号都不改变是否存在非零壁面解。对 $k\neq 0$，这等价于 $D$ 是否为零。于是只需检查 $0\le k\le 13$ 与 $0\le p\le 150$。覆盖包含 $k=0$，但 $k=0$ 的排除不依赖 $D$。

## 区间证书

`axisym.py` 沿用 `energy.py` 的参数 Taylor 模型。状态是五维 $(\hat u_r,\hat u_r',u_z,u_z',\pi)$ 或解 B 的对应变量。级数在 $r=1/2$ 处截断到 $j\le 36$。对 $|k|\le k_{\max}$、$|p|\le p_{\max}$，同一递推的绝对值上界算出余项并加入状态。该余项的归纳上界见 [remainder.md](remainder.md)，不依赖相邻系数比单调。比较程序核对这些归纳上界不超过原程序加入的余项。覆盖所用的参数范围内，函数值余项小于 $10^{-18}$，导数值余项小于 $10^{-16}$。

径向积分从 $r=1/2$ 走到 $r=1$，步长 $1/25$。每一步在半径为四倍步长的复圆盘上用 Lipschitz 界给出粗上界。解 A 与解 B 的方程不同，Lipschitz 界分别按无穷范数计算。记状态的无穷范数为 $\|y\|$。由连续性，

$$
 |\hat u_r''|\le\frac{|\hat u_r'|}r+\frac{|\hat u_r|}{r^2}+|\hat u_z'|,
$$

解 A 在这里把 $\hat u_z$ 换成 $u_z$。解 A 的轴向导数满足

$$
 |u_z''|\le |k|\,|\pi|+|p| r |k|\,|\hat u_r|+\frac{|u_z'|}r+k^2|u_z|,
$$

压力导数满足 $|\pi'|\le |k|\,|\Delta\hat u_r|+|p| r |u_z|$。解 B 的对应式是

$$
 |\hat u_z''|\le |\pi|+|p| r |k|\,|\hat u_r|+\frac{|\hat u_z'|}r+k^2|\hat u_z|,
$$

以及 $|\pi'|\le k^2|\Delta\hat u_r|+|p| r |k|\,|\hat u_z|$。程序在圆盘所在的半径区间上，把 $1/r$ 换成最大的 $1/r_{\min}$，把 $r$ 换成 $r_{\max}$，得到系数和的上界。该界在圆盘不碰到 $r=0$ 时使用。

随后用径向 Taylor 多项式收紧粗上界，再用外圆盘上的 Cauchy 估计控制步长终点的截断误差。解 B 的 Lipschitz 上界可以很大，粗上界因而很大；收紧迭代至多做 400 次，使该上界降到多项式和的附近。两列壁面值组成 $D$ 的 Taylor 模型。程序在参数增量矩形上对多项式作区间求值；若模的下界仍大于余项半径，则此块不含零点。否则二分。初值矩形半宽为 $1/4$ 与 $1$，共 1950 个，覆盖 $[0,13]\times[0,150]$。若半宽已小于 $10^{-3}$ 而仍不能排除零点，程序失败。

抽查只核对方程和归一化，不代替覆盖。$k=3.84$、$p=180.7$ 处 $|D|$ 小于 $10^{-3}$；同一波数、$p=150$ 处 $|D|$ 大于 $0.1$。把 $k=3.8$、$p=150$ 的符号改掉后，$|D|$ 的区间与原值重合。

## 核验

在本目录运行

```text
python -B axisym.py
```

需要 Python 3 与 `python-flint`，并与 `energy.py` 放在同一目录。本次环境为 Python 3.12.3 与 python-flint 0.9.0，球精度 128 位。请保留断言。覆盖使用至多四个进程，每检查完一个矩形打印一行。`python -B axisym.py 40` 只检查前 40 个矩形，不打印阈值结论。解析不等式 $13^2>150$ 由同一脚本核对。

本次运行检查了全部 1950 个初值矩形，全部排除零点，没有矩形需要二分。连同 $k=0$ 的解析排除和 $|k|\ge 13$ 的下界，得到轴对称定理。进度记录在 `PROGRESS.md`。
