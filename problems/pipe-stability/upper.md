# 能量雷诺数的有理数上界

记号沿用 [energy.md](energy.md)。取 $n=1$、$k=541/500$。`trial.json` 保存两个多项式 $A(r)$、$B(r)$ 的有理系数，按 $r$ 的升幂排列。定义

$$
 D=\frac12 A'+\frac12 B'+\frac{A}{r},\qquad W=\frac{i}{k}D.
$$

复向量场的笛卡儿分量为

$$
 \widetilde u_x+i\widetilde u_y=A(r)e^{i(2\theta+kz)},\qquad
 \widetilde u_x-i\widetilde u_y=B(r)e^{ikz},\qquad
 \widetilde u_z=W(r)e^{i(\theta+kz)}.
$$

实扰动取 $u=\operatorname{Re}\widetilde u$。

## 光滑性、无散性和边界条件

$A$ 只含 $r^{2+2j}$，$B$ 只含 $r^{2j}$，$W$ 只含 $r^{1+2j}$。因此 $A(r)e^{2i\theta}$、$B(r)$、$W(r)e^{i\theta}$ 分别是 $(x+iy)^2$、$1$、$x+iy$ 乘以 $x^2+y^2$ 的多项式。各笛卡儿分量在轴上光滑，并且在轴向上以 $2\pi/k$ 为周期。

柱坐标分量满足 $u_r=(A+B)/2$、$u_\theta=(A-B)/(2i)$，公共因子 $e^{i(\theta+kz)}$ 省略。于是

$$
 u_r'+\frac{u_r+i u_\theta}{r}=\frac12 A'+\frac12 B'+\frac{A}{r}=D,
$$

加上 $ikW$ 后为零。程序用精确有理数核对 $A(1)=B(1)=W(1)=0$，所以三个速度分量都在壁面上为零。

## 能量商

对 $f(r)$、$g(r)$，记 $\langle f,g\rangle=\operatorname{Re}\int_0^1\overline{f(r)}g(r)\,r\,dr$。复场的耗散取

$$
 E=\sum_{(f,m)\in\{(A,2),(B,0)\}}\frac12
 \int_0^1\Bigl(|f'|^2+\Bigl|\frac{mf}{r}\Bigr|^2+k^2|f|^2\Bigr)r\,dr
 +\int_0^1\Bigl(|W'|^2+\Bigl|\frac{W}{r}\Bigr|^2+k^2|W|^2\Bigr)r\,dr.
$$

$A$ 与 $B$ 的角阶不同，交叉项在角向平均后为零，所以上式等于柱坐标梯度平方的积分。程序分别按笛卡儿分量和柱坐标公式计算，两个精确有理数相等。

产生项取 $P=2\operatorname{Re}\int_0^1 \overline{u_r} W\, r^2\,dr$。取实部时，频率为 $2(\theta+kz)$ 的项在一个周期上平均为零，分子和分母出现同一个因子，故实扰动的商等于 $E/|P|$。所有被积函数都是有理多项式，$\int_0^1 r^{a+b}r\,dr=1/(a+b+2)$。因此

$$
 R_E\le\frac{E}{|P|}
 \in\bigl[81.5198126584,\ 81.5198126585\bigr].
$$

特别地，$R_E<81.52$。这个上界只依赖该试验场和精确有理数运算，不依赖下界的区间计算。

该试验场的产生项为负。反射场 $v(x,y,z)=(u_x,u_y,-u_z)(x,y,-z)$ 仍无散，壁面上为零，耗散不变，产生项变号。因此 $R>81.52$ 时，$v$ 的能量在初始时刻增加。这不表示该扰动会一直增长。

结合 [energy.md](energy.md) 的下界，全体壁面为零的光滑无散扰动满足

$$
 81.5\le R_E<81.52.
$$

下界仍是计算机辅助证明。这里的 $R_E$ 是能量雷诺数，不是谱临界雷诺数。

## 核验

在本目录运行

```text
python -I -B verify_upper.py
```

只需 Python 标准库，请保留断言。`independent_check.py` 需要 NumPy，它在笛卡儿坐标下用有限差分核对同一个商，不代替上面的精确证书。
