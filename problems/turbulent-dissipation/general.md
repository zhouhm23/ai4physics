# 一般体力的应变范数与投影非线性界

沿用 [APPROACHES.md](APPROACHES.md) 的记号、假设与平均动量方程。仍取测试场 \(\psi=\phi\)，因而黏性项不超过 \(D/R\)。记

\[
S=\frac12\bigl(\nabla\phi+(\nabla\phi)^T\bigr),\qquad
A=\frac12\bigl(\nabla\phi-(\nabla\phi)^T\bigr),
\]

以及

\[
G_S=\|S\|_{\infty,F},\qquad G_A=\|A\|_{\infty,F},\qquad
N_\phi=\|\mathbb P(\phi\cdot\nabla)\phi\|_2,
\]

其中 \(\mathbb P\) 为环面上的 Leray 投影。对称部分无迹，且 \(G_S\le G\)、\(G_A\le G\)。因为 \(\langle\phi\cdot(\phi\cdot\nabla)\phi\rangle=0\) 且 \(\phi\) 无散，有 \(N_\phi\le\|(\phi\cdot\nabla)\phi\|_2\le G\)。

原文第一、第二项的系数分别是 \(\sqrt6-2\) 与 \(2\sqrt2/9\)，二者都乘在 \(G\) 上。下面不改这两个系数本身，而是改用更小的形状量：梯度体力把 \(G\) 换成 \(G_S\)；一般体力再用 \(N_\phi\) 或 \(G_A\) 控制交叉项。对每一个具体的 \(\phi\)，新界与原界取较小者。

## 梯度体力：反对称部分不进入二次型

设 \((\phi\cdot\nabla)\phi\) 为梯度场。写 \(u=a\phi+v\)，则 \(\langle v\cdot\phi\rangle=0\)、\(\langle|v|^2\rangle=1-a^2\)，且

\[
\langle u\cdot(u\cdot\nabla)\phi\rangle=\langle v\cdot(v\cdot\nabla)\phi\rangle=\langle v\cdot S v\rangle.
\]

对三维无迹对称张量，

\[
|n\cdot S n|\le\sqrt{\frac23}\,|S|_F\,|n|^2.
\]

等号在特征值为 \((2,-1,-1)\) 的倍数且 \(n\) 沿第一特征方向时取得，因此常数 \(\sqrt{2/3}\) 不能再降。于是

\[
\bigl|\langle v\cdot S v\rangle\bigr|\le\sqrt{\frac23}\,G_S(1-a^2),
\]

\[
Fa\le\sqrt{\frac23}\,G_S\,a(1-a^2)+\frac D R.
\]

由 \(\max_{0\le a\le1}a(1-a^2)=2/(3\sqrt3)\) 得到

\[
\boxed{\beta\le\frac{2\sqrt2}9\,G_S+\frac D R.}
\]

当 \(G_S<G\) 时，此界严格小于原文第二项。剪切场 \(\phi=\sqrt2\,(\sin y,0,0)\) 满足梯度条件，且 \(G=\sqrt2\)、\(G_S=1\)，因而高雷诺数系数由 \((2\sqrt2/9)\sqrt2=4/9\) 降为 \(2\sqrt2/9\)。

ABC 场几乎处处 \(|S|_F=G\)，这一替换对它几乎没有收益；ABC 的进一步下降仍依赖原文第三项的专用测试场。

## 一般体力的交叉项分解

对任意无散 \(\phi\)，同样写 \(u=a\phi+v\)。利用 \(\langle\phi\cdot(v\cdot\nabla)\phi\rangle=0\) 与 \(\langle\phi\cdot(\phi\cdot\nabla)\phi\rangle=0\)，

\[
\langle u\cdot(u\cdot\nabla)\phi\rangle
=a\langle v\cdot(\phi\cdot\nabla)\phi\rangle+\langle v\cdot S v\rangle.
\]

二次型仍满足 \(\lvert\langle v\cdot S v\rangle\rvert\le\sqrt{2/3}\,G_S(1-a^2)\)。又因 \(v\) 无散，

\[
\bigl|\langle v\cdot(\phi\cdot\nabla)\phi\rangle\bigr|
=\bigl|\langle v\cdot\mathbb P(\phi\cdot\nabla)\phi\rangle\bigr|
\le N_\phi\sqrt{1-a^2}.
\]

因此

\[
Fa\le N_\phi\,a^2\sqrt{1-a^2}+\sqrt{\frac23}\,G_S\,a(1-a^2)+\frac D R.
\]

函数 \(a^2\sqrt{1-a^2}\) 在 \(a=\sqrt{2/3}\) 处取最大值 \(2\sqrt3/9\)。故有初等上界

\[
\boxed{\beta\le\frac{2\sqrt3}9 N_\phi+\frac{2\sqrt2}9 G_S+\frac D R.}
\]

更精确的写法是把右端换成

\[
H(N_\phi,G_S)=\max_{0\le a\le1}\Bigl(
N_\phi\,a^2\sqrt{1-a^2}+\sqrt{\frac23}\,G_S\,a(1-a^2)\Bigr).
\]

当 \(N_\phi=0\) 时回到上一节的梯度界。原文第一项始终可用，所以

\[
\beta\le\min\bigl\{(\sqrt6-2)G,\,H(N_\phi,G_S)\bigr\}+\frac D R.
\]

数值上，\(H(\gamma G,G)<(\sqrt6-2)G\) 大约在 \(\gamma<0.444\) 时成立；初等上界则在 \(N_\phi/G\) 更小时已经优于 \((\sqrt6-2)G\)。这些比较对每个 \(\phi\) 单独进行，并不把 \(\sqrt6-2\) 改成一个更小的、只依赖 \(G\) 的普适系数。

## 用 \(G_A\) 控制交叉项

同一分解还可以不用 \(N_\phi\)。由 \(S\) 对称、\(A\) 反对称，

\[
\langle u\cdot S u\rangle=\langle u\cdot(u\cdot\nabla)\phi\rangle,
\]

展开后 \(\langle\phi\cdot S\phi\rangle=0\)，故非线性项等于 \(2a\langle v\cdot S\phi\rangle+\langle v\cdot S v\rangle\)。另一方面它也等于 \(a\langle v\cdot(\phi\cdot\nabla)\phi\rangle+\langle v\cdot S v\rangle\)，从而

\[
\langle v\cdot S\phi\rangle=\langle v\cdot A\phi\rangle.
\]

而 \(\lvert v\cdot A\phi\rvert\le G_A\lvert v\times\phi\rvert/\sqrt2\)，积分后

\[
\bigl|\langle v\cdot A\phi\rangle\bigr|\le\frac{G_A}{\sqrt2}\sqrt{1-a^2}.
\]

因此

\[
Fa\le\sqrt2\,G_A\,a^2\sqrt{1-a^2}+\sqrt{\frac23}\,G_S\,a(1-a^2)+\frac D R,
\]

初等上界为

\[
\beta\le\frac{2\sqrt6}9 G_A+\frac{2\sqrt2}9 G_S+\frac D R.
\]

当 \(G_A=0\) 时该式回到梯度界；但环面上周期无散场若 \(A\equiv0\)，则 \(\phi\) 为调和梯度，只能是常向量。所以 \(G_A=0\) 只作为极限写法。对 ABC 一类 \(\lvert A\rvert_F\) 与 \(G\) 同阶的场，\(G_A\) 界通常弱于 \(N_\phi\) 界。实际计算时在原界、\(N_\phi\) 界与 \(G_A\) 界中取最小者。

## 一个非梯度例子

取 \(\phi=(\sin y,\sin z,0)\)。它无散、零均值，且 \(\|\phi\|_2=1\)。直接计算得 \((\phi\cdot\nabla)\phi=(\sin z\cos y,0,0)\)，其散度为零，故 \(N_\phi=\|\sin z\cos y\|_2=1/2\)。又 \(G=\sqrt2\)，\(G_S=G_A=1\)，\(D=1\)。原文第一项给出高雷诺数系数 \((\sqrt6-2)\sqrt2\approx0.63567\)。\(N_\phi\) 界的初等上界为

\[
\frac{2\sqrt3}9\cdot\frac12+\frac{2\sqrt2}9=\frac{\sqrt3+2\sqrt2}9\approx0.50672,
\]

已经更小。精确最大值 \(H(1/2,1)\) 约为 \(0.46812\)，仍小于原系数。该最大值由 `general.py` 的球运算认证为小于 \(0.46812\)。

剪切场则显示梯度情形下 \(G_S<G\) 的效果：高雷诺数系数从 \(4/9\) 降到 \(2\sqrt2/9\)。

## 系数本身

在只使用 \(G\) 与 \(D\)、测试场取 \(\psi=\phi\) 时，原文推导中的 Cauchy–Schwarz 链对常模长场可以取等，无迹 Frobenius 估计对一般无迹张量也取等。要把 \(\sqrt6-2\) 或 \(2\sqrt2/9\) 本身改小，需要额外结构或不同的测试场。本文没有得到这样的普适新系数。二维参数扣除 \(w=u-b\phi\)、\(z=u-c\phi\) 在梯度情形数值上仍以 \(b=c=a\) 为最优，相应最大值回到 \(2\sqrt2/9\)；这只是数值观察，不写成定理。

## 复算

在本目录运行

```bash
python -B general.py
```

需要 Python 与 `python-flint`。初等常数用精确有理数比较；标量函数 \(H\) 用球运算做区间上界，并在稠密网格上核对原函数不超过认证上界。程序不承担函数空间推导的验证。
