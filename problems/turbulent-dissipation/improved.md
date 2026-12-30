# 第 8 题：ABC 体力耗散上界的进一步改进

沿用 [APPROACHES.md](APPROACHES.md) 中的记号、假设和平均动量方程。取
\[
\eta=\frac3{50},\qquad \psi=\phi+\eta H.
\]
结论是：对任意归一化 ABC 体力，
\[
\beta<0.30705+\frac{1.017}{R}.
\]
当 \(R\ge3.4\) 时，这一结果小于 \(0.30970+1.008/R\)；当 \(R\ge3.1\) 时，这一结果小于 \(0.31193+1.002/R\)。主常数减小，黏性项系数略有增大。

## 逐点估计

固定 \((i,j,l)\) 为 \((1,2,3)\) 的循环排列。设 \(p_i=n_i^2\)，\(d_i=p_j+p_l\)。当 \(d_i>0\) 时，令
\[
d=\frac{(n_j,n_l)}{\sqrt{d_i}}=(\cos\alpha,\sin\alpha),
\qquad
q_i=\cos^2(2\alpha)=\frac{(p_j-p_l)^2}{d_i^2}.
\]
相应的方向系数为
\[
F=\cos\delta+\eta\cos(4\alpha+3\delta).
\]
定义
\[
U(q)=\frac{471}{500}+\frac{21}{100}q-\frac9{100}q^2>0,
\qquad q\in[0,1].
\]
\(U'(q)=21/100-(18/100)q\ge3/100>0\)，故最小值在 \(q=0\) 取得，等于 \(471/500\)。

令 \(\gamma=2\alpha\)，\(t=\delta/2\)，考虑
\[
\Phi(\gamma,t)=U(\cos^2\gamma)-\cos(2t)-\eta\cos(2\gamma+6t).
\]
\(\delta\) 增加 \(\pi\) 时 \(F\) 变号。在 \(\delta\in[-\pi/2,\pi/2]\) 上 \(\cos\delta\ge0\)，故 \(F\ge-\eta=-3/50\)。又 \(U(q)\ge471/500\)，因此该半周期上 \(-F\le3/50<U(q)\)。于是只需再证明同一半周期上 \(F\le U(q)\)，即可得到 \(|F|\le U(q)\)。\(\Phi\) 关于 \(\gamma\) 以 \(\pi\) 为周期。脚本用球运算覆盖
\[
\gamma\in[0,\pi],\qquad t\in[-\pi/4,\pi/4],
\]
在每个小矩形上使用中点值和偏导数的区间包围，最终 548 个矩形均满足 \(\Phi>0\)。所以
\[
|F|\le U(q_i).
\]

## 对方向的汇总

由 Cauchy–Schwarz 和 \(\sum_i A_i^2=1\)，
\[
|n\cdot(n\cdot\nabla)\psi|^2
\le\sum_i p_i d_i U(q_i)^2.
\]
当 \(d_i=0\) 时，对应项定义为零。为证明右端不超过 \(74/125\)，令
\[
N_i=\frac{471}{500}d_i^4
+\frac{21}{100}(p_j-p_l)^2d_i^2
-\frac9{100}(p_j-p_l)^4.
\]
当 \(d_i>0\) 时 \(U(q_i)=N_i/d_i^4\)。在齐次变量 \(h=p_1+p_2+p_3\)、\(d_i=h-p_i\) 下，构造
\[
\mathcal P=
\frac{74}{125}h^2(d_1d_2d_3)^8
-\sum_i p_i d_i N_i^2(d_jd_l)^8.
\]
脚本将单纯形 \(p_i\ge0,\ h=1\) 分割为 10 个三角形，在每个三角形上将 \(\mathcal P\) 写成 Bernstein 多项式，所有精确有理系数均非负。故 \(\mathcal P\ge0\)。

若三个 \(d_i\) 均为正，除以正数 \((d_1d_2d_3)^8\) 即得所需不等式。若某个 \(d_i=0\)，则 \(p\) 是单纯形的顶点，原汇总式的右端为零。因此
\[
|n\cdot(n\cdot\nabla)\psi|\le M,
\qquad M=\sqrt{\frac{74}{125}}.
\]

## 非线性混合项

沿用原文，混合项为 \(a\eta\langle v\cdot W\rangle\)，其中
\[
W=(\phi\cdot\nabla)H-(\nabla\phi)^TH.
\]
直接代入得
\[
\partial_iH=A_i(e_j\sin3x_i+e_l\cos3x_i),
\qquad
\phi_i=A_j\sin x_j+A_l\cos x_l,
\]
以及
\[
Q_i=\partial_i\phi\cdot H
=\frac{A_i^2}{3}\sin4x_i
-\frac{A_iA_l}{3}\sin x_i\sin3x_l
-\frac{A_iA_j}{3}\cos x_i\cos3x_j.
\]
第一项构成周期梯度场，可在计算 Leray 投影时去掉。按三倍频所在轴 \(i\) 收集，得到两组：
\[
\begin{aligned}
W_{j\to i}
&=A_iA_j\left[
\frac43 e_j\sin x_j\sin3x_i+e_l\sin x_j\cos3x_i
\right],\\
W_{l\to i}
&=A_iA_l\left[
e_j\cos x_l\sin3x_i+\frac43 e_l\cos x_l\cos3x_i
\right].
\end{aligned}
\]
每对有序的不同坐标轴恰好出现一次，不同组的波向量互不重合。

对 \(\sigma,\tau=\pm1\)，以相应的 \(A\) 乘积归一化：

- 第一组在波向量 \(k_i=3\tau,\ k_j=\sigma\) 处的系数为
  \[
  -\frac{\sigma\tau}{3}e_j-\frac{i\sigma}{4}e_l.
  \]
- 第二组在波向量 \(k_i=3\tau,\ k_l=\sigma\) 处的系数为
  \[
  -\frac{i\tau}{4}e_j+\frac13e_l.
  \]

每个系数的模平方为 \(1/9+1/16=25/144\)，且 \(|k|^2=10\)。两种情形下 \(|k\cdot\widehat W|^2=1/9\)。因此 Leray 投影后每个系数的模平方为
\[
\frac{25}{144}-\frac1{90}=\frac{13}{80}.
\]
每组有四个波向量，故每组贡献 \(13/20\)。每对无序坐标轴有两个方向，于是
\[
\|\mathbb P W\|_2^2
=\frac{13}{10}\sum_{i<j}A_i^2A_j^2
=\frac{13}{20}\left(1-\sum_iA_i^4\right)
\le\frac{13}{30}.
\]
由于 \(v\) 无散，
\[
|\langle v\cdot W\rangle|
\le\sqrt{\frac{13}{30}}\,\|v\|_2.
\]
原来的两个范数分别估计给出的系数是 \(1/\sqrt3+1/\sqrt{54}\)，这里将其改进为 \(\sqrt{13/30}\)。

## 标量估计与黏性项

写 \(u=a\phi+v\)，得到
\[
Fa\le Ma(1-a^2)+T a^2\sqrt{1-a^2}
+\frac{\sqrt{1+9\eta^2}}{R},
\qquad T=\frac3{50}\sqrt{\frac{13}{30}}.
\]
记
\[
g(a)=Ma(1-a^2)+Ta^2\sqrt{1-a^2}.
\]
这里 \(M=\sqrt{74/125}\) 与 \(T=(3/50)\sqrt{13/30}\) 都按精确平方根作球运算。当 \(a<1\) 时，
\[
g'(a)=M(1-3a^2)+T\bigl(2a\sqrt{1-a^2}-a^3/\sqrt{1-a^2}\bigr).
\]
将 \([0,0.999]\) 分成 999 等份。在每个子区间 \(I\) 上，记中点为 \(m\)、半宽为 \(h\)，用中值形式
\[
g(m)+g'(I)\cdot[-h,h]
\]
或自然区间扩张 \(g(I)\) 给出上界；若二者都不能严格小于 \(0.30705\)，则继续对分。脚本在该段得到 999 个盒子，均满足 \(g<0.30705\)。在步长 \(10^{-5}\) 的网格上，\(g\) 的最大值约为 \(0.30704186\)，与 \(0.30705\) 的差距约为 \(8\times10^{-6}\)。

在 \([0.999,1]\) 上，\(a>1/\sqrt3\)，故 \(a(1-a^2)\) 递减。又 \(a^2\le1\) 且 \(\sqrt{1-a^2}\le\sqrt{1-0.999^2}\)，因此
\[
g(a)\le M\cdot0.999\cdot(1-0.999^2)+T\sqrt{1-0.999^2}<0.30705.
\]
最后，
\[
\sqrt{1+9\eta^2}=\sqrt{1+\frac{81}{2500}}<1.017.
\]
这就证明了结论。

与两个旧界的比较由线性关系得到。若 \(L=0.30705\)，旧界为 \(L_0+V_0/R\)，则当
\[
R>\frac{1.017-V_0}{L_0-L}
\]
时新界更小。代入后，与 \(0.30970+1.008/R\) 的交叉点小于 \(3.4\)，与 \(0.31193+1.002/R\) 的交叉点小于 \(3.1\)，即得开头给出的范围。

## 复算

在本目录运行
```bash
python -B improved.py
```
需要 Python 和 `python-flint`。逐点估计和标量估计使用球运算，汇总与混合项使用精确有理数。脚本不替代上述解析推导，结果也尚未经同行评议。
