# 轴上级数余项的归纳上界

`energy.py` 与 `axisym.py` 在 $r=1/2$ 处截断 Frobenius 级数，并把当时算出的余项加进状态。原来的收尾用相邻系数比，并要求该比不再增大。下面的估计不依赖这个单调性。程序实际加入的仍是原来的余项；只要新上界不超过它，原来的径向积分和行列式排除就仍然有效。

## 共同部分

优系数递推与原程序相同，参数上界记为 $K\ge|k|$、$\Pi\ge|p|$。系数非负，并且关于 $K,\Pi$ 单调不减，所以矩形由其最大绝对值控制。`verify_tails.py` 用精确有理数把每个系数向上舍入。记 $\rho=1/4$，则

$$
 \sum_{t\ge1}\rho^t=\frac{\rho}{1-\rho},\qquad
 \sum_{t\ge1}t\rho^t=\frac{\rho}{(1-\rho)^2}.
$$

## 轴对称情形

取 $N=64$。$W_j,R_j,U_j$ 分别是轴向速度、压力和径向速度的优系数，且 $U_j=W_j/[2(j+1)]$。解 A 取 $(c,d,e)=(K,K,\Pi)$，解 B 取 $(c,d,e)=(1,K^2,\Pi K)$。由归一化递推，

$$
 W_{m+1}=\frac{K^2W_m+\Pi K U_{m-1}+c R_m}{4(m+1)^2},
$$

$$
 R_J=d W_J+\frac{(d K^2/(2J)+e)W_{J-1}}{2J}.
$$

程序选取 $\beta>0$。对 $J_0=N+1$，令

$$
 A_W=\frac{K^2+\Pi K/[2(J_0-1)]+c\beta}{4J_0^2},
 \qquad
 A_R=d A_W+\frac{d K^2/(2J_0)+e}{2J_0},
$$

并核对 $A_W\le1$、$A_R\le\beta$。取 $M\ge\max(W_{N-1},W_N,R_N/\beta)$。若 $m\ge N$ 时 $W_{m-1}\le M$、$W_m\le M$、$R_m\le\beta M$，则 $W_{m+1}\le A_W M\le M$、$R_{m+1}\le A_R M\le\beta M$，因为相应系数随指标增大而减小。于是 $j\ge N$ 时 $W_j\le M$、$R_j\le\beta M$、$U_j\le M$。

有限部分直接相加 $j=37$ 到 $j=64$。其后的函数尾部不超过 $(2+\beta)M r^{2N}\sum_{t\ge1}\rho^t$。状态只需要速度的径向导数，不需要压力的径向导数。在 $r=1/2$ 上，径向速度与轴向速度的导数尾部合起来不超过 $(2M r^{2N}/r)\sum_{t\ge1}(2N+1+2t)\rho^t$。

## 非轴对称情形

取 $N=56$，$1\le n\le8$。对 $j\ge J_0=57$，

$$
 \alpha_j=(n-1+2j)^2-n^2-1.
$$

直接估计给出

$$
 0\le\alpha_j\le4j(j+n),\quad
 A_{11}\le\frac{9j(j+n)^2}{n},\quad
 A_{22}\le2(j+n),\quad
 A_{21}\le6j(j+n).
$$

令 $\eta=((J_0-1)/J_0)^2$。原行列式满足

$$
 \det=\frac{16j(j-1)(j+n)(j+n-1)}{n}\ge\frac{16\eta j^2(j+n)^2}{n}.
$$

选取正权重 $a,b,c$。若 $l=j-2,j-1$ 上 $U_l\le C a/l$、$V_l\le C b$、$W_l\le C c$，令 $u=a/(J_0-1)$、$H_R=K^2u+2Kc+\Pi c$，则

$$
\begin{aligned}
 jU_j&\le C A_U,\\
 A_U&=\frac{nK^2b}{8\eta J_0(J_0+n)}+\frac{Kc}{2\eta}
 +\frac{n^2 H_R}{16\eta J_0(J_0+n)^2},\\
 V_j&\le C A_V,\\
 A_V&=\frac{Kc}{n}+\frac{2+n/J_0}{n}A_U,\\
 R_{j-1}&\le C A_R,\\
 A_R&=\frac{9H_R}{16\eta J_0}+\frac{3nK^2b}{8\eta J_0(J_0+n)}+\frac{3Kc}{2\eta},\\
 W_j&\le C A_W,\\
 A_W&=\frac{KA_R+\Pi u+K^2c}{4J_0(J_0+n)}.
\end{aligned}
$$

程序核对 $A_U\le a$、$A_V\le b$、$A_W\le c$，并取

$$
 C=\max_{l\in\{N-1,N\}}\Bigl(\frac{lU_l}{a},\frac{V_l}{b},\frac{W_l}{c}\Bigr)
$$

再向上舍入。归纳后这些界对所有 $j>N$ 成立。第一个未直接算出的压力项是 $R_N$，由 $j=N+1$ 给出，$R_N\le C A_R$。

有限部分相加 $j=33$ 到 $j=56$，其中 $R_N$ 单独用 $C A_R r^{n+2N}$ 计入。$j=N+t$、$t\ge1$ 的函数尾部不超过

$$
 C r^{n-1+2N}\bigl(a+b+r(c+A_R)\bigr)\sum_{t\ge1}\rho^t,
$$

状态中的导数是 $u_r$、$u_\theta$ 与 $u_z$ 的径向导数，不含压力导数。相应的导数尾部不超过

$$
 \frac{2C r^{n-1+2N}}{r}(a+b+rc)\sum_{t\ge1}(n+2N+2t)\rho^t.
$$

## 核验

在本目录运行

```text
python -I -B verify_tails.py
python -B compare_tails.py
```

前者只用标准库，检查 $K=13$、$\Pi=150$ 的轴对称余项，以及 $1\le n\le8$、$K=9$、$\Pi=78$ 的非轴对称余项，函数尾部小于 $10^{-18}$，导数尾部小于 $10^{-16}$。后者需要 `python-flint`，把新上界与原程序在 1950 个轴对称矩形、5616 个非轴对称矩形以及原抽查点上加入的余项逐个比较。每个轴对称矩形比较解 A 与解 B。新上界不超过原程序加入的余项。原覆盖没有矩形需要二分，因此阈值 150 与 78 的证书继续成立。后来的补充覆盖在各自的矩形上另行比较归纳余项。这仍是计算机辅助证明。
