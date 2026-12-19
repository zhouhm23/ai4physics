# Blasius 壁面剪切常数的严格区间

## 定理

考虑实值经典解
$$
 2f'''+ff''=0,\quad f(0)=f'(0)=0,\quad f'(+\infty)=1 .
$$
解存在且唯一。令 $D=10^{1024}$，将同目录 digits.txt 中的数字依次拼成整数 $q$。则
$$
             q/D<f''(0)<(q+1)/D .
$$
文件给出截断值的小数部分。此结果是计算机辅助证明，依赖下述解析估计和有限次整数运算。

## 归一化和无穷远误差

令 $u'=v,\ v'=w,\ w'=-uw/2$，初值为 $(0,0,1)$。多项式向量场保证局部存在唯一性。由
$$
 w(x)=\exp\left(-\tfrac12\int_0^x u(s)\,ds\right)
$$
知 $w>0$，进而 $v,u$ 在正半轴严格递增，故 $w\le1,\ v\le x,\ u\le x^2/2$。这些界排除了有限正时间爆破。对任意 $T>0$，由 $u(x)\ge u(T)$ 得
$$
 0<L-v(T)=\int_T^\infty w(x)\,dx\le 2w(T)/u(T),\qquad L=v(+\infty).
$$
因此 $0<L<\infty$。任一符合边界条件的解必须有正的初始二阶导数，否则二阶导数始终非正。设该初值为 $c^3$，则由初值唯一性 $f(x)=c u(cx)$。远场条件给出 $c^2L=1$，故 $f''(0)=L^{-3/2}$，也证明了解的存在唯一性。

## 分段多项式与全阶残差

取 $S=10^{1080}, M=4,T=70$。将 $[0,T]$ 等分成 $MT$ 段。每段左端为 $x_i$，令 $t=M(x-x_i)\in[0,1]$。用整系数多项式 $(U,V,W)/S$ 逼近 $(u,v,w)$。首段常数项为 $(0,0,S)$，后续各段常数项取上段多项式在 1 处的值，保证连续。

在 residual.py 的 step 中，从 $k=0$ 到 $1089$，令 $d=M(k+1)$，依次取
$$
 U_{k+1}=\lfloor V_k/d\rfloor,\quad V_{k+1}=\lfloor W_k/d\rfloor,\quad
 W_{k+1}=\left\lfloor-\frac{\sum_{j=0}^k U_jW_{k-j}}{2Sd}\right\rfloor .
$$
这些系数只用于构造近似解。下面的检验允许任意整系数，无须假定 Taylor 级数收敛。

记 $|P|_1$ 为系数绝对值之和，控制 $[0,1]$ 上的绝对值。用关于 $t$ 的导数计算
$$
 R=\max\left\{|MU'-V|_1,\ |MV'-W|_1,\
 \left\lceil |2MSW'+UW|_1/(2S)\right\rceil\right\}.
$$
于是近似解对三个微分方程的残差分别不超过 $R/S$。乘积 $UW$ 保留至 2180 次，包含构造时的取整和截断所引起的全部误差。

## 误差传播

设左端三个分量的绝对误差均不超过 $e/S$，初始 $e=0$。取
$$
 B=\left\lceil(Me+R)/(M-1)\right\rceil .
$$
程序逐段检验 $B<S$。令 $\delta=(u,v,w)-(U,V,W)/S$。在误差最大范数不超过 1 的任意前缀区间上，记该范数的上确界为 $H$。此时 $|W/S|\le2$。第三个误差方程为
$$
 \delta_w'+(u/2)\delta_w=-(W/2S)\delta_u-r_3 ,
$$
这里导数针对 $x$，$r_3$ 是近似解的第三个残差。因 $u\ge0$，积分因子对应的传播核不超过 1。前两个误差方程直接积分，三个分量共同满足
$$
 H\le e/S+(H+R/S)/M,\qquad H\le B/S<1 .
$$
若误差首次达到 1，在该点结束的前缀上即得矛盾。因此估计覆盖整段，下一段取 $e=B$。

## 整数判定与复算

设 $U_*,V_*,W_*$ 为末段多项式在 1 处的整数值。程序检验 $U_*,V_*>e,\ W_*+e>0$，并计算
$$
 p=\left\lceil\frac{2S(W_*+e)}{U_*-e}\right\rceil,\qquad
 a=V_*-e,\quad b=V_*+e+p .
$$
由尾项估计 $a/S\le L\le b/S$。实算得到
$$
 e=85408380093863483465287000076556274644470,\quad
 p=1190413273716828854620049587104441806623 .
$$
故端点误差小于 $9\cdot10^{-1040}$，尾项小于 $2\cdot10^{-1041}$。最后的严格整数不等式
$$
 q^2 b^3 < D^2 S^3 < (q+1)^2 a^3
$$
直接推出定理。

在本目录用 Python 3.11.5 和 python-flint 0.9.0 执行 `python residual.py`。程序由整数平方根求出候选 $q$，再检验两侧不等式及数字文件。验证依赖 Python 和 FLINT 的任意精度整数及整数多项式运算。未作形式化验证。

另可运行 `python verify.py` 交叉检查前 100 位。该脚本仅用标准库，以步长 $1/16$ 积分至 23。jets 用 Leibniz 公式递推除以阶乘的导数区间。step 先由 $w$ 递减控制整步的 $v,u$ 增量，再在整步包围盒上估计第 156 阶 Taylor 余项，低阶项在左端计算。所有除法向区间外侧取整。这项检查仅覆盖前 100 位。

## 文献比较

V. P. Varin，Asymptotic expansion of Crocco solution and the Blasius constant，Computational Mathematics and Mathematical Physics 58 (2018), 517–528，DOI 10.1134/S0965542518040164。其摘要报告 100 位小数，同题俄文预印本（Math-Net ipmp2180，文末数值式）给出的 100 位与本区间一致。本文将该具体精度提高到 1024 位。比较限于已查到的结果，无全球优先权结论。

O. Costin 与 S. Tanveer，Analytical approximation of Blasius' similarity solution with rigorous error bounds，arXiv:1303.1416，采用非线性项系数为 1 的归一化。本文不依赖该文的误差界，也未给出 Tollmien–Schlichting 临界数的证明。
