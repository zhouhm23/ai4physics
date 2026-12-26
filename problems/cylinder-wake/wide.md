# 十六阶时间谐波的联合试算

从[八阶结果](time_order.md)补零到第十六阶，沿用[细化网格](refined.md)、半径 480 的人工外边界和第一阶相位条件。每阶 14521 个系数（含约束槽），均值实数，正频复数，加上未知角频率，共 479194 个实变量。[完整归档](wide480.npz)保留两个区域的系数、网格和角频率。

[求解器](wide.py)固定初始线性化，内区保留 $|n-j|\le6$ 的耦合块，外区保留 $|n-j|\le2$，其中 $j$ 是带符号的输入阶。带宽仅限制迭代矩阵。每一步重新计算所有保留方程的残差。用 [time_check.py](time_check.py) 从归档直接卷积复算，归一化相位误差小于 $2\cdot10^{-15}$，离散残差二范数小于 $6.2\cdot10^{-12}$，得到
$$
 St_{\rm disc}=\omega/\pi\simeq 0.16367750740009.
$$
以上均为浮点诊断，未控制空间离散误差、时间截断误差或外边界误差，不能据此给出外域解的频率区间。

复算用上游生成的完整快照，第二行可直接读取仓库中的十六阶归档。

~~~powershell
python -B wide.py "$env:TEMP/ang60.npz" "$env:TEMP/j480h6.npz" "$env:TEMP/h8_480.npz" "$env:TEMP/h16_480.npz" 16
python -B time_check.py "$env:TEMP/ang60.npz" "$env:TEMP/j480h6.npz" "$env:TEMP/h8_480.npz" wide480.npz "$env:TEMP/sixteen-local.npz"
~~~
