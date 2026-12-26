# 对半径 480 拼接场作局部径向加密

[原中心](joined_bound.md) 的窗口速度与任何通过现有全域判据的中心至少相距 $.000175$。为修正内区，将 [joined.md](joined.md) 的径向第 22 至 68 个节点间的 46 个区间逐格对半分（从零编号）。角向、六阶时间截断、移动相位外段及外圆反馈参数不变。插入节点后重解全部离散动量行及频率，仍以初值第一阶的内积固定相位。

双精度计算得 $St\simeq.163677101176046$。保留行与直接卷积复测的残差二范数均低于 $2\cdot10^{-12}$，相位行绝对值小于 $10^{-9}$。与原离散频率相差约 $1.36\cdot10^{-7}$。

## 严格局部检验

运行 [refined_gap.py](refined_gap.py)，以 [refined480.npz](refined480.npz) 中的节点和流函数数据为准，按 [原窗口定义](probe.md) 重建。与 [joined480.npz](joined480.npz) 的平均速度距离在 $(.00018189057,.00018189058)$，最优相移距离在 $(.00298450514,.00298450516)$。按 [原区间算法](rim_moments.md) 用两组径向节点的并集积分。

再用 [pair_bound.md](pair_bound.md) 第二测试的系数，取加密归档的实际径向节点作为测试节点。双精度中点按存储值解释，和精确二等分测试可能有微小差异。以精确十进制 $.163677101176046$ 乘 $\pi$ 作为 $\omega$，得到
$$
 |\operatorname{Re}F+\omega\operatorname{Im}M|<2\cdot10^{-12}.
$$
沿用原积分证明，各轴步长仍在 $(.01,.06)$。调用中 split 为 1 表示每个数据格只用一个测试格，此调用附带的线性系数对应虚部，未用于上述实部检验。这里消除了先前暴露的一项缺陷，未控制其余所有测试，不能据此判定存在性。

## 复算

从 [原拼接结果](joined.md) 开始。复算的浮点归档与仓库文件可能有末位差异。

~~~powershell
python -B refined.py "$env:TEMP/ang60.npz" "$env:TEMP/joined480.npz" "$env:TEMP/ref480.npz"
python -B refined_check.py "$env:TEMP/ang60.npz" "$env:TEMP/joined480.npz" "$env:TEMP/ref480.npz" "$env:TEMP/refined480.npz"
python -B refined_gap.py
~~~
