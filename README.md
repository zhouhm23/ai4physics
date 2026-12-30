# ai4physics

本仓库收录八个流体力学问题的证明、文献对照与复算材料。各题的 `APPROACHES.md` 给出模型、假设和推导。雷诺数、长度尺度及耗散量的定义以各篇正文为准。

## 结果索引

| 题号 | 证明 | 主要结论与范围 |
|---|---|---|
| 1 | [Blasius 壁面剪切](problems/blasius-wall-shear/APPROACHES.md) | 给出宽度为 $10^{-1024}$ 的严格区间，附[小数部分](problems/blasius-wall-shear/digits.txt)。 |
| 2 | [平行 Blasius 流的时间稳定性](problems/blasius-stability/APPROACHES.md) | 位移厚度临界雷诺数满足 $33.5<R_{\delta,c}<519.0601174517762319$。[指定分支的局部最低值](problems/blasius-stability/minimum.md) 区间宽度为 $2\times10^{-16}$，全局最小性未证。 |
| 3 | [圆柱外域的周期涡街](problems/cylinder-wake/APPROACHES.md) | 非稳态光滑周期解必须具有无限多个时间谐波。另有 [Hopf 谱验证的充分条件](problems/cylinder-wake/hopf.md)，[稳态重建与离散谱](problems/cylinder-wake/steady.md) 给出分岔候选点，所需真实稳态分支和谱条件尚未核实。[平均尾流和高时间谐波估计](problems/cylinder-wake/periodic.md) 依赖尚未验证的低模输入。$Re=100$ 的轨道存在性和 Strouhal 数仍待证明。 |
| 4 | [注入与抽吸剪切流](problems/injection-dissipation/APPROACHES.md) | 当 $Re\ge10^4$ 且注入角在 0° 至 2° 之间时，耗散率小于 0.01797。该界的 $q^2$ 系数 6.265 更大，只在约 $q<0.044$、约 2.52° 内优于 0.01839 版。0.01839 版只在约 $q<0.060$ 内优于三次层。三次层的 0.02209 与二次层的 0.02244 证书仍保留。未验证数值最优值。 |
| 5 | [滑移壁 Kolmogorov 流](problems/background-dissipation/APPROACHES.md) | $Re\ge10^6$ 时有 $\beta<\pi^2/\sqrt{216}-0.14/Re$。改进针对有限雷诺数，极限上界不变。 |
| 6 | [孤立水波高度](problems/solitary-height/APPROACHES.md) | 标准波族中每个波满足 $H/h<0.894$。对波峰停滞的极限波有 $0.66273<H/h<0.88019912$，最大高度是否由停滞波取得仍未确定。 |
| 7 | [圆管 Poiseuille 流](problems/pipe-stability/APPROACHES.md) | 给出非轴对称正规模的显式稳定区。全体扰动的能量商满足 $81.5\le R_E<81.52$，其中轴对称扰动至少为 150，见[能量阈值](problems/pipe-stability/energy.md)、[轴对称阈值](problems/pipe-stability/axisym.md)与[上界](problems/pipe-stability/upper.md)。 |
| 8 | [定常体力驱动湍流](problems/turbulent-dissipation/APPROACHES.md) | 对三维周期盒内的 ABC 体力，取 $L=1/k_f$ 时，$\beta<0.30970+1.008/Re$。该界在 $R>2.691$ 时小于 $0.31193+1.002/Re$。另有 [进一步改进](problems/turbulent-dissipation/improved.md) $\beta<0.30705+1.017/Re$，在 $R\ge3.4$ 时小于前一界，在 $R\ge3.1$ 时小于 $0.31193+1.002/Re$。该长度为角波数的倒数。 |

## 复算

测试环境为 Python 3.11.5 和 python-flint 0.9.0。第 1、2 题需要 python-flint。第 4 题的 `verify.py` 只用标准库；`verify_cubic.py`、`verify_hs.py` 与 `s4/verify_s4.py` 需要 python-flint。第 3 题的必要条件为解析证明。可用 `python -I -B problems/cylinder-wake/hopf_cutoff.py --test` 单独检查谐波截断脚本的算术示例，用 `python -I -B problems/cylinder-wake/periodic.py` 检查尾项估计的常数。第 5 至 7 题以及第 8 题的 `verify.py` 只用 Python 标准库。第 8 题的 `improved.py` 需要 python-flint。

在仓库根目录运行以下 PowerShell 命令。第 2 题读取第 1 题的数字文件，需保持两个目录的相对位置。请保留 Python 的断言检查。

```powershell
python -m pip install python-flint==0.9.0
if ($LASTEXITCODE -ne 0) { throw "依赖安装失败" }

$checks = [ordered]@{
    'blasius-wall-shear'     = @('residual.py', 'verify.py')
    'blasius-stability'      = @('energy.py', 'skew.py', 'compact.py', 'verify.py', 'neutral.py', 'minimum.py')
    'injection-dissipation'  = @('verify.py', 'verify_cubic.py', 'verify_hs.py', 's4/verify_s4.py')
    'background-dissipation' = @('verify.py')
    'solitary-height'        = @('verify.py')
    'pipe-stability'         = @('verify.py')
    'turbulent-dissipation'  = @('verify.py', 'improved.py')
}
foreach ($topic in $checks.Keys) {
    Push-Location -LiteralPath "problems/$topic" -ErrorAction Stop
    try {
        foreach ($script in $checks[$topic]) {
            Write-Host "$topic/$script"
            python -B $script
            if ($LASTEXITCODE -ne 0) { throw "$topic/$script 核验失败" }
        }
    } finally {
        Pop-Location
    }
}
```

第 4 题的 `review/` 与 `s4/review/` 脚本用有限元特征值做数值对照，需要 NumPy 与 SciPy，不代替 `verify_hs.py` 与 `s4/verify_s4.py`。第 1 题由 `residual.py` 核验全部 1024 位，另用 `verify.py` 交叉检查前 100 位。第 2 题中，`energy.py` 检查初步下界，[compact.py](problems/blasius-stability/compact.md) 检查临界搜索区域的常数，[skew.py](problems/blasius-stability/skew.md) 将下界提高至 33.5，`verify.py` 检查不稳定点，`neutral.py` 检查中性点及穿越方向，minimum.py 检查局部最低值。

第 3 题的[稳态数值实验与连续重建](problems/cylinder-wake/steady.md)还需要 NumPy、SciPy 及 python-flint。各网格命令和存档校验值见该文。[径向能量估计](problems/cylinder-wake/radial.md)给出重建场附近的非共振条件，适用于 $R\le48$。另见 [Re=100 尾流快照和局部频率检验](problems/cylinder-wake/low.md)，其中的频率区间以局部邻近性为条件，尚未证明该邻域包含真解。

## 核验范围

这些研究稿已由另一 AI 独立复核。脚本验证各文所列的有限计算，解析步骤仍需结合正文审查。结果尚未经同行评议或形式化证明。文献比较限于列明的基准，未确认全球优先权。
