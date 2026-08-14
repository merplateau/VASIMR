# QuanBO-CYL 圆柱局域 PDE 全波求解器

本文档同时是当前实现规范和安全边界。代码只放行已经有离散、因果性、残差与
输出检查的物理层；尚未接入的 TORIC 通道不会由配置静默启用。

## 1. 求解器选择与当前物理层

`solverType` 只选择 RF 场算法，与 `iswitch_rf_solver` 是否启用 RF 相互独立。
历史 NML 缺省不含此项，因此默认值必须保持为零。

```fortran
&fdfdConfig
    solverType = 1
    quanboPhysicsLevel = 2
    quanboOpenBoundary = 1
    quanboFitFile = 'D:\Data\quanbo_bank.dat'
    quanboAssumeZeroParallelFlow = 1
    quanboLinearSolver = 0
    quanboGmresRestart = 40
    quanboGmresMaxIterations = 400
    quanboGmresTolerance = 1.0d-10
    quanboMaxOutOfBandEnergyFraction = 0.6d0
/
```

配置语义如下。

- `solverType=0` 或缺省：原 FDFD 路径，不改变历史行为。
- `solverType=1, quanboPhysicsLevel=0`：冷等离子体 Maxwell 基线。它故意复用
  原交错网格核，以便与 `solverType=0` 做逐字节回归。
- Level 1：均匀、轴向、无流圆柱中的工作离子 `n=+1` 热响应；使用单失谐
  V1 响应文件和单体辅助场矩阵。
- Level 2：非均匀 `|B|`、`b_R/b_Z`、密度和阶跃壁面中的工作离子 `n=+1`
  热响应；使用覆盖失谐区间的 V2 共享响应库。
- `quanboLinearSolver=0`：Level 1 选直接 PARDISO，Level 2 选块预条件 GMRES；
  `1` 强制直接参考解，`2` 强制迭代解。
- `quanboOpenBoundary=1`：两端 Maxwell 与辅助场使用当前局域模态 Robin。
  这是中间开放边界，不是完整多波支 PML。
- Level 2 必须显式给出 `quanboAssumeZeroParallelFlow=1`。现有 VASIMR 流速
  闭合不为零；这个开关是明确的模型近似声明，不是程序认为流速真的为零。

Level 0 强制冷介电模型完成一次求解，随后恢复用户的介电选择器。请求未验证
层级、缺少响应文件、背景或谱超出响应盒时都立即停止，不退回固定
`k_parallel` 的局域张量。

## 2. 圆柱 Maxwell 系统

采用时间因子 `exp(-i omega t)` 和方位角展开

```text
E(R,theta,Z) = sum_m E_m(R,Z) exp(i m theta).
```

每个 `m` 独立求解

```text
[curl_m curl_m - k0^2 epsilon_m] E_m = i omega mu0 J_a,m.
```

柱坐标算子为

```text
grad_m f = (d_R f, i m f/R, d_Z f)
div_m u  = R^-1 d_R(R u_R) + i m u_theta/R + d_Z u_Z
curl_m u = (i m u_Z/R-d_Z u_theta,
            d_Z u_R-d_R u_Z,
            R^-1 d_R(R u_theta)-i m u_R/R).
```

现有 `set_A` 在 Yee 型交错网格上组装 Maxwell、冷介电、真空和介质界面。
QuanBO 辅助场与这个矩阵单体组装，没有先消元形成平行稠密算子。

局域磁场基取

```text
b = b_R e_R + b_Z e_Z
g = e_theta x b = b_Z e_R - b_R e_Z
h = e_theta
E_plus = (E_g + i E_theta)/sqrt(2).
```

`E_R` 与 `E_Z` 从各自半网格共轭一致地插值到节点；从 `E_plus` 回写 Maxwell
行时使用该插值/旋转的共轭转置。这一顺序保证非均匀几何中的源与输出耦合
互为离散伴随。

## 3. 双向因果热响应

直接把标准上半平面 J-pole 同时代入正负实 `k_parallel` 会得到
`F(-k)=conj(F(k))`，吸收虚部随传播方向换号，使一个方向成为增益介质。
因此无流实频切片使用偶的因果分支

```text
F(kappa,d) = Z(d/|kappa|)/|kappa|,
d = (omega-Omega_i+i nu)/omega,
kappa = |k_parallel| v_ti/omega,
F(0,d) = -1/d.
```

Level 2 利用尺度变量

```text
y = kappa^2/d^2,
F(kappa,d) = H(y)/d,
H(y) = D + sum_l R_l/(y-P_l).
```

`d` 位于上半平面时 `d -> d^2` 在该域内一一对应，因此一个连续图可同时覆盖
回旋共振两侧，不需要在网格上切换两套极点。局域 PDE 为

```text
(Kappa^2 - d^2 P_l) psi_l = E_plus,
F E_plus = (D/d) E_plus + sum_l d R_l psi_l.
```

工作离子的热圆极化响应为

```text
chi_plus,warm E_plus = (omega_pi^2/omega^2) F E_plus.
```

矩阵中只替换冷张量的同一个离子 `n=+1` 圆极化通道；其它冷离子和电子通道
保持不变。后处理用同一离散响应计算 `Delta J`，并把它加回逐模电流、三维
电流和逐物种功率账本，避免“矩阵用了热响应但功率仍是冷响应”。

离线生成器 `src/fit_quanbo_response_bank.py` 只有在以下检查全部通过时才写出
`status=PASS` 的 V2 文件：

1. 致密二维参数盒的峰值和 RMS 相对误差；
2. 极点到实际 `y` 样本的相对距离；
3. `kappa=0` 极限；
4. 全盒吸收非负和相对被动性余量；
5. 两个失谐符号均被覆盖。

运行时不会盲信 JSON 状态：Fortran 重新读取紧凑文件，并用生产
`zetaJpole` 在独立网格上复核有限性、误差、零极限与被动性。响应文件路径与
SHA256 同时写入不可变 provenance。

一个经过本分支冒烟验证的生成命令是

```powershell
python src\fit_quanbo_response_bank.py `
  --detuning-min -0.45 --detuning-max 1.0 --collision 0.02 `
  --kappa-max 0.10 --states 16 `
  --detuning-samples 31 --kappa-samples 280 `
  --output quanbo_bank.json --fortran-output quanbo_bank.dat
```

该盒的致密审计峰值相对误差约 `3.36e-4`。状态数是精度和矩阵尺寸的结果，
不能在文件末尾任意截断。实际 VASIMR 参数盒缩窄并完成网格/频率扫描后，才可
重新拟合更少的共享状态。

## 4. 平行算子与离散顺序

连续场线导数是

```text
D_parallel = b_R d_R + b_Z d_Z.
```

当前 Level 2 使用成对前向/后向差分的能量形式

```text
Kappa_h^2 = 1/2 M^-1 (D_+^H M D_+ + D_-^H M D_-),
D_+/- = (v_ti/omega) (b_R delta_R,+/- + b_Z delta_Z,+/-),
M = diag(R).
```

变量系数位于两次导数之间，离散矩阵按 `M^-1 D^H M D` 组装。均匀轴向符号为

```text
4 sin^2(k_parallel Delta Z/2)
    [v_ti/(omega Delta Z)]^2,
```

在 Nyquist 点不为零。不能使用“中心一阶差分再平方”，后者产生
`sin^2(k Delta Z)` 并引入无物理意义的棋盘零模。

每次 Level 2 求解后，用完全相同的 `Kappa_h^2` 对实际 `E_plus` 计算

```text
kappa_rms^2 = <E_plus,M Kappa_h^2 E_plus>/<E_plus,M E_plus>.
```

对正算子的谱测度，Markov 不等式给出严格上界

```text
fraction(kappa > kappa_fit,max)
    <= min[1, kappa_rms^2/kappa_fit,max^2].
```

最坏逐模上界超过 `quanboMaxOutOfBandEnergyFraction` 时运行失败。默认值 `0.6`
是保守的失败关闭门限；正式收敛研究应使用更宽响应盒或更严格门限，而不是把
门限改成 1 来隐藏带外谱。

## 5. 稀疏矩阵与线性求解

若有 `L` 个响应状态，每个 `m` 的未知量数为

```text
N = (3+L) N_R N_Z.
```

矩阵保持箭头块结构

```text
[ A_EE    A_Epsi1 A_Epsi2 ... ] [ E    ]   [ i omega mu0 J_a ]
[ A_psi1E Q_1     0       ... ] [ psi1 ] = [ 0               ]
[ A_psi2E 0       Q_2     ... ] [ psi2 ]   [ 0               ]
[ ...     ...     ...     ... ] [ ...  ]   [ ...             ].
```

Level 2 默认使用 restarted GMRES。预条件器提取并分别 PARDISO 分解
`A_EE,Q_1,...,Q_L`，每次 Krylov 迭代只做这些持久块的 phase-33 回代；不分解
完整箭头矩阵，也不显式形成 Schur 补。验收使用原方程的真实
`||Ax-b||/||b||`，预条件残差只作诊断。

均匀柱上，6 状态版本的块 GMRES 输出与完整 PARDISO 参考解在场文件精度内
一致。16 状态版本使用 38--46 次迭代达到约 `3e-11` 的真实相对残差。

## 6. 轴、壁面、天线和端口

平滑 Cartesian 矢量场在柱轴满足

```text
E_R-i E_theta = O(R^|m-1|)
E_R+i E_theta = O(R^|m+1|)
E_Z           = O(R^|m|).
```

所以 `m=+1/-1` 不能把两个横向分量全部置零。现有 Maxwell 核对 `|m|=1`
使用 `E_theta(0)=i m E_R(0)`，并记录轴正则相对误差；所有已跑 QuanBO 算例
均包含 `m=-1,0,+1`。

径向 `Rmax` 为 PEC：强制 `E_theta=E_Z=0`，不强制法向 `E_R=0`。阶跃扩张
沿用现有 plasma/vacuum 与金属壁区域编码。螺旋天线当前沿用逐 `m` 的有限厚度
体电流源。

`quanboOpenBoundary=1` 在左右端镜像使用三阶单向模态 Robin；辅助极点根据局域
复波数使用同向 Robin。两端对 RF 都是开放端，与粒子入流/出流方向无关。
目前没有声称该边界能同时匹配所有快波、慢波和辅助分支。

响应域的非轴向 plasma/vacuum 边缘目前由能量模板自然截断为零法向辅助通量。
这在直柱和近似磁通面边界上是可控的制造条件，但对穿过径向边界的场线还需要
专门的辅助场出射条件；阶跃扩张冒烟成功不能替代该项反射测试。

## 7. 验证记录

当前开发分支完成的可重复检查包括：

| 层级 | 算例 | 主要结果 |
|---|---|---|
| Level 0 | 41 x 81 均匀冷柱 | 与 `solverType=0` 的场和冷介电文件逐字节一致 |
| Level 1 | 均匀氩柱、4 状态 | 拟合误差 `1.27e-4`，残差约 `4.7e-15`，净离子吸收为正 |
| Level 2 | 均匀氩柱、16 状态 | 残差 `2.99e-11`，轴误差 `2.13e-16`，最坏谱上界 `0.499` |
| Level 2 | 61 x 101 三线圈 VASIMR 粗网格 | 52.5 s，44 次迭代，残差 `4.39e-11`，谱上界 `0.0366` |

VASIMR 冒烟算例使用 560 kHz、氩、三线圈锁定回旋共振、阶跃扩张、螺旋天线、
`m=-1,0,+1`、解析密度和均匀 `T_i=1 eV`。热解相对同几何冷 FDFD 场的 L2
改变量约 `43.7%`；净离子吸收约 `8.28e-3 W`，净电子吸收约 `1.85e-2 W`，
二者均为正。它证明非均匀算子、响应盒、块求解器和功率回写在粗网格上共同
工作，不代表 301 x 301 网格、真实流速或最终开放边界已经收敛。

主要检查命令：

```powershell
python src\check_quanbo_cyl.py
python src\check_quanbo_level0_output.py cold_fdfd cold_quanbo
python src\check_quanbo_level1_output.py cold level1 --fit-json fit_v1.json
python src\check_quanbo_level2_output.py cold level2 --fit-json bank_v2.json
```

Level 2 另写 `1quanbo_level2_health_history.dat`，记录响应盒、状态数、求解器、
迭代数、真实/预条件残差、轴误差、辅助场、电流、逐物种功率、
`kappa_rms` 和带外能量上界。

## 8. 尚未完成的生产物理

当前 Level 2 是一个经过门控的“工作离子基频热响应”里程碑，不是完整 TORIC
SCK-FLR。以下项目仍然明确未实现：

- Maxwell、所有辅助场和后续 FLR/MP/MX 共用的复坐标 PML；
- 场线穿过径向 plasma/vacuum 边缘时的辅助场出射条件；
- 有平行流时正负传播分支的联合因果拟合和奇次 `k_parallel` 项；
- TORIC 离子二次谐波 FLR 的完整垂直二阶算子；
- 电子平行 Landau `P`、transit-time magnetic pumping 和 MP--ELD 混合项；
- 严格轴正则的全 SCK-FLR 几何闭合及与无轴环形区域的对照；
- 表面电流/表面电荷一致的有限长度螺旋天线；
- 逐波支端口反射、Poynting 闭合、网格/状态数收敛和 301 x 301 性能基准。

在这些项目完成前，不应把 `quanboPhysicsLevel=2` 用作含真实轴向流的定量
VASIMR 设计结论。安全的下一步是保持所有现有门控，逐项增加统一 PML、流动
响应和 TORIC 的其余通道，每加入一个通道都同时增加均匀色散、制造解、功率和
非均匀粗网格回归。
