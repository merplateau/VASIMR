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
    quanboFullAccess = 0
    quanboOpenBoundary = 1
    quanboPmlCells = 12
    quanboPmlMaxThickness = 4.0d-2
    quanboPmlOrder = 3
    quanboPmlStrength = 6.0d0
    quanboFitFile = 'D:\Data\quanbo_bank.dat'
    quanboAssumeZeroParallelFlow = 0
    iswitch_kinetic_Eminus = 0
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
- `quanboOpenBoundary=1`：Maxwell 与所有已实现辅助 PDE 共用两端复坐标 PML；
  `quanboPmlCells` 是每侧层数上限，`quanboPmlMaxThickness` 是实际物理厚度上限，
  有效层数为二者与当前 `dz` 换算后的较小者。`quanboPmlOrder` 和
  `quanboPmlStrength` 分别控制多项式阶数和外端最大虚伸缩。
  `quanboOpenBoundary=0` 仅保留旧边界供回归。
- `quanboFullAccess=1`：把 Level 2 的失谐盒和求解后 `kappa` 带外能量停止条件
  降为显式警告，允许有理响应外推；缺省 `0` 仍失败关闭。该模式不取消响应库
  内部误差、被动性、极点、碰撞范围和线性残差审计。health 文件记录模式、
  两个越界标志以及实际失谐范围，因此 full-access 结果不属于已认证参数盒结果。
- `quanboAssumeZeroParallelFlow=1` 保留已验证的零流矩阵路径；设为 `0` 时，当前
  Level 2 要求 `iswitch_v_closure_type=1`，并使用全局 `vl_in_FDFD` 作为常数
  `U_parallel`。统计流速闭合仍然失败关闭。
- 当前温度也要求 `iswitch_T_closure_type=1`，使用全局 `till_uni` 计算
  `v_ti=sqrt(2 e T_i_parallel/m_i)`；粒子统计温度尚未接入辅助算子。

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

## Optional electron-parallel Landau closure

Level 2 exposes the backward-compatible switch `iswitch_electron_landau`.
Zero (or omission) keeps the existing cold collisional electron tensor.  One
replaces only its field-aligned projection; the perpendicular electron tensor
and the cold ion `E_minus` channel are unchanged unless their own switches are
enabled.

With `v_te=sqrt(2 e T_e_parallel/m_e)`, define the ordered operators

```text
K_e = (v_te/omega) k_parallel_hat
A_e = 1 + i nu_e/omega - (U_parallel/v_te) K_e
y   = (K_e/A_e)^2
```

and the Maxwellian response

```text
G(y) = 2 [1 + zeta_e Z(zeta_e)]/y,
zeta_e = (omega + i nu_e - k_parallel U_parallel)
         / (|k_parallel| v_te).
```

For the direct-current (Krook) moment used by the code,

```text
chi_e_parallel = (omega_pe^2/omega^2) G(y)/A_e.
```

The rational bank `G(y)=sum_l R_l/(y-P_l)` therefore becomes the sparse local
system

```text
[K_e^2 - P_l A_e A_e] psi_l = E_parallel,
chi_e_parallel E_parallel =
    (omega_pe^2/omega^2) sum_l R_l A_e psi_l.
```

The order `A_e A_e` in the auxiliary block and `A_e psi_l` in the output is
part of the model.  It must not be commuted through nonuniform collision,
flow, field-line, or PML coefficients.  This order also recovers the same
cold collisional limit `-omega_pe^2/[omega(omega+i nu_e)]` as the tensor being
replaced.  The electron-neutral and electron-ion rates are evaluated with the
same closure and formula as that tensor.

`quanboElectronCollisionFractionOverride=-1` selects those physical rates.
A nonnegative value instead supplies a constant `nu_e/omega`, intended for
controlled collision-versus-Landau studies.  It does not modify density,
temperature, flow, or the cold tensor that is explicitly subtracted.  The
runtime fitted-domain gate requires the chosen value to lie inside the
electron response bank.

All electron auxiliary states occupy the same physical and PML domain as the
ion states.  The physical/PML interface has no boundary condition; the far
truncation is applied after complex-coordinate attenuation.  Runtime gates
check the local collision/detuning box and the a-posteriori electron
`kappa_rms` out-of-band bound.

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

对于全局常数流速，令有符号的

```text
q = k_parallel v_ti/omega,
u = U_parallel/v_ti,
a = d-u q.
```

漂移 Maxwellian 的响应是 `F_U(q,d)=F_0(|q|,a)`，因此可复用同一个经过审计的
`H` 图，而不把正负波分别交给会改变吸收符号的原始 J-pole 分支。均匀 Fourier
空间中

```text
F_U(q,d) = H(q^2/a^2)/a.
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

有限常数流速时作局域算子替换

```text
K_h = -i/2 (D_+ - D_+^dagger_M),
A = d - (U_parallel/v_ti) K_h,
(Kappa_h^2 - P_l A A) psi_l = E_plus,
F_U E_plus = sum_l R_l A psi_l.
```

其中 `A A` 的次序由两个离散 `A` 显式复合，不能改写成把变量 `d(R,Z)` 提到
导数外。`K_h` 提供奇次 `k_parallel` 多普勒项；`Kappa_h^2` 继续使用无棋盘零模
的正能量形式。原拟合中非零的 `D/A` 直达项在有流路径里用一个
`P_far=10^6, R_far=-D P_far` 的远极点实现。在当前响应盒中该近似误差低于原
拟合误差的十分之一；零流路径不使用远极点，因此保持原矩阵逐项不变。

这一常数流模型在均匀介质中与 `d -> d-uq` 的 Fourier 符号一致。在非均匀
`B`/弯曲场线中，上述顺序是主符号正确的 WKB 推广，尚不是从完整漂移动理学
严格推导出的所有低阶梯度项。

工作离子的热圆极化响应为

```text
chi_plus,warm E_plus = (omega_pi^2/omega^2) F E_plus.
```

矩阵中只替换冷张量的同一个离子 `n=+1` 圆极化通道；其它冷离子和电子通道
保持不变。后处理用同一离散响应计算 `Delta J`，并把它加回逐模电流、三维
电流和逐物种功率账本，避免“矩阵用了热响应但功率仍是冷响应”。

有流时当前 `deposition` 记录的是实验室系中的总波--离子功率
`Re(J_i dot E*)/2`，它同时包含不可逆热化和对宏观流的动量功；尚未分解成
`Q_heat` 与 `U_parallel F_parallel`。因此常数流试算中的局域负值不应立即解释为
数值增益，后续真实流闭合必须增加独立的 RF 动量与热功率账本。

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

`quanboOpenBoundary=1` 使用左右对称的复坐标 PML。取时间因子 `exp(-i omega t)`，
在每侧吸收层内定义

```text
s_Z = 1 + i sigma_max xi^p,       D_Z = s_Z^-1 d_Z,
```

其中 `xi` 从物理/PML 接口的 0 平滑增加到外截断面的 1。Maxwell 的所有轴向
一阶导数以及有序二阶项 `D_Z(D_Z E)` 都使用同一伸缩；Level 1/2 辅助算子的
平行偶次项与流速产生的奇次 `K_parallel` 项也使用完全相同的伸缩。物理/PML
接口是普通内部网格面，不施加 Robin 或端口波数；只在已经衰减后的远端截断面
施加齐次闭合。因此它不需要预先选择快波、慢波或辅助分支的 `k_parallel`。

PML 单元是非物理缓冲区。沉积、逐物种功率、谱审计和物理积分全部屏蔽这些
单元；生产网格必须把 PML 留在天线、共振区和粒子诊断域之外。程序另写
`1quanbo_pml_profile.dat`，记录每个轴向网格点的伸缩和物理域掩码。

PML 的有效层数还受 `quanboPmlMaxThickness` 限制：

```text
effective_cells = min(quanboPmlCells,
                      max(4, nint(quanboPmlMaxThickness/dz))).
```

这条约束只固定复坐标缓冲层的物理厚度，不修改介电张量或响应系数。旧实现中
同一个 12 层设置在 301 点网格上是 0.04 m，在 101 点网格上却变成 0.12 m，
使粗网格 PML 接口进入仍有显著响应的羽流段。对 61 x 101、m=-1、560 kHz 的
冻结 PIC 介质回归中，冷 FDFD、手工 4 层 PML、以及修正后“请求 12 层、有效
4 层”的共同物理区电子吸收分别为 33.398、33.112、33.112 kW；下游占比分别为
2.602%、2.470%、2.470%，峰值都在 z=0.13 m。修正后的复场和沉积与手工 4 层
结果逐字节一致。运行记录同时保存请求/有效层数和实际 PML 接口，供收敛审计。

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

- 场线穿过径向 plasma/vacuum 边缘时的辅助场出射条件；
- 粒子统计/空间变系数 `U_parallel(R,Z)`、`T_i_parallel(R,Z)` 的守恒排序、
  梯度低阶项和联合响应盒审计；当前只实现全局常数流速和温度；
- TORIC 离子二次谐波 FLR 的完整垂直二阶算子；
- 电子平行 Landau `P`、transit-time magnetic pumping 和 MP--ELD 混合项；
- 严格轴正则的全 SCK-FLR 几何闭合及与无轴环形区域的对照；
- 表面电流/表面电荷一致的有限长度螺旋天线；
- 逐波支端口反射、Poynting 闭合、网格/状态数收敛和 301 x 301 性能基准。

在这些项目完成前，不应把 `quanboPhysicsLevel=2` 的常数流速试算用作真实
VASIMR 设计定量结论。安全的下一步是先完成 `U=0,1e4,2e4 m/s` 的均匀色散、
正负传播与功率回归，再接入统计流速/温度和 TORIC 其余通道。

## 9. 可选的动理学 Eminus 通道

Level 2 新增向后兼容开关 `iswitch_kinetic_Eminus`。缺省或设为 0 时保持当前
模型：只有 `Eplus=(Eg+i*Etheta)/sqrt(2)` 使用动理学闭合，Eminus 留在冷碰撞
离子张量中。设为 1 时，为响应库中的每个状态分配第二套完全独立的辅助场，
并替换冷 Eminus 通道。

对极化 `p=+1`（Eplus）和 `p=-1`（Eminus），统一写成

```text
E_p = (Eg + p*i*Etheta)/sqrt(2)
d_p = 1 - p*Omega_i/omega + i*nu/omega
A_p = d_p - (U_parallel/v_ti)*K_h
(Kappa_h^2 - P_l*A_p*A_p) psi_(p,l) = E_p.
```

两个通道共享拟合后的无量纲函数 `H`，但不共享未知量；离散源映射和回写映射
互为伴随。因此 Eminus 对应离子 `n=-1` 圆极化谐波，并不等于 Eplus 的负
`k_parallel` 波支。每个二阶辅助算子本身仍同时包含正、负平行特征根。开启
Eminus 后，响应库声明的失谐范围必须覆盖 `d_plus` 与 `d_minus`（含多普勒展宽）
的并集，否则程序会 fail closed。

## 10. Level 3：论文两级辅助场的离子 Eplus 实现

`quanboPhysicsLevel=3` 不再使用 Level 2 的整体响应库拟合，而是严格采用论文的
两级分解。按本次允许的简化，仅离子 `Eplus` 为动理学；离子 `Eminus`、离子
平行通道和全部电子通道保留原冷介电张量。

为改善量纲平衡，代码保存 `Wbar_j=omega*W_j` 和
`Phibar_jl=omega*Phi_jl`。这只是常数相似缩放，实际装配方程为

```text
[1-Omega_i/omega -(U_i/omega)K_parallel
 -c_j(v_th_parallel/omega) sum_l alpha_l] Wbar_j
 +sum_l c_j(v_th_parallel/omega) alpha_l beta_l^2 Phibar_jl = Eplus,

(L_parallel+beta_l^2) Phibar_jl = Wbar_j.
```

Maxwell 行使用论文的完整横向权重算子

```text
chi_plus Eplus = (omega_pi^2/omega^2)
 [(R_i-1)Eplus + {R_i[1-(U_i/omega)K_parallel]
 +(1-R_i)Omega_i/omega} sum_j b_j Wbar_j].
```

其中 `v_th_parallel(R,Z)`、`U_parallel(R,Z)` 和
`R_i(R,Z)=T_perp/T_parallel` 都是左乘的局部统计量。局部场基先抽取 `Eplus`，
经过响应后再注回 Maxwell 行，不能与 `K_parallel` 交换。极点方程中没有添加
碰撞频率。

离散 `K_parallel` 直接采用柱坐标质量矩阵下的伴随对称一阶算子；
`L_parallel` 则独立采用前、后向差分能量形式，保持非负并避免中心一阶差分
平方产生的棋盘格零点。Maxwell、`K_parallel` 和 `L_parallel` 共用同一轴向
复坐标 PML。

Level 3 在轴线上不回退到冷介质。对 `|m|=1`，若 `m B_Z<0`，可在轴上非零的
`Eplus`、`Wbar_j` 和 `Phibar_jl` 采用二阶偶正则条件
`3 f_0-4 f_1+f_2=0`；另一螺旋分量在轴上显式为零。轴线的
`K_parallel sum_j b_j Wbar_j` 使用前两个非轴节点的同阶平滑极限，随后按与
非轴节点完全相同的热响应公式回写电流和有符号沉积。径向质量使用控制体的
真实环面积（轴控制体面积非零），因此 `K_parallel` 的质量伴随关系和
`L_parallel` 的能量形式在包含轴边界列时仍保持一致。程序把轴线热修正功率、
总沉积功率、沉积极值、负值节点数及辅助场正则残差写入
`1quanbo_paper_axis_history.dat`。

系数文件 `examples/quanbo/paper_eplus_j8_h8_k2_250.dat` 含 Xie 的因果 J=8
极点和 `N_H=8` 的正 Helmholtz 拟合，物理波数带为 `2--250 m^-1`。运行时会
重新检查极点因果性、三个冷极限矩、正 `alpha/beta` 和拟合误差。每个极点的
`Wbar_j` 与其八个 `Phibar_jl` 只在预条件器中组成一个自然箭头块；这不改变
物理稀疏矩阵。

示例输入 `examples/quanbo/paper_eplus_2d_61x101.nml` 重放干净收敛算例
`6.0.22@1` 的第 5 个快照，并将密度、平行/垂直温度和平行流速一起双线性
重采样到 `61 x 101`。完整轴闭合后的三模开发运行 `D:\Data\6.0.25@9` 得到：

- 真实相对残差 `6.4529e-10`，Maxwell 轴正则误差 `1.2751e-16`；
- 1 A 下离子功率 `3.6523e-2 W`，电子功率 `3.2233e-2 W`；
- `k_L,rms=16.354 m^-1`，高波数带外能量保守上界 `4.2794e-3`；
- 辅助场轴正则误差 `2.2554e-16`；轴线有符号沉积包含 17 个负值节点，
  范围为 `-1.1385e3--2.0628e3 W m^-3`；
- `T_i_parallel=1.0--27.086 eV`，`T_i_perp=0.1--133.75 eV`，
  `U_parallel=0--5.4055e4 m/s`。
