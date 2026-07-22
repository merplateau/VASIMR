# VASIMR 6.0.0 物理与数值验证说明

本文档记录 6.0.0 分支的判因逻辑、配置接口、验证算例和仍未解决的问题。旧 NML 与旧结果目录不在本轮修改范围内。

## 1. 已确认的主要原因

### 1.1 旧结果中的过度反射不只是磁镜

对 `4.3.0@6` 所用磁场按实际缩放后，轴上入口与峰值为：

- 连续入口 `z=-0.5 m`：`B=0.13397 T`；
- 磁峰 `z≈-0.073 m`：`B=0.72638 T`；
- 镜比：`Rm=5.422`。

对 `vz0=10 km/s, Ti_parallel=1 eV, Ti_perp=0.1 eV`，纯磁绝热判据

```text
v_parallel^2 > (Rm - 1) v_perp^2
```

对旧的“截断体 Maxwellian”采样预测约 86.6% 可通过；修正为平面通量分布 `g(vz)∝vz f(vz)` 后，Monte Carlo 基线约为 95.9%，且平均入射速度由约 10.25 km/s 增至 12.34 km/s。旧快照却在入口至磁峰间形成约 `3.6–3.7 V` 的静电势垒，而 He 离子 10 km/s 的定向能只有约 `2.09 eV`，这足以把理论上可通过的大量粒子反射。

旧静电场伪影来自三个确定问题：

1. 给每个网格点加固定宏粒子数 floor，再除以圆柱体积，制造了 `n_floor∝1/r` 和人工外向 `Er`；
2. 轴上用单边差分产生非零 `Er(r=0)`，旧快照约为 `450–500 V/m`；
3. z 端节点按完整 `dz` 而不是半控制体积归一化，入口密度被低估约一倍。

此外，旧 `iswitch_cancel_Erf_before_peak` 只关 RF 场，不关静电场 `Es`，因此不能用它证明“电场已排除”。

### 1.2 直石英管的大量撞壁具有真实几何原因

当前共振区至出口磁场显著下降，而石英管半径固定为 35 mm。等磁通管近似满足

```text
r_flux(z) / r0 ≈ sqrt(B0 / B(z))
```

所以直管会切掉向外展开的磁通管。Ilin 2005 使用的是扩张磁喷管，并从磁峰下游、天线上游注入粒子；它没有模拟粒子从低场入口穿过上游强磁镜。因此 Ilin 的图 10/11 不能直接作为当前上游注入穿镜率的基准。

### 1.3 FDFD 的旧总沉积电阻量级并不低

旧 `4.3.0@6` 后期 FDFD 总沉积约对应 `Rp≈0.144 Ω`，已经落在 Ilin 图 11/12 的约 `0.1–0.4 Ω` 量级内。旧粒子能量账得到的约 `0.064 Ω` 混入了静电做功、数值误差与边界账，不是干净的 RF 电阻。

旧物种/模态沉积文件积分仅为 FDFD 总功率的约一半。另一个关键语义是：启用 EM baffle 后，`ptotal` 同时包含等离子体吸收和人工高电导挡板的欧姆损耗，不能直接作为文献中的 plasma loading。6.0.0 不再离线猜测，而是在线同时输出：

- 介质总功率与空间可用介质功率；
- 离子、电子分功率；
- 空间可用等离子体功率；
- `P_medium-sum(P_species)` 的挡板/未归属材料损耗；
- `si` 与 `sum(si_species)` 的张量相对误差；
- PARDISO 相对残差；
- COO 重复矩阵项数量。

## 2. 6.0.0 已实施的修复

### 粒子与静电场

- 连续注入面由 `z_inject_plane` 控制，不再硬编码在 `zs`。
- 连续入口严格采样平面通量分布 `g(vz)=vz f(vz)/J`，其中 `J=uΦ(u/σ)+σφ(u/σ)`；不再把体 Maxwellian 简单截断到 `vz>0`。
- `deltaN_real` 使用同一个单向通量 `J`，并用余数累加决定每步 0/1/多个宏粒子，长期源计数误差小于一个宏粒子；这修复了约 0.5 粒子/步被逐步四舍五入成 1 的近两倍源强错误。
- 出生时刻在当前时间步内均匀采样。求步首密度/Es 时排除本步尚未出生的粒子，再仅从各自出生时刻推进到步末，避免注入面同步片层。
- 初始体填充恢复为独立的 `ti_ini` 各向同性体分布；它不复用连续入口的各向异性通量分布。
- RK4 四个 stage 均在自己的 `(x,t)` 重新插值 B、RF 和 Es；RF 相位不再整步冻结。
- RF/Es 做功按同一 RK4 stage 求积，数值残差定义为 `ΔK-W_RF-W_Es`。
- 粒子 ID、初始速度、出生来源、前一步位置、解析穿镜预测均显式初始化和扩容复制。
- 新增粒子—baffle 碰撞，但它与 EM baffle 明确分开；旧 NML 默认保持粒子 baffle 关闭，只有显式 `iswitch_particle_baffle=1` 才吸收粒子。
- 磁峰穿越面与 baffle 分开统计，baffle 损失不再伪装成磁镜反射。
- 推力/ISP 只统计连续入口来源；初始库存冲洗不再作为无对应入口质量流的假推力。
- z 端采用半控制体积；轴上强制 `Er=0`；floor 改为峰值密度的小比例而非固定宏粒子数。
- 统计闭合先平滑守恒矩与计数，再相除，避免空格点把速度和温度拉向零。
- 密度与守恒矩改用控制体积加权的柱坐标平滑，再施加同一全局归一化恢复 `sum(nV)`；在线仍保留修正前的 filter inventory error 以量化滤波影响。
- MCC 开启时单独记录离子侧碰撞换能 `P_collision_W`，不再把真实 i-e 换能误报为 RK4 数值加热。
- 网格坐标到索引统一为 `1+nint((n-1) fraction)`，修复石英界面相差一格。
- 正常运行也读取 `recConfig`，可关闭大体积快照。

### 电磁场与功率

- `ptotal` 明确定义为介质总沉积；`ptotal_species` 为等离子体离子/电子吸收，`ptotal_species_applied` 为与粒子 RF 空间门控一致的等离子体吸收。文献 loading 使用后两者，不使用人工挡板损耗。
- 检查 PARDISO 错误码并在线输出 `||Ax-b||/||b||`。
- 修复 `A.n**2` 的 32 位溢出，扫描上限改为实际 COO 容量。
- COO 索引越界立即停止；排序后合并重复 `(row,col)` 项再生成 CSR。
- 在线积分离子/电子物种功率并检查介电电导张量分解。
- 恒功率模式统一使用峰值电流约定：`P_avg=0.5 I_peak^2 R`。
- FDFD 等效电阻使用该次场求解实际采用的峰值电流 `fdfd_current_peak`，避免缓存功率与后来变化的 `i_now` 错配。
- RF 时间开关每个 PIC 步独立更新，不再依赖低频 FDFD 刷新；修复 `t_power_end` 后缓存 RF 场可能永久保持开启的问题。
- FDFD 刷新事件不再混入粒子功率窗口的 CV/斜率收敛判据。
- 在线日志间隔 `diagnostic_interval_periods` 与粒子功率平均窗 `power_window_periods` 已分离。
- 编译脚本的 debug 参数改用 delayed expansion，`-d` 现会真正启用数组与接口检查。

## 3. 新 NML 接口

以下键均在 `&ini`，除 `z_inject_plane` 与粒子 baffle 外：

```fortran
iswitch_electrostatic_field = 0 | 1
iswitch_cancel_Es_before_peak = 0 | 1
iswitch_rf_solver = 0 | 1
iswitch_online_diagnostics = 0 | 1
diagnostic_interval_periods = 5
power_window_periods = 10
density_floor_fraction = 1.0d-4
```

```fortran
&injectionConfig
    CrCzType = 2
    z_inject_plane = -0.5d0
/

&configBaffle
    iswitch_particle_baffle = 0 | 1
/
```

`CrCzType=1` 保留旧的手工 `Cr_guess/Cz_guess` 标定；`CrCzType=2` 用归一化初始二维密度形状的积分和 `n0_set` 计算宏粒子权重，并用同一入口径向 Gaussian 的有效面积计算物理粒子通量。6.0.0 验证算例均用模式 2，并令 `n0_set=max_density_set`，避免首次解析 FDFD 与后续 PIC 刷新发生密度尺度跳变。对当前低密度离散网格，`n_macro≈4.64e11`、`A_eff≈2.446e-3 m²`、`deltaN_real≈2.647`；`Cr_guess=0.1` 手工隐含的入口面积小 3.178 倍。该差异由 `source_area_manual_ratio` 在线输出，不能再被 CDF 归一化掩盖。

固定天线波数使用：

```fortran
k_closure_type = 1
k_constant = 20.0d0
```

当前源码的旧注释曾与实际分支矛盾；实际代码中 `0` 是局域求根、`1` 是常数、`2` 是文件。Goulding 2023 的 COMSOL 基线直接使用 `|k_parallel|=20 m^-1`，所以 6.0.0 暂不启用局域求根。

## 4. 在线诊断的判据

`1online_diagnostics.dat` 每个诊断窗一行；功率列是最近一次功率窗样本，`power_sample_age_periods` 给出样本年龄。重点字段如下：

- `pred_pass_actual_pass`：解析预测通过且实际越过诊断面；
- `pred_pass_actual_reflect`：解析预测通过却在峰前返回/撞壁，最值得排查；
- `pred_reflect_actual_pass`：可能来自非绝热、RF 或静电加速；
- `pred_reflect_actual_reflect`：物理磁镜反射；
- `phi_barrier_V`：注入面至诊断面的轴向最大势垒；
- `phi_barrier_max_plasma_V`：对所有等离子体半径取最大值，用于发现离轴反射势垒；
- `max_abs_Er_axis_Vpm`：轴对称硬约束，应为舍入量级零；
- `max_abs_Er_near_axis_Vpm, max_abs_Er_plasma_Vpm, max_abs_Ez_plasma_Vpm`：真正用于发现邻轴/体内波纹；
- `density_raw_count, density_filtered_count, density_floor_added_count`：分别检查沉积、平滑和 floor 的宏粒子库存；
- `P_RF_W, P_Es_W, P_numeric_W, P_collision_W`：粒子侧分项；
- `P_FDFD_medium_W`：等离子体加人工材料的总介质损耗；
- `P_FDFD_ion_W, P_FDFD_electron_W, P_FDFD_plasma_spatial_W`：文献 plasma loading 的主量；
- `P_FDFD_unattributed_material_W`：挡板/未归属材料损耗，不裁剪负值，以便暴露数值异常；
- `species_tensor_relative_error`：目标接近机器精度；
- `FDFD_relative_residual`：目标 `<1e-8`，超过 `1e-6` 判失败；
- `coo_duplicate_count_max`：允许非零，但所有重复项已在 CSR 前合并。

无 RF、无 Es 的验收目标：

1. `P_RF=0`；
2. `P_Es=0`；
3. 粒子数能量账与 RK4 数值残差接近零；
4. 解析—实际四格表随 `dt/2`、粒子数和网格收敛；
5. 重点检查 `pred_pass_actual_reflect` 是否随时间步减小。

## 5. 6.0.0 算例矩阵

所有 NML 位于 `D:\Data\nml`，输出目录与算例同名；旧 NML 和旧输出未修改。

| 算例 | 用途 | RF | Es | 注入面 | 运行长度 |
|---|---|---:|---:|---:|---:|
| `6.0.0@1` | debug/在线诊断短跑 | off | off | -0.50 m | 2 periods |
| `6.0.0@2` | 上游纯磁镜基线 | off | off | -0.50 m | 160 periods |
| `6.0.0@3` | 上游磁镜 + 自洽 Es | off | on | -0.50 m | 160 periods |
| `6.0.0@4` | FDFD 250 A, `k=+20` | on | off | -0.50 m | 1 period |
| `6.0.0@5` | FDFD 125 A, `k=+20` | on | off | -0.50 m | 1 period |
| `6.0.0@6` | FDFD 250 A, `k=-20` | on | off | -0.50 m | 1 period |
| `6.0.0@7` | Ilin 式磁峰下游注入 | off | off | -0.05 m | 160 periods |

@4–@6 将 `n0_set=max_density_set=1e20 m^-3`，保证首次高密度 FDFD 剖面与后续 PIC 刷新尺度一致；RF 关闭的输运算例使用 `n0_set=max_density_set=1e19 m^-3`。上面的 `n_macro≈4.64e11` 数值对应后者，高密度 FDFD 算例的宏粒子权重按比例增大十倍，而 `deltaN_real` 基本不变。

@4/@5 对 `P_FDFD_plasma_spatial_W` 的硬验收是：

```text
P(250 A) / P(125 A) = 4
R(250 A) / R(125 A) = 1
E(250 A) / E(125 A) = 2
```

@6 不要求与 @4 相等；有符号 Doppler 响应本来就可不同，但功率必须有限、被动总沉积为正、残差与物种闭合合格。

同一时间最多运行两个算例。推荐：先并行 @2/@3；结束后顺序运行 @4/@5/@6；最后运行 @7。

## 6. Python 可视化

无需 MATLAB 或 Matplotlib：

```powershell
& 'C:\Users\merplateau\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' `
  src\plot_physics_diagnostics.py D:\Data\6.0.0@2 D:\Data\6.0.0@3 `
  --output D:\Data\6.0.0-analysis\mirror-comparison.svg
```

脚本只读取结果，生成单个 SVG，并在终端打印最终穿镜率、假反射率、势垒、电阻、残差和物种闭合。

全部算例结束后可执行硬判据：

```powershell
& 'C:\Users\merplateau\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' `
  src\check_physics_validation.py --data-root D:\Data --require-all
```

## 7. 文献定性目标

### Ilin 2005

- 基线应先从磁峰下游、天线上游注入，而不是要求上游源无条件高比例穿镜。
- 扩张喷管段应出现 `W_perp` 下降、`W_parallel` 上升、总动能近似守恒；Ilin 图 6 的末端总能量约 50 eV。
- 图 10 的流量扫描定性/数量级目标：耦合效率约由 28% 升至 63%，单位离子能量约由 84 eV 降至 36 eV，而离子功率份额约保持在 48–49%。
- 图 11 的氦等离子体 loading 约由低流量的 `0.065 Ω` 升至 `0.23–0.24 Ω`，中间可有约 `0.18–0.19 Ω` 平台；趋势不要求逐点严格单调。
- 图 12 显示天线构型本身可把 `Rp` 从约 `0.12 Ω` 改到 `0.40 Ω`。因此双带天线电阻升高本身不构成错误，但必须同时报告离子/电子分功率、人工材料损耗和统一的 feed-current 定义。

### Goulding 2023

- 天线谱主峰约 `k_parallel=-18 m^-1`，COMSOL 固定 `|k_parallel|=20 m^-1`；应做 `±20` 成对测试。
- 高密度条件下的 loading 可在约 `0.3–0.85 Ω` 间非单调变化；随密度、频率和磁场不应把单调性当作唯一正确性判据。
- 高密度核心加热依赖快波至 KAW 的模式转换；有限电子温度对核心响应很重要。

## 8. 磁喷管实施边界

不能只把粒子逃逸半径改成斜管就称为耦合磁喷管。当前 `rp/nrp/nr_vac(1)` 同时被粒子壁、Es、介电区和功率积分使用。完整实现必须引入共同的 `plasma_mask(r,z)`，并让以下模块共同使用：

- 粒子壁面与线段—锥面求交；
- 密度沉积、floor 和掩膜感知平滑；
- Es 的局域差分；
- FDFD 介电区、界面条件与功率积分；
- 局域截面统计与推力边界账。

对当前 B0 的场线追踪给出一个后续隔离测试几何：

```text
z_start = 0.30 m
slope   = 0.275
Rmax    = 0.090 m
r_met   = 0.100 m
```

它在天线后开始扩张，可容纳当前最外源磁通面；但在共同掩膜完成前，只能用于 RF/Es 关闭的粒子输运对照，不能用于报告沉积电阻或最终推力。

## 9. 当前验证状态与主机限制

- 当前源码的 debug 全量编译已通过；`/check:all`、接口检查和 traceback 已真实启用。通量反演的独立数值矩检验与解析一、二阶矩分别符合到 `1.4e-6`、`6.9e-6` 相对误差。
- `6.0.0@1` 在较早代码状态完成过两次短跑：无越界、无 NaN，RF/Es 关闭时对应功率严格为零，能量账闭合约 `10^-12 W`。这些结果不能替代当前最终补丁的重跑。
- 之后 Windows Smart App Control 以事件 3077 阻止新生成的无签名 EXE。没有关闭安全策略或安装自签名证书。因此 @2–@7 已创建但尚未完成运行验证。

在恢复本地构建执行权限后，应继续上述矩阵；不能把“编译通过”替代为物理验证完成。

仍未闭合的高优先级工作：

- 当前 FDFD 只有体沉积，没有天线端口复功率或边界 Poynting 通量，尚不能做完整 EM 能量闭合；
- `i_switch_power_mode=1` 的反馈仍用总边界动能损失估计 RF loading，6.0.0 物理结论只允许恒流模式；
- `iswitch_RF2=1` 的两次求解功率缓存仍会相互覆盖，当前验证矩阵保持 RF2 关闭；
- `i_switch_MHD_Te=1` 仍需把电子加热源从含材料损耗的 `power_depo_2D` 改为纯等离子体物种沉积；
- FDFD 刷新使用上一 PIC 端点的密度/矩统计（滞后一小步），镜判据也仍使用轴向镜比；高精度离轴研究需做时间层与逐磁通面镜比收敛测试；
- 磁喷管必须等共同 `plasma_mask` 接入粒子、Es、FDFD 和统计后再作为生产模型。
