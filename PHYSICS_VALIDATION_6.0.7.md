# VASIMR 6.0.7：固定磁场与锁共振扫频分离

## 版本目标

`v6.0.7` 只改变背景磁场的配置语义和静态诊断，不改变 FDFD 介电模型、
PIC 推进、85 列在线 history、天线电流归一化或固定的
`k_parallel = 20 m^-1`。本版解决一个会使扫频结论混淆的问题：截至
`v6.0.6`，只要 `i_switch_B0=2/3`，代码就会随 `frequency` 整体缩放 B 场，
把 `z_resonance` 最近网格点锁到冷离子回旋共振。因此旧“frequency trend”
是 locked-resonance scan，不是 fixed-B scan。
历史检查器中 `@12/@4/@13` 的报告也改名为
`legacy locked-resonance frequency (not fixed-B)`，历史数值不变，只纠正标签。

旧 NML 不写新字段时默认：

```fortran
b0_scaling_mode = 1
b0_static_scale_factor = 1.0d0
```

这与旧代码的数值路径和“先缩放、后清零轴线 Br”顺序一致。旧输入不应因
升级到本版而改变物理场。

## 两种扫频语义

对 imported/coil field（`i_switch_B0=2/3`），统一先乘与频率无关的
`b0_static_scale_factor`：

- `b0_scaling_mode=0`：`auto=1`，后续改变频率时 B 数组保持不变；这是
  fixed-B scan。
- `b0_scaling_mode=1`：再乘
  `auto=B_resonance/B_static(lock_grid)`；这是兼容旧行为的
  locked-resonance scan。

输出同时记录 `static`、`auto` 与 `total=static*auto`，禁止把两类扫描画在
同一条“频率趋势”上而不标注。均匀 `i_switch_B0=1` 保持旧的 1 T 路径，
没有唯一锁定位置；显式给它设置非 1 的 static factor 会报错。

当前原始 map `D:\Data\2.8.0@2\B0_load.txt` 并不是旧 2 MHz 基线实际使用的
场。旧代码在 He、2 MHz、`z_resonance=0.055 m` 下先乘约
`0.255226874254261`。所以与旧 2 MHz 基线严格横比的固定 B 扫频必须使用：

```fortran
b0_scaling_mode = 0
b0_static_scale_factor = 0.255226874254261d0
```

如果 mode 0 仍用 static=1，场会强约 3.92 倍，不能把差别误判为扫频效应。
这个比例只绑定当前 map 与当前网格；B0 文件没有坐标元数据，扩大喷管网格
前必须另做带坐标插值、禁止外推、map hash 和 div(B) 检查。

## 新的小型静态诊断

初始化后写出：

- `1physical_configuration.dat`：key=value 格式，包含频率、Bres、请求/有效
  mode、static/auto/total、请求点/天线中心的 `omega/Omega_ci`、全域与 active
  PIC 域冷共振根、入口积分通量、模拟离子率和 ion-equivalent sccm。
- `1b0_axis_profile.dat`：轴向 `z, Bz, |B|, Omega_ci,
  omega/Omega_ci, |B|-Bres, active_flag`。

冷共振根允许零、一个、多个和连续共振区。根用轴线 `|B|` 线性插值；它只
是静态冷共振诊断，实际暖离子/Doppler 吸收仍必须结合
`zeta=(omega-k_parallel*v_parallel-Omega_i)/(k_parallel*vth_parallel)` 和
一维/二维沉积分布解释。

当前 map 的 2 MHz locked 模式预期为：

- `Bres ~= 0.5247484928 T`；
- total scale `~=0.2552268743`；
- 最近锁定网格 `z=0.0533333333 m`；
- 轴线冷共振有两个根，约 `-0.1629072 m` 和 `+0.0533311 m`。

内部源 `z=-0.1 m` 的 active PIC 域只包含后一个根；旧上游源 `z=-0.5 m`
包含两个。只报告“一个共振位置”会隐藏这一差别。

## 流率口径

`ion_equivalent_sccm_0C_1atm` 使用 273.15 K、1 atm 的理想气体换算，并明确
假设 100% 中性气体变成模型离子。Ilin 图中的 sccm 是中性气体供给，二者
只有在给出电离率/通过率假设后才能等同。当前基线约为 553 ion-equivalent
sccm，明显高于 Ilin Fig. 10 的 30--140 sccm。

入口是 flux-weighted drifting Maxwellian。降低 `vz0` 不能消除单向热通量；
He、`Ti_inj_para=1 eV`、当前密度/面积下的最低值约 108 ion-equivalent
sccm。因此 30--90 sccm 必须作为降低平行入口温度或改变密度/有效面积的
模型变体，不得用减少宏粒子数伪造低流率。正式工况仍维持 20--30 万 active
粒子，`ntar_set` 只改变数值分辨率，不是物理流率旋钮。

## 扫频运行长度

相同 `runHowManyPeriods` 的物理时间随 `1/frequency` 改变。fixed-B 扫频应以
history 的真实稳态窗口比较，或调整周期数使物理驻留时间近似相同；否则
注入库存/驻留时间会混入频率趋势。`summarize_case_history.py` 会读取新的
静态配置，并直接标记 `fixed_B`、`locked_cold_resonance` 或
`fixed_uniform_B`。

## 发布门禁

提交和 annotated tag 前运行：

```powershell
python src\check_b0_scaling_mode.py
python src\check_mirror_outcome_work.py
python src\check_es_manufactured.py
python src\check_fdfd_dielectric.py
python src\check_internal_source_domain.py
python src\check_density_es_snapshot_manufactured.py
.\check_zeta_runtime.bat
git diff --check
```

正式 `commit -> annotated tag -> compile1.bat 6.0.7` 后，用全新 case 做两类
smoke：mode 1 必须复现上述双根和 v6.0.6 字段；mode 0 使用同一锚定 static
factor 时 2 MHz 场必须与 mode 1 一致，而改变频率后 B profile SHA/数值必须
不变、冷共振根必须移动。任何 smoke 失败都不移动 tag，而是修复并递增版本。
