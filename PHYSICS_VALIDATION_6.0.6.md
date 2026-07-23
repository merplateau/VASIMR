# VASIMR 6.0.6 镜前做功因果诊断

`v6.0.6` 不改变 FDFD 介电模型、场插值、RK4 推进或边界损失条件。它为上游磁镜问题增加
低开销、无需 replay 的在线因果证据，并修正内部注入算例的密度/Es 快照重建范围。

## 物理依据

`6.0.5@4` 是当前 tagged solver 的纯磁场对照：Es、RF 和 MCC 均关闭。160 个 RF 周期后，
已形成终态的 21,345 个注入粒子中，实际通过率为 95.0855%，注入速度分布和磁镜比给出的
解析预测为 95.6473%。仅 43 个返回源面，1,006 个在诊断面上游撞壁；21,778 个仍在域内、
尚未形成终态，不能记为反射。因此大量反射不是静态磁镜力本身造成的，后续应区分：

- 自洽 Es 形成的轴向势垒；
- RF 在峰前给粒子做功并改变俯仰角/磁矩；
- 峰前径向撞壁；
- 真正由初始损失锥决定的磁镜反射。

作为量级检查，耦合高统计基线 `6.0.2@4` 的轴向 `phi_barrier` 约 2.18 V，径向最大值约
2.45 V；He 在 `vz0=10 km/s` 时的定向动能只有约 2.09 eV。这个自洽 Es 势垒本身就足以
返回大量慢粒子。其 resolved pass 约 37.7% 是 crossed、source-return 与峰前撞壁的终态
比值，不应称为纯磁镜反射率。

## 新在线量

RK4 推进器原本就计算每个粒子、每一步的 RF 与 Es 做功，单位为 eV/physical ion。
`v6.0.6` 只在粒子首次形成镜前结局前累计：

1. RF 净做功；
2. Es 净做功；
3. 历史最小 Es 累计做功。

第三项保留负号；其相反数近似表示粒子途中实际克服的静电能垒。返回源面时保守 Es 的
净做功可以重新接近零，因此仅看终态净功会漏掉这类反射。

三项分别按首次结局归档：`crossed_diag`、`source_return_before_diag`、
`wall_before_diag`。已经越过诊断面的粒子后来返回或撞壁，不会被重复归档。baffle、下游壁、
出口和 numerical loss 不混入这三个镜前样本。

账本包含首次结局所在的完整 RK4 时间步，因此跨面或越壁末步有 `O(dt)` 的过冲；本版把它
称为“截至首次结局步的做功”，不解释为数学上精确截断到交点的线积分。

`1online_diagnostics.dat` 保持旧 76 列名称和顺序完全不变，只在末尾追加九个均值列，总计
85 列。30 万粒子容量新增约 7.2 MB 常驻内存；每个未形成结局的注入粒子每步只增加两次
加法和一次 `min`，全局 atomic 仅在首次结局发生时执行。

推荐解读：

- source-return 的 `Es_net` 约零，但 `-Es_min` 为数 eV：静电势垒主导；
- source-return 的 RF 功明显为正而 Es 势垒小：RF 改变俯仰角更可疑；
- RF/Es 均接近零且解析判据为 reflect：真实磁镜损失锥；
- 解析判据为 pass、RF/Es 均接近零却返回：再检查磁场插值、推进和终态分类。

该诊断测量能量交换，不能单独证明 RF 功进入垂直自由度；只有结果仍有歧义时，才扩展
平行/垂直 RF 功分解，避免本版引入额外场插值和不确定性。

## 内部源快照检查

`check_density_es_snapshot.py` 新增 `--source-z`：

- 注入面必须严格落在轴向网格节点且不能是出口；
- 上游 PIC 密度和 Es 必须严格为零；
- 注入面 Ez 必须严格为零；
- Es 重建误差与密度粗糙度只在活动域计算。

不传 `--source-z` 时默认旧边界源，保持旧脚本接口兼容。`6.0.5@2` 的内部源快照在正确活动
域内得到 Er/Ez relative RMS 约 `2.69e-4/2.55e-4`；log-density 3x3 residual/total 约
`8.27e-3`，未显示强 checkerboard 聚集。

## 发布门禁

提交和 annotated tag 之前执行：

```powershell
python src\check_es_manufactured.py
python src\check_fdfd_dielectric.py
python src\check_internal_source_domain.py
python src\check_density_es_snapshot_manufactured.py
python src\check_mirror_outcome_work.py
.\check_zeta_runtime.bat
git diff --check
```

正式 tag 构建后，短程 smoke case 必须证明：

- header 和每行数据均为 85 列，旧 76 列前缀未变；
- 新列均有限，空样本组写零；
- RF off 时三个 RF 均值严格为零；Es off 时六个 Es 均值严格为零；
- `mean_Es_min <= 0` 且 `mean_Es_min <= mean_Es_net`；
- provenance、run status、计数闭合和 1/4 线程一致性通过。

## Ilin 定性扫参口径

Ilin 的加载定义与本代码一致：峰值天线电流下 `R_p = 2 P_abs / I_peak^2`，电路损耗取
`R_c=0.2 ohm` 时，`eta_ICRF=R_p/(R_p+R_c)`。离子功率分数统一用
`P_ion/(P_ion+P_electron)`，不能与粒子推进器的瞬时 RF 功混为同一口径。

例如旧高统计基线末端的 FDFD 总 plasma loading 约 0.300 ohm，其中离子分量约
0.246 ohm；只推进离子的 PIC 实际 RF 做功折算约 0.162 ohm，即约为 FDFD 离子分量的
66%。参数图必须同时报告总 FDFD 加载、FDFD 离子/电子分量、PIC 离子响应及其比值。
PIC 没有推进电子，不能用 `0.162/0.300` 直接声称总功率闭合失败。

稳定直管基线完成后按以下顺序扫参，每个点都保留 loading history、1D/2D 沉积、active
库存、通过率、推力和功率闭合：

流率必须由积分入口通量换算，不能把 `ntar_set` 当作物理流率。当前基线的
`n0=1e19 m^-3`、`inlet_flux_speed=10.037 km/s`、`source_effective_area=2.467e-3 m2`，
对应约 `2.476e20 ions/s`，即约 553 ion-equivalent sccm（按 273.15 K、1 atm）；它明显高于
Fig. 10 的 30--140 sccm。低流率点仍要通过减小 `n_macro`/提高数值目标粒子数维持
20--30 万 active 粒子，不能用低统计噪声制造虚假趋势。

入口是 flux-weighted drifting Maxwellian，不是简单的 `n*u*A`。He、
`Ti_inj_para=1 eV` 时 `sigma_parallel=4.894 km/s`，即使 `vz0=0`，单向热通量速度仍为
`sigma/sqrt(2*pi)=1.952 km/s`；按当前密度和面积就是约 108 ion-equivalent sccm。因此
30--90 sccm 在保持当前温度、密度和面积时不可达。扫描必须分别标为：

- 当前入口模型的可达流率趋势；
- 降低入口平行温度（或明确改变密度/有效面积）后覆盖 Ilin 流率范围的模型变体。

不得仅按 `n0*vz0*A` 给 case 贴流率标签，因为那会漏掉实际注入的单向热通量。

1. 流率：约 30、60、90、120、140 sccm，固定目标密度，优先复现 Fig. 10 的效率上升、
   离子能量下降和离子功率分数近似不变；
2. 密度-流率二维小矩阵，复现 Fig. 11 中加载随流率和密度上升的趋势；
3. 频率围绕本机冷共振做 5 点扫描，并记录共振相对天线位置；
4. 天线：现有单带/双带及可追溯的多带构型，比较 Fig. 12 的加载和离子功率分数；
5. 磁场：天线下轻微正斜率、近零、轻微负斜率，检查 Fig. 13 的正斜率优势和沉积峰位于
   天线下游的 Doppler-shift 定性趋势；
6. 再比较 Es、RF、baffle、内部源和喷管模型，任何模型变化单独递增代码版本或 case 号。

固定天线 `k_parallel=20 m^-1` 保持不变；这与 Goulding 的天线真空谱峰值近似相符。本阶段
不加入局域 `k_parallel` 根求解，以免把新的不稳定性混入 FDFD 验证。

## 喷管、扫频和天线的版本边界

当前 `wall_expansion` 只改变粒子吸收边界，并硬性要求 Es、RF、MCC 全关；PIC 沉积、Es、
FDFD 电导张量和功率积分仍使用固定 `nrp/nr_vac(1)`。它只能做 magnetic-only 几何隔离，
不能用于 loading、沉积或可信推力。把现有多段 `Find_Region` 直接改成直角扩张还会在肩部
形成 PEC 边界，不代表石英开口。

可信喷管需在新版本中建立统一 `allowed_radius(z)`/mask，由粒子线段交点、CIC 沉积、
掩膜平滑、Es 面梯度、FDFD 张量、功率积分和动量账共用；FDFD 外域保持一个大圆柱，局部
等离子体外使用数值真空而不是内部 PEC。B0 文件目前没有坐标元数据，扩大或改变网格前还
必须增加带坐标插值、禁止外推和 map hash/divB 检查。

当前 imported/coil B0 会随 `frequency` 整图缩放以锁定 `z_resonance`；这只能标为
fixed-resonance scan。fixed-B scan 必须先增加显式 `b0_scaling_mode`，并输出真实共振位置和
`omega/omega_ci(z)`。

现有 type 11 是双带构型，不能直接冒充 Ilin 的 2/3/4 strap 与 zero/quarter/half twist。
通用多带天线版本还要同时报告 `R_port=2P/I_port^2` 和按各带电流平方归一的量，防止仅由
分母定义制造“电阻变高”。当前 `thrust_source` 也只累计成功出口粒子的动量增益；喷管版
需要入口、出口、回流、壁面和域内动量变化的完整闭合账。
