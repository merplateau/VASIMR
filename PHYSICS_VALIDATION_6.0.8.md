# VASIMR 6.0.8：可追溯物理账本与 Ilin 扫参后处理

## 版本定位

`v6.0.8` 是正式扫参前的诊断与可追溯性版本。它不宣称已经解决低磁镜通过率、
直管撞壁或完整装置推力问题；它把这些问题需要的在线证据、功率/粒子账本、
沉积格式和只读后处理固定下来，使后续频率、流率、天线和几何对比使用同一物理口径。

本版本继续固定天线 `k_parallel = 20 m^-1`，不恢复局域根求解。当前
`iswitch_wall_expansion` 仍只是粒子边界的开发功能，不能当作耦合 FDFD/PIC
磁喷管；正式耦合基线仍是直管。可变半径喷管必须同时修改密度、Es、FDFD
介质/边界和粒子几何，计划放在后续独立版本。

## 6.0.6@3 高统计基线

只读分析 `D:\Data\6.0.6@3` 的最后 20 个在线样本：

- clean complete，600 RF periods，最终 active 粒子 270,545；
- active 均值 270,328，CV 0.073%，前后半窗偏移 0.122%；
- FDFD plasma spatial loading 均值约 0.30074 ohm，CV 0.894%；
- particle loading 均值约 0.16454 ohm，CV 0.646%；
- resolved mirror transmission 均值约 37.63%；
- ion absorbed-power fraction 约 82.33%；
- 模型入口约 553 ion-equivalent sccm（0 °C、1 atm），不是已知电离率下的
  实验中性气体流率。

因此这个算例的 loading history 已有可用稳态尾窗，而且 active 粒子满足
20--30 万要求；但约 37.6% 的耦合后通过率仍偏低。稳态数值不能替代物理正确性。
离子功率占比也明显高于 Ilin Fig. 10 约 49% 的定性水平，是后续模型扫描必须解释
的差异。旧 history 只能给出 `P_ion/(ion_rate*q_e)` 约 195 eV/注入离子的吸收
能量，不能把它叫作出口离子平均动能。

## 新的在线粒子边界账本

`1performance_history.dat` 使用动态表头，每个 RF period 记录连续注入粒子：

- 注入、源端返回、下游穿出、壁面、baffle 和数值损失计数；
- 对应的轴向动量通量；
- 注入、返回、下游、壁面和 baffle 的动能通量与平均离子动能；
- 下游离子动量增量、下游离子 plume 动量和边界粒子动量差。

初始填充粒子被排除。数值损失只计数，不进入物理动量/能量通量，避免 NaN/Inf
污染账本。所有 thrust/ISP 字段都是粒子边界代理量：缺少电子、压力、场和外部
结构受力，禁止称为完整装置推力。窗口 transmission 受飞行时间影响；比较时使用
稳定尾窗内 `sum(downstream_count)/sum(injected_count)`。

## 功率与沉积文件口径

`1profile_schema.dat` 给出 `plasma_N.dat` 和 `deposition_N.dat` 的网格、块顺序、
单位和积分约定：

- 文件每块均为 `nz` 行、每行 `nr` 列；
- `plasma_N.dat` 四块依次为 region、`ni`、`Te`、全 FDFD medium 沉积；
- `deposition_N.dat` 为 species 外层、每个整数 `m` 内层；未求解的跳跃 mode
  仍记录为零块；
- 功率场已经包含方位角 `2*pi`，总功率必须按
  `trapz_z(trapz_r(q_2pi*r))` 积分，绝不能再次乘 `2*pi`；
- 闭合计算保留带符号功率，不截零、不取绝对值。

`postprocess_deposition.py` 只读这些文本快照，输出轴向 W/m、二维总/离子/电子
沉积和闭合报告；旧算例没有 schema 时回退到 `1parameter.dat`。二维物理审计
使用原网格或明确下采样的非插值显示，避免 `shading interp` 制造视觉波纹。

## Ilin 风格扫参后处理

`postprocess_ilin.py` 只读取小型 header-bearing history、配置、NML 和 provenance，
不读取 replay 或大体积场文件。它输出 CSV、validation JSON 和 SVG：

- Fig. 11 口径优先使用 `R_FDFD_plasma_spatial_ohm`，其次
  `R_FDFD_plasma_ohm`；全 medium loading 单独保存，禁止把材料/baffle 损耗
  混成 plasma loading；
- coupling efficiency 使用 plasma absorbed power 与配置的线圈欧姆损耗；
- ion absorbed-power fraction 使用 `P_ion/(P_ion+P_electron)`；
- Ilin 输出能量图优先使用新 performance ledger 的
  `mean_downstream_ion_energy_eV`；
- `P_ion/(modeled_ion_rate*q_e)` 另名为
  `absorbed_energy_per_injected_ion_eV`；
- 每个指标同时报告均值、标准差、CV、拟合漂移和前后半窗偏移。

旧算例没有 `1physical_configuration.dat` 时，流率从
`n0_set * source_effective_area_m2 * inlet_flux_speed_mps` 回算。图轴明确标为
0 °C、1 atm 的 modeled ion-equivalent flow，不把它直接等同于实验中性气体流率。

## 外部资源与发布追溯

启动器在创建输出目录之前：

1. 解析 NML 中的 B0、`k_parallel` 和 plasma-load 资源；
2. 对 imported B0 检查恰好 `2*nz` 个非空行、每行恰好 `nr` 个有限数；
3. 计算三个资源的 SHA256；
4. 将路径和 hash 写入 `1build_provenance.dat` 与物理配置。

Fortran `load_B0` 另做打开、缺值、额外行和非有限值检查。离线 provenance
检查器对 `v6.0.8+` 复核外部资源仍与启动 hash 一致。

## 稳态判断

3% 在线门槛保留为严格自动停止证据，但不是唯一验收规则。
`summarize_case_history.py` 分开判断：

- active inventory；
- FDFD loading；
- particle loading。

每项报告 CV、peak-to-peak、拟合漂移、前后半窗偏移、振荡包络比和方向反转数。
“practical stationarity” 只是较宽松的证据，不会自动停止，也不能证明空间分布、
通过率或物理模型正确。

## 发布门禁

annotated tag 前必须通过：

```powershell
python src\check_b0_scaling_mode.py
python src\check_es_manufactured.py
python src\check_fdfd_dielectric.py
python src\check_internal_source_domain.py
python src\check_density_es_snapshot_manufactured.py
python src\check_mirror_outcome_work.py
python src\check_postprocess_ilin.py
python src\check_postprocess_deposition.py
.\check_zeta_runtime.bat
git diff --check
```

正式发布严格执行 `commit -> annotated tag v6.0.8 -> compile1.bat 6.0.8`。
精确 commit、tag object、编译器参数和 EXE SHA256 以只读
`bin\6.0.8.build.txt` 为准。随后只能创建新的 `6.0.8@N` NML/输出，旧 NML、
旧输出和旧 tag 均不得修改。
