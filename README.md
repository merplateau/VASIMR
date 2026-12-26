# Working on the paper

Use main in D:/Projects/VASIMR. The VASIMR PEC examples target v6.1.24;
the archived unified VASIMR/Mirror baseline remains v6.1.1.
See PAPER_MAIN.md and examples/paper for the current PEC flow controls and
the preserved historical regressions. Existing tags and data are immutable.

---

# VASIMR / HYPIC ICRH 仿真

本仓库使用 Intel oneAPI `ifx` 编译 Fortran 求解器。NML 根目录由
`config.json` 的 `nmlDir` 指定；本机当前为 `D:\Data\nml\`。

QuanBO-CYL 圆柱局域 PDE 全波求解器的方程、`solverType` 配置、当前验证层级
和未完成边界见 [QUANBO_CYL_DESIGN.md](QUANBO_CYL_DESIGN.md)。缺省
`solverType=0` 保持原 FDFD；`solverType=1` 进入 QuanBO-CYL。当前 VASIMR PEC 算例使用
Level 3 的 paper E+ 动力学闭合、共享辅助场和预条件 GMRES；有流与无流由输入
区分。Mirror 保持原数值选择。具体配置及验证参见 PAPER_MAIN.md。

## 版本、构建与算例的硬规则

一个数值结果必须能唯一追溯为：

```text
NML SHA256 -> case 名 -> EXE SHA256 -> build manifest
           -> annotated Git tag -> Git commit
```

版本化构建严格按以下顺序进行：

1. 完成源码、检查器和文档修改，并提交 Git。
2. 确认工作树干净，创建 annotated tag，例如：

   ```powershell
   git tag -a v6.0.16 -m "VASIMR 6.0.16"
   ```

3. 从这个 exact tag 编译一次正式版本：

   ```powershell
   .\compile1.bat 6.0.16
   ```

4. 创建全新的 `D:\Data\nml\6.0.16@1.nml`。`outputDir`、
   `replayFieldDir`、`replayTrajectoryDir` 必须都以路径分隔符结尾，并指向
   全新的同名目录 `D:\Data\6.0.16@1\`。
5. 运行：

   ```powershell
   .\run1.bat 6.0.16@1 --preflight-only
   .\run1.bat 6.0.16@1
   ```

`compile1.bat` 会拒绝脏工作树、缺少或不匹配的 annotated tag，以及覆盖
已经存在的同版本 EXE/manifest。为保留 Windows Device Guard 赋予可信编译器
输出的系统扩展属性，正式 EXE 直接生成在其最终 `bin` 路径；manifest 仍先在
`tmp` 生成，SHA256 和 manifest 完成后将二者设为只读。任一步失败都会删除不完整
产物。`-d` 只生成 `X.Y.Z-debug.exe`，不能用于正式 case。

`run.bat` 会在启动前核对 tag object、commit、manifest 和 EXE SHA256，检查
NML 三条路径，并拒绝已经存在的输出目录。求解器在任何其它输出之前创建：

- `1input.nml`：启动输入的只读快照；
- `1build_provenance.dat`：case、version、tag、commit、EXE/manifest/NML
  SHA256 和 build type。

源码或编译参数只要可能改变数值结果，就必须提交新 commit、递增 patch
版本并创建新 tag；不得移动旧 tag。仅 NML 参数改变时，可在同一版本下递增
`@N`。某个输出目录一旦被创建，即使启动失败也不复用，改用下一个 `@N`。

## 编译环境

本机脚本使用：

```text
C:\Program Files\Microsoft Visual Studio\18\Community
C:\Program Files (x86)\Intel\oneAPI\setvars.bat
```

如安装位置不同，应在新提交中明确修改构建脚本；编译参数变化也属于新版本。
`compile1.bat` 的正式版本默认 `/O2 /traceback /Qopenmp /Qmkl`。

## 只读验收工具

离线 Python 脚本不参与 solver 启动；运行 solver 只依赖 Windows PowerShell
和 oneAPI 环境。安装 Python 3 后可执行：

```powershell
python src\check_es_manufactured.py
python src\check_fdfd_dielectric.py
python src\check_quanbo_cyl.py
python src\check_quanbo_level0_output.py path\to\fdfd path\to\quanbo_level0
python src\check_quanbo_level1_output.py path\to\cold path\to\level1 --fit-json fit.json
python src\check_quanbo_level2_output.py path\to\cold path\to\level2 --fit-json bank.json
python src\check_internal_source_domain.py
python src\check_hybrid_upstream_target.py
python src\check_density_es_snapshot_manufactured.py
python src\check_mirror_outcome_work.py
python src\check_b0_scaling_mode.py
python src\check_postprocess_ilin.py
python src\check_postprocess_deposition.py
python src\check_plot_particle_distribution.py
.\check_zeta_runtime.bat
python src\check_nml_case_isolation.py D:\Data\nml\6.0.16@1.nml
python src\check_release_provenance.py D:\Data\6.0.16@1
python src\check_physics_validation.py --require-all
```

这些脚本只读取 NML/结果，不修改历史数据。没有 MATLAB 时，
`src\plot_physics_diagnostics.py` 可直接生成 SVG 诊断图。

长算例优先从小型 append-only history 做低频摘要，不读取 replay 或二进制场：

```powershell
python src\summarize_case_history.py D:\Data\6.0.2@4 --tail 20
```

粒子空间分布可由持久的纯 Python 后处理脚本生成，无需 MATLAB 或
Matplotlib。默认使用适合二三十万粒子的对数计数密度；`scatter` 模式复现
`plotTypeP.m` 的散点表达。脚本自动选择最新 `ion_rz_N.dat`，并从算例的
`1input.nml` 读取天线范围与直管、斜扩或突扩壁面：

```powershell
python src\plot_particle_distribution.py D:\Data\6.0.16@3
python src\plot_particle_distribution.py D:\Data\6.0.16@3 --snapshot 5 --style scatter
.\plot_particles.bat 6.0.16@3 --snapshot latest
```

摘要同时报告严格在线 `CV/S` 门槛和较宽松的实际稳态证据；后者只帮助判断，
不会自动终止算例，也不替代密度/沉积空间形状检查。

## 运行资源约束

本机 32 GB RAM，solver 硬并发上限为 4；这不是要求跑满。长耦合算例默认不
超过 2 路，并在启动前检查可用内存和现有 solver 数量，避免影响 Codex 与
远程桌面。

## 当前验证记录

- [6.0.0 历史诊断](PHYSICS_VALIDATION_6.0.0.md)：保留开发期物理证据，但其
  后期 EXE 缺少完整 commit/tag/hash 映射，不作为可复现发布锚点。
- [6.0.1 发布记录](PHYSICS_VALIDATION_6.0.1.md)：保留首次 tagged build 与
  启动预检失败的历史。
- [6.0.2 发布验证](PHYSICS_VALIDATION_6.0.2.md)：上一版 tagged build、全新
  case 谱系和发布验收门槛。
- [6.0.3 介电被动性修复](PHYSICS_VALIDATION_6.0.3.md)：实轴色散函数尾部修复、
  warm-ion 被动性制造解和逐次 FDFD 在线本构健康记录。
- [6.0.4 内部源统一边界](PHYSICS_VALIDATION_6.0.4.md)：将内部注入面统一为
  PIC、密度/矩、Es 与 FDFD 密度的共同上游边界，并保持 `z_inject_plane=zs`
  的旧边界源路径。
- [6.0.5 启动器发布闭环](PHYSICS_VALIDATION_6.0.5.md)：把同根 `run1.bat`
  纳入 Git，确保 worktree 内的启动命令只能选择同一发布目录中的 EXE 与 manifest。
- [6.0.6 镜前做功因果诊断](PHYSICS_VALIDATION_6.0.6.md)：按首次镜前结局在线累计
  RF/Es 做功，并让密度/Es 快照检查器理解内部注入面。
- [6.0.7 fixed-B / locked-resonance 扫频语义](PHYSICS_VALIDATION_6.0.7.md)：保持旧 NML
  默认行为，同时输出多冷共振根、轴向 `omega/Omega_ci` 与实际入口离子等效流率。
- [6.0.8 可追溯物理账本与 Ilin 扫参后处理](PHYSICS_VALIDATION_6.0.8.md)：记录外部
  资源 hash、在线粒子动量/能量结局、沉积格式，并分离 plasma loading、medium
  loading、出口离子能量和每注入离子吸收能量。
- [6.0.9 天线源归一化与受门禁直角扩张](PHYSICS_VALIDATION_6.0.9.md)：记录逐模
  天线源范数、二维阶跃几何口径、制造回归和仍未解除的耦合运行门禁。
- [6.0.10 Ilin 式混合上游靶](PHYSICS_VALIDATION_6.0.10.md)：PIC 从磁峰后注入，
  FDFD 在注入面上游使用磁通映射解析密度及解析温度/速度，下游切换为 PIC 闭合。
- [6.0.11 Device Guard 构建落盘修复](PHYSICS_VALIDATION_6.0.11.md)：保留
  Windows 为可信编译器输出附加的系统信任属性，同时维持不可覆盖、tag/commit/hash
  一致的发布约束。
- [6.0.12 耦合直角突扩发布](PHYSICS_VALIDATION_6.0.12.md)：解除 Es/RF 的二维
  mask 门禁，用磁镜后注入基线做突扩几何单变量对照；MCC 仍保持显式门禁。
- [6.0.13 mask-Es 端点安全修复](PHYSICS_VALIDATION_6.0.13.md)：用显式邻点
  存在性判断替代非短路 `.and.`，修复 debug 冒烟发现的出口 `iz+1` 越界。
- [6.0.14 非导体等离子体–真空阶跃](PHYSICS_VALIDATION_6.0.14.md)：修复把内部
  介质肩部误当轴向 PEC 端盖的区域编码，恢复跨介质阶跃的 Maxwell 方程。
- [6.0.15 阶跃界面构建修正](PHYSICS_VALIDATION_6.0.15.md)：修复 6.0.14 编译
  发现的 use-associated 名称冲突；6.0.14 未生成可执行文件或算例。
- [6.0.16 共享阶跃索引修正](PHYSICS_VALIDATION_6.0.16.md)：使用已验证并存入
  `nz_vac(1)` 的全局网格索引；6.0.15 未生成可执行文件或算例。
- [6.0.17 注入背景密度参数化](PHYSICS_VALIDATION_6.0.17.md)：把 PIC 初始密度、
  连续注入 CDF 和 FDFD 上游解析靶共用的保护背景加入 `injectionConfig`，缺省值
  保持 `1.0d17 m^-3`，允许新算例显式降低而不破坏旧 NML。

### Right-handed quarter-turn sources (v8.0.1)

Set `iswitch_antenna_type=4` for a single strip per side or `12` for two
series-fed strips per side. The corresponding half-turn types remain 1 and 11.
Keep `la` as the axial winding length in metres. Type 12 uses the same
`spacing_th` and peak current per strip as type 11. Type 4 ignores spacing.

The winding phase is exp(-i m pi (z-z1)/(2 la)). The opposed return leg
remains pi away, so even modes vanish. Type 12 multiplies each odd harmonic
by 2 cos(m spacing_th/(2 ra)). The azimuthal current, including the two
ends, follows from the staggered difference i r (Jz[j]-Jz[j-1])/(m dz).
For the compatible odd-mode sum, use mTruncation=1 with type 4 or
1, 3, 5, 7, 9 with type 12. Run `python3 src/check_quarter_turn.py`
with gfortran to check the modal phase, amplitude and discrete continuity.
