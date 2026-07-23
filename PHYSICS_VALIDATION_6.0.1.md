# VASIMR 6.0.1 发布与物理验证计划

> 历史状态：`v6.0.1` 已成功构建，但 `6.0.1@1` 在求解器启动前因
> `run.bat` 的 Windows 尾反斜杠参数解析问题被预检拦截；输出目录从未创建。
> 标签、EXE、NML 和启动日志均保持不变，不移动标签、不复用 case。修复和
> 实际验收已迁移到 [6.0.2 发布验证](PHYSICS_VALIDATION_6.0.2.md)。

6.0.1 是第一条按“Git tag、EXE hash、NML hash、输出 provenance”完整追溯的
验证线。所有 `6.0.0@*` 只保留为开发历史；不再新增、复跑或把其中任何后期
结果追认为发布锚点。

本文档不把自身 commit 写死在同一个提交中。精确身份由 annotated tag
`v6.0.1`、`bin\6.0.1.build.txt` 和每个输出目录的
`1build_provenance.dat` 共同记录。

## 1. 发布纪律

正式运行只能按下列顺序发生：

1. 源码、检查器和文档通过制造解、Python 语法与 Fortran `/syntax-only`
   检查；
2. 提交全部预期改动，使工作树干净；
3. 创建 annotated tag `v6.0.1`，且 tag peeled commit 必须等于 HEAD；
4. 执行 `.\compile1.bat 6.0.1`，生成唯一且只读的 `6.0.1.exe` 和 build
   manifest；
5. 再创建全新的 `6.0.1@N.nml`，三条输出/回放路径均为同名且不存在的目录；
6. 先运行静态 `@1`；通过后才允许启动长程 `@2/@3`。

任何影响数值结果的源码或编译参数变化都进入新 commit、`v6.0.2` 和
`6.0.2@N`，绝不移动 `v6.0.1`。输出目录一旦创建，即使启动失败也视为已占用。

## 2. 6.0.1 新增的发布级防护

- `compile1.bat` 拒绝脏工作树、非 annotated tag、tag/HEAD 不一致和覆盖既有
  版本；debug 产物使用 `X.Y.Z-debug`，不能运行正式 case。
- `run.bat` 核对 tag object、commit、build type、EXE SHA256、manifest
  SHA256 和 NML SHA256；运行不要求当前 HEAD 仍停在旧 tag。
- PowerShell 与 Python 两套 NML 隔离检查都要求路径与 case 同名、以分隔符
  结尾；已存在的输出目录不能再次启动。
- Fortran 用无条件 `mkdir` 原子抢占新输出目录，并在任何普通输出前保存
  `1input.nml` 和 `1build_provenance.dat`。
- 在线 schema 增至 71 列：`numerical` 只计入注入粒子、用于 inlet fate
  closure；`numerical_all` 覆盖初始填充和注入粒子的全部数值损失。
- mover 与 MCC 都在同一步、功率账累加前检查位置/速度/做功有限性和
  `|v|<0.1c`；异常立即终止，不能先污染沉积、统计或能量账。
- FDFD 在 PARDISO 前检查动理学系数、最终介电/电导张量有限性；模型 3 只
  计算动理学离子极点，不再求未使用且可能溢出的动理学电子 `Ak/Bk`。
- 粒子入口 CDF 与有效源面积使用同一个离散环带 measure，并在环带内按
  `r²` 反演；`n0_set` 和解析峰值必须高于 `1e17 m^-3` 背景，积分模式还要求
  `n0_set=max_density_set`。
- 粒子壁半径必须与 FDFD/源的径向网格节点重合，避免新生粒子直接落在壁外。
  简单斜率扩张参数必须有限且产生真实扩张；该功能仍只允许 RF/Es/MCC 全关。

生产 RF 闭合只允许天线给定的固定 `k_parallel=k_constant`。本轮不实现局域
`k_parallel` 求根，也不把它引入额外不确定性。

## 3. 新算例谱系

迁移只改变注释、case 名和三条同名路径，不改变来源 NML 的物理/数值参数。

| 新算例 | 只读来源 | 来源 NML SHA256 | 用途 |
|---|---|---|---|
| `6.0.1@1` | `6.0.0@48`（与 @45 物理配置等价） | `9D368C44D7DE692967FCCB003F518749119BFE905733B52DA85BB31AA5E7A20A` | 1 period、100 step 光滑轴静态回归 |
| `6.0.1@2` | `6.0.0@46` | `DDD6C3C01E7B293830D01A159AD8F6E93EEFAABBAB181A3FFCCA9638CD0C8209` | 上游入口源，最多 600 periods |
| `6.0.1@3` | `6.0.0@47` | `6C702E7E10E5DF3EEBDBA006828EAEE398C0CAFF4F829D85748BC7BAC6093DD4` | 下游内部源、高宏粒子统计，最多 500 periods |

旧 `6.0.0@45/@48` 均只生成过少量空/不完整文件，没有在线矩阵和正常结束
状态；`@46/@47` 只有 NML、未运行。它们均不作为验收结果。

## 4. 验收门槛

### 4.1 `6.0.1@1` 静态门槛

- 正常结束且 `final_it=100`、`periods=1`；
- 71 列在线矩阵全部有限；
- PARDISO 相对残差 `<1e-8`；
- 物种张量闭合 `<1e-10`，物种/介质功率闭合 `<1e-10`；
- 空间积分/物种功率相对差 `<1e-8`，各被动介质功率非负；
- 光滑轴关系 `||Etheta-i*m*Er_axis||/||E_perp,axis|| <1e-8`；
- `R_FDFD_plasma_spatial` 相对历史 `6.0.0@38` 变化 `<1%`。

### 4.2 `6.0.1@2/@3` 长程门槛

- 有合法 `1run_status.dat`，只接受正常最大步结束或程序自己的收敛退出；
- `simulation_converged=1`；20 个 RF-on 样本中四个量的最大 `CV<3%` 且
  端点漂移 `S<3%`，并连续保持 80 periods；四个量是粒子 loading、FDFD
  loading、每活跃粒子能量、活跃粒子库存；
- 离线再用最后 28 个样本构成 9 个连续 20-sample 库存窗口，每窗仍满足
  `CV/S<3%`；
- 所有 FDFD solve 的残差、张量/功率闭合、被动性和轴残差通过；
- injected fate 与总数严格闭合，`numerical_all=0`，`P_numeric` 相对物理功率
  足够小；
- 最后三张 50-period 密度/Es 快照连续，检查有限性、非负密度、Es 重建、
  柱坐标库存、归一化形状漂移、局部粗糙度和 checkerboard 指标。

`@3` 可以在持续满足收敛门槛后提前结束，或恰好到 500 periods。任何“看起来
比较平”的人工停止都不算正常结束。

## 5. 验收命令

```powershell
python src\check_es_manufactured.py
python src\check_fdfd_dielectric.py
python src\check_nml_case_isolation.py `
  D:\Data\nml\6.0.1@1.nml `
  D:\Data\nml\6.0.1@2.nml `
  D:\Data\nml\6.0.1@3.nml
python src\check_release_provenance.py `
  D:\Data\6.0.1@1 D:\Data\6.0.1@2 D:\Data\6.0.1@3
python src\check_physics_validation.py --require-all
```

`check_physics_validation.py` 内部沿用逻辑槽 45/46/47，但其真实目录映射为
`6.0.1@1/@2/@3`；历史显式路径仍指向只读的 6.0.0 结果。

## 6. 物理解释边界

6.0.1 的目标是先区分已确认代码伪影、数值不稳定和可信的几何/输运趋势，
不是宣称已经复现装置：

- 纯磁历史基线表明穿镜约 97%，旧 Es 可把它压至约 52%，所以过度反射不能
  全归因于磁镜；修复后的历史 Es 回升至约 84%，但仍未达到库存稳态。
- 直管历史对照的下游出口约 3.12%、下游撞壁约 60.77%；粒子专用扩张壁将
  出口提高到约 9.41%、撞壁降到约 48.81%，证明几何截断重要，但它不是
  自洽磁喷管，不能用于可信推力或沉积电阻。
- 历史静态 FDFD 的线性残差、`I²` 缩放和物种功率闭合较好，密度/频率给出
  弱正趋势；但模型 3/4 的电子 loading 相差约 25 倍，仍是主要物理不确定性。
- 当前没有有限厚石英/陶瓷、开放端口/PML、天线复端口功率和边界 Poynting
  闭合，绝对电阻仍是内部 plasma loading 定义，不是装置匹配网络阻抗。
- 下游内部源是吸收 reservoir，而 Es 法向边界仍在全域左端，源面并非完全
  自洽；`@2/@3` 差异主要用于边界敏感性诊断。

因此在 `@1/@2/@3` 全部通过前，不声称 Ilin Figure 10/11 已复现；通过后也只
能与其揭示的吸收区、密度/频率/流量趋势做定性比较。定量对照仍需要共同磁
喷管掩膜、端口能量闭合、介质管壁和独立网格/宏粒子/时间步收敛。

## 7. 主机约束

solver 硬并发上限为 4，但长耦合运行默认最多 2 路。启动前必须检查现有进程、
可用 RAM 和 CPU 效率；任何并发策略都不得使 Codex 或 UU 远程失去响应。
