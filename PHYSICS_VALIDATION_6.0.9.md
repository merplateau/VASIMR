# VASIMR 6.0.9：天线源归一化与受门禁的直角扩张

## 版本定位

`v6.0.9` 是安全的开发检查点，不宣称耦合磁喷管已经可以用于正式物理结论。
它在 `v6.0.8` 的可追溯账本基础上完成两件事：

1. 将天线端口阻抗与离散源强度分开诊断；
2. 建立网格对齐直角扩张所需的统一二维几何口径。

`iswitch_wall_expansion=2` 目前仍有运行时门禁：RF、静电场或 MCC 任一开启都会
明确终止。这个限制是有意保留的，因为尚缺真实 mode-2 `set_A`/PARDISO
矩阵残差和空行检查的运行证据。正式耦合解锁放在后续版本，不通过改 NML 绕过。

## 天线源口径

初始化只建立天线几何，不再在全局 `m` 未定义时生成模态源。每次 FDFD 刷新增
`1antenna_source_history.dat`，逐个已求解模态记录

```text
S_J,m = 2*pi*integral(|J_m|^2*r dr dz)
```

以及三个电流分量、实际峰值端口电流和乘以 `I_peak^2` 后的 applied norm。
现有 plasma loading 仍严格使用 `R_p=2*P_p/I_peak^2`；源范数不是阻抗替代品，
而是用来区分几何/安匝增强与介质响应。

`postprocess_ilin.py` 对 online 稳定尾窗做最后已完成 FDFD refresh 的 as-of 配对，
新增 unit/applied source norm 和 plasma/medium power per source norm。旧算例没有
该文件时显式标为 skipped，不改变旧指标。

当前 type 11 的定义是串联双带、每带流过同一个峰值端口电流。对正式配置的
`m=±1`，其螺旋源振幅相对 type 1 约为 1.887，单凭相干源增强就可能产生约
3.56 倍功率/负载。因此后续天线比较必须同时报告端口阻抗、源归一化响应、
模态截断收敛及各构型相应的铜阻假设。

## 直角扩张几何

扩张模式定义为：

- `iswitch_wall_expansion=0`：旧直管，保留原路径；
- `iswitch_wall_expansion=1`：旧粒子-only 斜壁，继续要求 RF/Es/MCC 关闭；
- `iswitch_wall_expansion=2`：网格对齐直角扩张，目前受耦合运行门禁。

模式 2 复用两段同轴圆柱区域，区分入口半径和最大半径，并建立
`nr_wall(z)`、`plasma_active_mask(r,z)` 及统一的节点面积/体积权重。
扩张位置、入口半径和最大半径都必须落在网格节点，最大半径必须在金属边界内。

以下模块已经使用同一个二维 mask：

- 解析初始密度、初始粒子权重、入口 CDF 和注入流率；
- 粒子 CIC、密度守恒、floor、圆柱平滑和速度/温度统计；
- Boltzmann 电子闭合的静电场；
- FDFD total/species dielectric tensor 与局部壁/肩部法向处理；
- total/species/mode、正负和区域功率积分；
- 粒子壁、直角肩部和出口分类。

文件定义初始密度尚无全半径二维 mask schema，因此模式 2 会明确拒绝该输入。
MCC 仍是全局非局域配对模型；即使后续接口解锁，也不能据此宣称扩张段碰撞物理
已经验证。

## 物理边界

直角扩张只提供下游几何容纳，不自动构成磁喷管。真正的磁喷管还要求扩张区的
`Br`、`Bz` 来自近似无散的二维磁场资源。只给轴向 `Bz(z)` 添加负斜率而没有
相应 `Br` 不构成物理一致的喷管。

## 发布门禁

除 `v6.0.8` 的既有回归外，本版本增加：

```powershell
python src\check_antenna_source_diagnostics.py
python src\check_coupled_step_geometry.py
python src\check_step_density_es.py
python src\check_step_fdfd.py
python src\check_postprocess_ilin.py
```

正式发布仍执行：

```text
commit -> annotated tag v6.0.9 -> compile1.bat 6.0.9
```

随后只创建全新的 `6.0.9@N` NML 和同名输出目录。mode-2 geometry-only 冒烟
只能验证几何、粒子边界、有限性和账本，不能作为 RF 耦合或推进性能结果。
