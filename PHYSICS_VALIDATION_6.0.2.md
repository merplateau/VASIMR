# VASIMR 6.0.2 发布与物理验证

`v6.0.2` 接替未进入求解器的 `v6.0.1`。`6.0.1@1` 在启动预检中暴露了
Windows 批处理路径解析问题：`%~dp0` 以反斜杠结尾，作为 `git -C` 的带引号
参数时破坏了参数边界。标签、manifest 和 EXE 本身保持不变，且
`D:\Data\6.0.1@1\` 从未创建；旧 NML 与启动日志只作为失败证据保留。

修复不移动 `v6.0.1`，而是进入新提交、annotated tag `v6.0.2` 和重新构建的
`bin\6.0.2.exe`。`run.bat` 现在使用无尾反斜杠的 Git 根目录，并提供
`--preflight-only`，用于在不启动求解器的情况下验证 tag、commit、manifest、
EXE hash、NML hash 和新输出路径。

## 不可变谱系

| 新算例 | 只读来源 | 来源 NML SHA256 | 用途 |
|---|---|---|---|
| `6.0.2@1` | `6.0.0@48` | `9D368C44D7DE692967FCCB003F518749119BFE905733B52DA85BB31AA5E7A20A` | 1 period、100 step 光滑轴静态回归 |
| `6.0.2@2` | `6.0.0@46` | `DDD6C3C01E7B293830D01A159AD8F6E93EEFAABBAB181A3FFCCA9638CD0C8209` | 上游入口源，最多 600 periods |
| `6.0.2@3` | `6.0.0@47` | `6C702E7E10E5DF3EEBDBA006828EAEE398C0CAFF4F829D85748BC7BAC6093DD4` | 下游内部源、高宏粒子统计，最多 500 periods |

迁移只允许改变注释、case 名和 `outputDir`、`replayFieldDir`、
`replayTrajectoryDir` 三条同名路径。任何物理或数值参数变化都必须使用新的
case，并记录其目的；源码或编译参数变化继续递增 patch 版本。

## 发布顺序

1. 提交全部预期修改并确认工作树干净。
2. 创建不可移动的 annotated tag `v6.0.2`。
3. 执行 `.\compile1.bat 6.0.2`，保留只读 EXE 和 build manifest。
4. 创建、隔离检查并设为只读的 `6.0.2@1.nml`。
5. 先执行 `.\run1.bat 6.0.2@1 --preflight-only`，确认不创建输出目录。
6. 再执行 `.\run1.bat 6.0.2@1`。静态门槛全部通过后才创建/运行 `@2/@3`。

## 验收门槛

`6.0.2@1` 必须正常结束于 100 steps / 1 period，71 列在线诊断全部有限，
PARDISO 相对残差小于 `1e-8`，介质张量与物种/空间功率闭合满足既有门槛，
光滑轴残差小于 `1e-8`，并且空间等离子体电阻相对历史 `6.0.0@38`
变化小于 1%。

`6.0.2@2/@3` 必须由程序正常结束且 `simulation_converged=1`，在线 20 样本
与离线 28 样本保持窗均满足四分量 `CV/S < 3%`；所有 FDFD、粒子 fate、
数值损失和最后三张 50-period 密度/Es 快照门槛均须通过。人工停止不算收敛。

在三个发布算例全部通过前，不声称复现 Ilin Figure 10/11。即使通过，当前模型
仍缺少有限厚石英/陶瓷、开放端口/PML、独立天线端口功率和完整 Poynting 闭合，
因此等效电阻仍是内部 plasma loading，不是装置端口阻抗。本版本继续只使用
天线给定的固定 `k_parallel=k_constant`，不引入局域 `k_parallel` 求根。

## 检查命令

```powershell
python src\check_es_manufactured.py
python src\check_fdfd_dielectric.py
python src\check_nml_case_isolation.py D:\Data\nml\6.0.2@1.nml
python src\check_release_provenance.py D:\Data\6.0.2@1
python src\check_physics_validation.py --require-all
```
