# VASIMR 6.0.5 启动器发布闭环

`v6.0.5` 的求解器物理源码与 `v6.0.4` 相同，只修复正式发布的启动路径。
`v6.0.4` 已建立不可移动的 annotated tag 并生成过可验证构建，但其独立 worktree
没有纳入 Git 的 `run1.bat`；主工作树中的同名本地 wrapper 会固定调用主工作树的
`run.bat`，因而不能用于选择 worktree-local 的 `6.0.4.exe`。在发现这一点后没有
创建或启动任何 `6.0.4@N` 算例，也没有移动或覆盖 `v6.0.4` tag。

## 修复

- 将 `run1.bat` 和对应 `.gitignore` 例外纳入版本控制。
- wrapper 先加载本机 Intel oneAPI 环境，再通过 `%~dp0run.bat` 调用同一 Git
  worktree 中的严格启动门禁。
- `run.bat` 继续验证 case 版本、annotated tag object、commit、build manifest、
  EXE SHA256、NML SHA256 和全新输出路径；因此不能从相邻工作树误取可执行文件。
- README 的发布示例和验收命令递增到 `6.0.5`。

任何正式算例都必须在 `D:\Projects\VASIMR-worktrees\6.0.5` 中运行：

```powershell
cd D:\Projects\VASIMR-worktrees\6.0.5
.\run1.bat 6.0.5@1 --preflight-only
.\run1.bat 6.0.5@1
```

## 算例顺序

| 算例 | 只读来源 | 用途 |
|---|---|---|
| `6.0.5@1` | `6.0.3@1` | `zsrc=zs` 的 1-period 兼容与 provenance 回归 |
| `6.0.5@2` | `6.0.3@2` | 内部源短程；验证上游 PIC/FDFD/Es 在线诊断 |
| `6.0.5@3` | 通过 `@2` 后新建 | 20–30 万 active 粒子的内部源动态闭合验证 |

短程门禁通过后才创建高统计长程算例。`v6.0.5` 仍沿用 `v6.0.4` 的内部源统一
边界、固定天线 `k_parallel` 和所有制造测试；不加入局域 `k_parallel` 根求解、
磁喷管或新天线。
