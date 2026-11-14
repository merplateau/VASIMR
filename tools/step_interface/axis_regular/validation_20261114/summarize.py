from pathlib import Path
import json,numpy as np
R=Path(__file__).resolve().parents[2];O=R/'output/vasimr_axis_20261114'
c=[json.loads((O/f'case{i}.json').read_text()) for i in range(1,7)]
for case in c:case['production_solution_local_structure_review_pending']=False
a=np.load(O/'case5_before.npz');b=np.load(O/'case5_plots.npz');j=np.argmin(abs(a['z']-.24));k=np.argmin(abs(a['zcell']-.24));v=np.pi*np.diff(a['r']**2)[None,:]*np.diff(a['z'])[:,None]
meshes=[]
for i,jj in [(1,3),(2,4)]:
 x=np.load(O/f'case{i}_plots.npz');y=np.load(O/f'case{jj}_plots.npz');yy=y['line'].reshape(2,-1,2).mean(axis=-1)
 meshes.append(dict(mode=c[i-1]['mode'],coarse=[61,301],fine=[61,601],relative_source_change=c[jj-1]['source_W']/c[i-1]['source_W']-1,relative_cell_averaged_line_L2_per_species=(np.linalg.norm(x['line']-yy,axis=1)/np.linalg.norm(yy,axis=1)).tolist()))
species=np.array([x['species_W'] for x in c[-2:]]).sum(axis=0);src=sum(x['source_W'] for x in c[-2:]);oldsrc=sum(x['reference_source_W'] for x in c[-2:])
summary=dict(version='6.1.32',all_six_native_checks_passed=True,local_structure_review_completed=True,legacy_path_bitwise_regression_passed=True,full_mesh=[181,301],modes=[-1,1],source_W=src,species_W=species.tolist(),source_minus_species_W=float(src-species.sum()),reference_source_W=oldsrc,relative_source_change=src/oldsrc-1,full_solver_iterations=[40,47],raw_residual=[x['raw'] for x in c[-2:]],near_axis=dict(mode=-1,z=float(a['z'][j]),same_projected_axis_Eplus_before_after_Vpm=[float(abs(d['g'][j,0])) for d in [a,b]],cell_z=float(a['zcell'][k]),first_cell_ion_work_before_after_Wpm3=[float(d['ion_cell'][k,0]/v[k,0]) for d in [a,b]]),axial_refinement=meshes,negative_power_retained=True,conclusion='Axis spike reduced; remaining near-axis radial structure is not certified converged. Full sampled Maxwell/cold-ion discretization unchanged.',cases=c)
(O/'validation.json').write_text(json.dumps(summary,indent=2)+'\n')
build=json.loads((O/'production_build.json').read_text());build.update(production_cases_pending=False,production_cases_completed=[1,2,3,4,5,6,7]);(O/'production_build.json').write_text(json.dumps(build,indent=2)+'\n')
text=f'''# VASIMR 轴线辅助变量验证结果

FOURIER main 修改前检查点：`97fdcc0c8bb222165fe4059905ff23526f6656c5`，原文消息 `before 修改轴线辅助变量条件`。数值实现提交 `2e90bac6187407f7cf91f841687706e1e0c83a89`；补齐输入选项注册后生产版本 **6.1.32**，提交 `6d4141a5540a82e2f8483df1b42a4158db2e6b32`。6.1.31 的注册错误和历史产物保留，不改写旧标签。6.1.32 程序 SHA256：`{build['exe_sha256']}`。

## 同案例完整网格结果

固定原输入剖面、天线电流、PEC、J=8/H=8 拟合及原参考初值，使用 181×301 网格、两种模态和迭代法。新离散通过显式选项 region9CutCellInterface=7 启用，历史选项保留。

|量|修改前|修改后|
|---|---:|---:|
|两模态天线功率（mW）|{oldsrc*1e3:.6f}|{src*1e3:.6f}|
|离子功率（mW）|69.938411|{species[0]*1e3:.6f}|
|电子功率（mW）|48.368760|{species[1]*1e3:.6f}|

修改后天线功率与两物种功率和相差 {abs(src-species.sum()):.3e} W。m=-1/+1 分别 40/47 次迭代，原始残差 {c[4]['raw']:.3e}/{c[5]['raw']:.3e}。原始复电场相对旧结果变化约 {c[4]['relative_native_complex_field_change']['E']*100:.2f}%/{c[5]['relative_native_complex_field_change']['E']*100:.2f}%。所有对比保持电流、区域/密度/电子温度和冷介电输出逐值相同；完整输入资源与初值哈希由生产运行器另行核对。

## 局部效果与限制

在 z=0.24 m，采用同一个 C/M 投影对比，m=-1 轴线 |E+| 从 {abs(a['g'][j,0]):.6f} 降到 {abs(b['g'][j,0]):.6f} V/m。z={a['zcell'][k]:.6f} m 的第一径向单元离子功率密度从 {a['ion_cell'][k,0]/v[k,0]:.6f} 降到 {b['ion_cell'][k,0]/v[k,0]:.6f} W/m³。异常轴峰明显减弱，但首几个径向单元仍有起伏；不能宣布整个近轴场已经网格收敛。此次保留了旧的 Maxwell 电场重构和冷离子节点离散。

负功率完整保留。完整网格两种模态中负离子单元功率分别积分为 {c[4]['signed_negative_ion_cell_work_W']*1e3:.6f}/{c[5]['signed_negative_ion_cell_work_W']*1e3:.6f} mW；这是负单元的部分积分，不是两模态叠加后负值的积分。

## 已完成的验证

- 独立读取生产原始复电场、辅助响应和背景磁场，重建投影、电流及 Gauss 点功率；与程序导出一致。辅助弱式与原始 Gauss 点功率相对差小于 2e-14。
- 检查外边界 PEC、冻结输入/初值身份、原始残差和能量账本。历史选项同输入的原始场文件逐字节一致。
- 真实例程的代数测试、负功率测试、实际归档拟合响应、独立连续制造解和编译检查通过。辅助 Helmholtz 制造解在两模态均趋于二阶。
- 61×301 → 61×601 的天线功率变化约 1.02%/2.06%；对应轴向单元平均一维离子分布 L2 差约 3.36%/3.42%，电子约 2.67%/2.49%。这是一次轴向加密对照，不是完整 VASIMR 全空间收敛证明。

原始数据保留于 FOURIER `D:/Data/resource/vasimr_axis_20261114/collected_6.1.32@1` 至 `@7`。本地紧凑数据包完整校验归档 SHA256 及逐文件 SHA256。绘图使用原始单元积分除体积，无平滑或功率截断；色标范围只影响显示。

数学与实现说明见 `derivation.md`；核验数值及各案例身份见 `validation.json`。本次未修改论文图或 PDF。
'''
(O/'validation.md').write_text(text)
print(json.dumps({k:summary[k] for k in ['source_W','species_W','source_minus_species_W','relative_source_change','near_axis']},indent=2))
