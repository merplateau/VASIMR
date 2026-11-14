from pathlib import Path
import json,numpy as np
R=Path(__file__).resolve().parents[2];O=R/'output/vasimr_axis_restore_20261114';E=R/'data/vasimr_axis_restore_20261114/export';b=json.loads((E/'build.json').read_text(encoding='utf-8-sig'));c=[json.loads((O/f'case{i}.json').read_text()) for i in range(1,5)]
full=c[2:];power=np.sum([x['species_W'] for x in full],axis=0);source=sum(x['source_W'] for x in full);gap=source-power.sum()
d=np.load(O/'case3_plots.npz');j=np.argmin(abs(d['z']-.24));q=np.array(d['point_ion'][j,:5]);field=abs(d['pointplus'][j,:5]);v30=json.loads((R/'output/vasimr_axis_history_20261114/field_comparison.json').read_text());old=next(x for x in v30['cases'] if x['case']=='6.1.30@14')
report=dict(version='6.1.33',checkpoint=b['checkpoint'],source_commit=b['commit'],exe_sha256=b['exe_sha256'],legacy_axis_boundary_rows_verified_against_3f9c8d6=True,legacy_binary_regression_byte_identical=True,full_mesh=[181,301],full_iterations=[48,47],source_W=source,species_W=power.tolist(),gap_W=float(gap),relative_gap=float(abs(gap)/source),full_mode_gaps_W=[x['gap_W'] for x in full],near_axis_at_z0p24=dict(r_m=d['r'][:5].tolist(),restored_point_Eplus_abs_Vpm=field.tolist(),restored_ion_node_Wpm3=q.tolist(),before_v30_point_Eplus_abs_Vpm=old['sample_point_Eplus_abs_Vpm'],before_v30_ion_node_Wpm3=old['sample_ion_node_work_Wpm3']),all_cases=c,scope='Restore original axis electric equations, explicit native axis columns, auxiliary three-point regularity and no direct axis warm feedback; retain modern non-axis interfaces/material/source and PEC.',qualification='Strong historical axis rows do not retain the modern exact variational power identity. Residual power mismatch is recorded without rescaling or clipping.')
(O/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
md=f'''# 恢复旧 main 轴线处理后的 VASIMR 复算

已先按原文提交：`6c1ef927026dcc85854e255511db36c5e4063e8b`，消息为“修改了轴线辅助变量边界，但是没修好”。恢复实现提交 `{b['commit']}`，发布 **6.1.33**，保留旧标签及结果。

## 恢复范围

新显式选项 region9CutCellInterface=8 恢复 main `3f9c8d6` 的强制电场轴线行：Er(dr/2)=Er(3dr/2)，Etheta(0)=im[1.5Er(dr/2)-0.5Er(3dr/2)]，Ez(0)=0。保留原生轴线 Etheta 列，由强制行确定其值，不再把其残差经共轭投影回注到相邻 Er 行。撤去后来新增的独立节点冷离子轴线质量反馈和直接轴线暖差反馈。

辅助变量恢复原路径，活动模态使用 3u0-4u1+u2=0，非活动模态轴线为零。旧 main 同样保留的有符号轴线电流/功率诊断仍输出，不人为清零。冷矩阵、完整耦合矩阵和预条件器都保留相同的强制轴线行。

本次不是整套代码退回旧版本：非轴线的 curl、材料积分、管壁/突扩接口及兼容天线源继续保留。PEC 和原来的冻结密度、离子两方向温度、电子温度、磁场、流速、天线参数及 1A 峰值电流保持不变。

## 验证

直接提取并编译 `3f9c8d6` 原始 Region==10 代码，与新生产例程逐项比较，两种模态的恢复矩阵行完全一致；无关行、辅助行、重复调用和历史选项不变检查通过。实际初始化程序读取全部五套新输入通过。Intel/MKL 生产编译通过；旧选项同输入的原始场文件与 v6.1.32 逐字节一致。

新算例：61×301 的 `6.1.33@1/2`；181×301 的 `6.1.33@3/4`；旧路径回归 `6.1.33@7`。原尺寸初值与前一组参考相同，输入资源及初值均有哈希核对。原始复数电流和背景剖面也与修改前逐值核对相同。

完整网格 m=-1/+1 分别迭代 48/47 次，原始残差 {full[0]['raw']:.4e}/{full[1]['raw']:.4e}。原始场中 Er、Etheta 轴线约束相对误差约 1e-15；Ez 轴线和 PEC 切向场为零。

## 轴线结果

z=0.24m 时，恢复后的同一定义局域圆极化场幅值前五个径向节点为：

    r / mm: {np.array2string(d['r'][:5]*1000,precision=4)}
    |E+| / V/m: {np.array2string(field,precision=6)}
    signed ion node work / W/m³: {np.array2string(q,precision=6)}

旧兼容轴线 v6.1.30@14 的轴线/首个正半径节点幅值为 2.158811/0.411178 V/m；上一轮弱式 v6.1.32@5 为 0.568667/0.014366 V/m；恢复后为 {field[0]:.6f}/{field[1]:.6f} V/m。轴线突跳和正功率细带明显消除，负功率带保留。图使用原始网格，无平滑或功率裁零。

本次局部 E+ 始终按实际磁场方向计算 (bz_hat Er+i Etheta-br_hat Ez)/sqrt(2)，没有把 C/M 投影值和节点场混用。轴线两种定义在 Bz>0 时同属此精确定义；离轴图亦使用真实背景方向。

## 功率

|量|两模态合计（mW）|
|---|---:|
|天线功率|{source*1e3:.9f}|
|离子功率|{power[0]*1e3:.9f}|
|电子功率|{power[1]*1e3:.9f}|
|天线减物种功率和|{gap*1e3:.9f}|

总功率差为 {abs(gap)*1e6:.6f} 微瓦，相对 {abs(gap)/source*100:.6f}%。单模态功率差分别 {full[0]['gap_W']*1e6:.6f}/{full[1]['gap_W']*1e6:.6f} 微瓦，相对 {full[0]['relative_gap']*100:.6f}%/{full[1]['relative_gap']*100:.6f}%，合计存在正负抵消。

61×301 粗网格的单模态相对功率差为 {c[0]['relative_gap']*100:.6f}%/{c[1]['relative_gap']*100:.6f}%，径向加密后变小，但并非严格为零。这符合强制轴线行不再保留先前配对恒等式的数学限制；本次未用任何功率重标定掩盖差值，也不能据此宣称整个模型已严格守恒或全空间收敛。

新原始结果保存在 FOURIER `D:/Data/resource/vasimr_axis_restore_20261114/collected_6.1.33@N`。下载包和每个导出文件均进行 SHA256 校验。论文和 PDF 未改动。
'''
(O/'validation.md').write_text(md);print(json.dumps({k:report[k] for k in ['source_W','species_W','gap_W','relative_gap']},indent=2))
