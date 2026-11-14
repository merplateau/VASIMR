from pathlib import Path
import numpy as np,json
R=Path(__file__).resolve().parents[2];O=R/'output/vasimr_gaussian_tail_20261114';F=R/'data/vasimr_gaussian_tail_20261114/export';B=R/'output/vasimr_axis_restore_20261114'
old=[json.loads((B/f'case{i}.json').read_text()) for i in [3,4]];new=[json.loads((F/f'case{i}.json').read_text()) for i in [13,14]];po=np.sum([a['species_W'] for a in old],axis=0);pn=np.sum([a['species_W'] for a in new],axis=0);so=sum(a['source_W'] for a in old);sn=sum(a['source_W'] for a in new)
a,b=[np.load(B/f'case{i}_plots.npz') for i in [3,4]];c,d=[np.load(F/f'case{i}_plots.npz') for i in [13,14]];r,z=a['r'],a['zcell'];rc=(r[1:]+r[:-1])/2;roi=(z[:,None]>.21)&(z[:,None]<.38)&(rc[None,:]>.035)&(rc[None,:]<.09);q0=a['ion_cell'].astype(float)+b['ion_cell'];q1=c['ion_cell'].astype(float)+d['ion_cell'];inp=json.loads((O/'input_checks.json').read_text())
rep=dict(cases=new,source_version='6.1.33',numerical_code_unchanged=True,main_commit='c09284fa8bd0a9571f6b4071a037cdd12289d282',sigma_r_m=.020,join_width_m=.005,temperature_anchor_Neff=50,density_anchor_above_old_floor_factor=2,before=dict(source_W=so,species_W=po.tolist()),after=dict(source_W=sn,species_W=pn.tolist(),gap_W=float(sn-pn.sum())),relative_species_change=(pn/po-1).tolist(),relative_source_change=sn/so-1,roi=dict(z_m=[.21,.38],r_m=[.035,.09],net_W=[float(q[roi].sum()) for q in [q0,q1]],absolute_W=[float(abs(q[roi]).sum()) for q in [q0,q1]],relative_L1_change=float(abs(q1-q0)[roi].sum()/abs(q0)[roi].sum())),native_runtime_inputs_verified=True,raw_residuals=[a['raw'] for a in new],conclusion='Gaussian input removes the profile hard fill, but the principal nozzle bands remain. This combined n/T input sensitivity test does not identify separate n-versus-T causality or certify physical correctness.',spectral_screening=dict(old_kL_rms_per_m=[15.851,12.058],new_kL_rms_per_m=[56.804,135.75],new_high_k_energy_upper_bound=[.051627,.29484],note='Production geometry-weighted L diagnostic; upper bound is not measured out-of-band energy. Density-weighted gradient audit is supplemental, not a replacement.'))
(O/'validation.json').write_text(json.dumps(rep,indent=2)+'\n')
md=f'''# VASIMR 径向高斯填充输入对照

按用户要求只修改新的源输入快照，没有修改 Fortran 数值代码，没有重新编译。继续使用 6.1.33，数值源码提交 `4c79a2777d82eee4446365011c20871b60900b3e`；main 仍为已提交验证记录的 `c09284f`。程序 SHA256 为 `d23b383ca373d21b7a58d347fe475a8556aa05b3319476f5c87130f2f06131fc`。

新算例 `6.1.33@13`（m=-1）、`6.1.33@14`（m=+1），181×301 网格、相同1A天线、560kHz、原流速、磁场、电子温度、PEC及恢复后的旧轴线处理。初值与原尺寸参考一致；同一J=8/NH=8拟合文件。原输入和旧结果保持不变，论文未改。

## 输入处方

只处理 z≥0.21m 喷管中需要径向外推的尾部。

- 密度：可信边缘取原密度仍高于两倍旧下限的最外节点；较大密度的原数据逐值保留。向外延续高斯尾部，渐近值1e7m^-3为旧输入中已有的最小正密度，不再保持5.359e16m^-3的平台。
- 两方向离子温度：衔接点取 Neff≥50、两个温度均大于3eV的最外可信节点。20附近的边缘点已可能混入3eV回退，初版输入外推时曾暴露出纵向条纹，因此在任何正式求解之前采用了这一统计裕量。初版未用于计算。
- 高斯宽度 sigma_r=20mm，约24个细径向网格；5mm区间让局部拟合斜率平滑过渡到高斯斜率。温度渐近3eV。
- 上游、可信核心、流速及其源文件、B0、天线和边界逐值保留。密度只改密度文件第8块，温度只改矩文件第8/9块；其他记录不改。

对径向边缘 r_a 外的 d=r-r_a，实际使用

    f(d)=f_base+(f_a-f_base)*exp[ s_a*L*sqrt(pi)/2*erf(d/L)-d²/(2sigma²) ]。

s_a 为最后五个可信径向点的 log(f-f_base) 拟合斜率，密度斜率不取正值。该形式保留边缘值和拟合斜率，远尾部为宽高斯。它不是对电场或沉积结果做滤波。温度高斯处理和密度高斯处理使用各自的数据可靠性边界，不能理解为只修改 Neff<20 的节点。

本次改变密度节点{inp['changed_density_nodes']}个、温度节点{inp['changed_temperature_nodes']}个。文件用17位小数科学记数输出，回读后浮点值完全一致。所有未改变的块和节点、上游和流速均作精确比较；更改区域保持正密度、正温度和各向异性比上限。

## 运行核验

两模态分别48/47次迭代，原始残差 {new[0]['raw']:.4e}/{new[1]['raw']:.4e}。实际输出密度及更改后的离子温度与新快照一致，温度核对遵循原输出精度；未改核心的运行温度与旧算例逐值相同，保留原有各向异性处理。流速、电子温度、几何及复数天线电流逐值一致，PEC及旧轴线条件仍满足。

在 z=0.28m、r=43.333mm，原来的 Ti_parallel=Ti_perp=3eV，现为约12.65/27.89eV，随后向外连续衰减。输入剖面中原温度断崖及密度平台已替换。

## 沉积结果

|量|原填充（mW）|高斯填充（mW）|
|---|---:|---:|
|天线功率|{so*1e3:.6f}|{sn*1e3:.6f}|
|离子功率|{po[0]*1e3:.6f}|{pn[0]*1e3:.6f}|
|电子功率|{po[1]*1e3:.6f}|{pn[1]*1e3:.6f}|

离子总功率变化{(pn[0]/po[0]-1)*100:.3f}%，电子变化{(pn[1]/po[1]-1)*100:.3f}%。高斯算例天线减物种功率和为{(sn-pn.sum())*1e6:.6f}微瓦，保留恢复强制轴线后已有的小功率差。

喷管 z=(0.21,0.38)m、r=(0.035,0.09)m：净离子功率从{q0[roi].sum()*1e3:.6f}变成{q1[roi].sum()*1e3:.6f}mW，绝对功率积分从{abs(q0[roi]).sum()*1e3:.6f}变成{abs(q1[roi]).sum()*1e3:.6f}mW，局部单元功率的相对L1变化约{rep['roi']['relative_L1_change']*100:.2f}%。

输入跳变已去除，但主要红蓝条带仍存在，一维总沉积分布变化很小。因此，直接填充不是条带的完整解释；此前仅凭其边缘与统计门槛重合，不能进一步认定主体条带由硬填充造成。本次同时改变了尾部 n、Ti_parallel、Ti_perp，尚未分离每个量的影响，不能据此认证条带已经物理正确。

## 新低密度区的场与频带限制

高斯密度尾部使靠壁区域趋近真空，场值较原填充增强。m=+1 的物理节点场峰值约70.6V/m，位于 r=0.146667m、z=0.25m、密度约3.19e10m^-3的近壁区；并不位于主密度区。密度加权的平行场梯度RMS约19.5/12.0m^-1，仅作补充筛查。

生产程序的全几何计权 k_L,rms 增至56.8/135.8m^-1，带外能量上界诊断为5.16%/29.48%。这不是已测得的带外能量比例，且原诊断不按密度加权；低密度近壁大场会显著影响它。密度加权梯度检查也不能替代L算子频带核验。因此本次结果作为指定输入处方的敏感性试算保存，尚不作为最终物理验证结果。

## 文件

FOURIER 新输入：

- D:/Data/resource/vasimr_gaussian_tail_20261114/density_gaussian.dat
- D:/Data/resource/vasimr_gaussian_tail_20261114/moments_gaussian.dat

新运行输入位于同目录 inputs/6.1.33@13.nml 和 @14.nml；原始结果保存在 collected_6.1.33@13/14。输入归档、输出归档和各导出文件的SHA256均已校验。原始填充、原流速文件和所有历史结果未覆盖。
'''
(O/'validation.md').write_text(md);print(json.dumps({k:rep[k] for k in ['before','after','relative_species_change','roi']},indent=2))
