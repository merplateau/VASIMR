# Hara 径向变权重与 PIC 闭合统计（6.0.18）

## 目的

`6.0.17@3` 的全域 active 粒子数虽达到约 30 万，但共振区、特别是轴附近介电网格的瞬时宏粒子数仍很低。温度由二阶矩与一阶矩平方之差得到，低局部样本量会把统计噪声放大为极端温度各向异性，继而进入离子回旋介电张量。

6.0.18 采用 Hara et al., *Plasma Sources Science and Technology* (2023) 的径向目标权重：

\[
\frac{w(r)}{W_0}=\alpha +(1-\alpha)\frac{r}{R}.
\]

旧算例缺省 `radial_weighting_mode=0`，每个宏粒子的权重仍为 `W0=n_macro`。

## 无碰撞算例中的实现

Hara 原文在粒子向轴线运动且权重大于局部目标权重两倍时复制粒子，并原样复制速度；其 MCC 随机碰撞随后能使副本去相关。当前生产算例 `iswitch_mcc=0`。若在确定性推进器中直接复制位置和速度，副本会永久保持相同轨迹，只增加数组长度，不增加独立温度样本。

因此 6.0.18 对初始粒子和入口新生粒子采用同一目标权重的独立重要性采样。设物理径向离散概率为 \(p_i\)，目标相对权重为 \(g_i=w_i/W_0\)，则采样概率和宏粒子数倍率为

\[
q_i=\frac{p_i/g_i}{Z},\qquad Z=\sum_i\frac{p_i}{g_i}.
\]

宏粒子数变为原来的 \(Z\) 倍，每个粒子携带权重 \(g_iW_0\)。逐环带有

\[
NZq_i g_iW_0=Np_iW_0,
\]

所以物理密度、入口流率和总能量在期望上不变，轴附近增加的是独立生成的粒子，而不是确定性克隆。

变权重已用于：

- 密度、速度矩和能量矩的 CIC 沉积；
- RF、静电、数值和碰撞功率账本；
- 注入、出口、壁面与挡板的粒子数、动量和能量通量；
- 总粒子能量、推力、质量流率和一维能量分布；
- `ion_rz_N.dat` 的第 8 列权重以及加权粒子分布图。

旧 MCC 碰撞算子尚未实现不同权重粒子间的守恒碰撞，因此 `radial_weighting_mode=1` 与 `iswitch_mcc/=0` 会直接报错，避免产生貌似可运行但不守恒的结果。

## 一个 RF 周期统计究竟是什么

FDFD 每 10 个 RF 周期更新一次。在每次更新前，代码连续采样 1 个完整 RF 周期；当前时间步设置下一般包含 100 个 PIC 步。原实现只保存：

\[
\langle u\rangle_T,\quad \langle u^2\rangle_T,\quad
\langle N_{\rm cell}\rangle_T,
\]

即瞬时局部矩量在一个周期内的时间平均。同一个粒子跨 100 步重复出现，并不等于 100 个独立粒子。

6.0.18 新增瞬时 Kish 有效宏粒子数

\[
N_{\rm eff}=\frac{(\sum_p a_p)^2}{\sum_p a_p^2},
\]

其中 \(a_p\) 是粒子权重乘 CIC 权重。先在每个 PIC 步计算瞬时 \(N_{\rm eff}\)，再对一个周期求平均，因此时间上的重复观察不会虚增有效粒子数。

- `dielectric_stat_N.dat` 新增第 13 个二维块 `n_eff_depo`。
- `1statistic_phase_history.dat` 保留每个 PIC 步的 RF 相位、轴上共振点矩量，以及全域瞬时 `N_eff` 范围，不再只留下周期平均。
- `closure_min_effective_particles` 控制动态速度/温度闭合的最低可信度。低于门槛时速度沿用上次闭合值，离子温度使用 `TminLim`，而不是把低可信度随机矩量送入介电张量。

## 首个生产算例

`6.0.18@1` 保持 `6.0.17@3` 的物理工况、网格、天线、磁场和入口参数不变，只启用：

```fortran
radial_weighting_mode = 1
radial_weighting_alpha = 0.5d0
radial_weighting_radius = 0.15d0
closure_min_effective_particles = 20.0d0
```

选择 `alpha=0.5` 是保守的首轮测试：轴上粒子权重为基准的一半，轴附近独立宏粒子数约提高到两倍，不会像 Hara 文中更小的 alpha 那样立即把总计算量提高数倍到十余倍。后续是否降到 `0.25` 应根据 `1statistic_phase_history.dat` 中共振区 `N_eff` 和运行成本决定。
