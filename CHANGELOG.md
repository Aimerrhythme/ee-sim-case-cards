# CHANGELOG

格式：`YYYY-MM-DD` · 新增/修改 · slug · 简述

## 2026-12-14
- 新增 · `induction-motor-dol-start` · 异步电机直接启动案例卡（电机接续 motor-vf：4 极 Y 接 380 V / 50 Hz，Rs = 2.2 Ω、Rr = 1.8 Ω、Lls = Llr = 0.012 H、Lm = 0.24 H、J = 0.04 kg·m²；T 型等效电路：15 N·m 额定 s = 0.035724、1446.414 r/min、4.913894 A、cosφ 0.7778，空载 2.770161 A，堵转 26.334775 A（5.36 倍）、cosφ 0.4600，堵转转矩 21.613747 N·m（1.44 倍），最大转矩 43.066674 N·m @ s_m = 0.234388（2.87 倍）；静止 αβ 五阶模型 RK4 50 μs：空载 / 恒 15 N·m / 风机直接启动最大相电流 44.665 / 44.778 / 44.665 A（√2·I_st 的 1.20 倍），恒转矩工况电磁转矩 65.190 / −19.358 N·m 振荡，转速到 95% 用 205.3 / 409.1 / 224.2 ms；1/√3 降压（等效 Y-Δ 的 Y 阶段）堵转 15.204 A、7.205 N·m、最大转矩 14.356 N·m，恒 15 N·m 负载起不来（最高 7.72 r/min），风机负载停在 1311.754 r/min，1.2 s 切全压冲击 27.996 A（直接启动的 63%）；合闸相位扫描 44.665–46.083 A、60° 周期；J = 0.02 / 0.04 / 0.08 / 0.16 时启动 211.05 / 409.05 / 796.25 / 1568.95 ms，准静态估算 389.76 ms；Simscape Electrical Asynchronous Machine 步骤（未在 Simulink 实测），Python 可运行脚本，MATLAB 脚本（计算部分经 Octave 9.4 核对，66 个字段及两张表与 Python 一致））
- 修改 · `motor-vf` · 相关链接指向已完成的 `induction-motor-dol-start`

## 2026-12-11
- 新增 · `reactive-compensation` · 并联电容无功补偿案例卡（380 V / 50 Hz 电源经线路 Rs = 0.02 Ω、Xs = 0.08 Ω 供星形 RL 负载 R = 2.4 Ω、L = 7.6 mH，cosφ = 0.708934；星形电容 450 μF/相于 60 ms 投入，260 ms 负载阻抗加倍；满载未补偿电源电流 63.477641 A、母线 372.208827 V、φ = 44.852°，补偿后 47.773298 A（少 24.7%）、376.363350 V、cosφ 0.952494、φ = 17.732°，负载电流 64.186167 A，电容电流 30.719142 A，线路损耗 241.765 → 136.937 W；教材公式补到 0.90 / 0.95 / 1.00 需星形 340.298 / 444.043 / 663.137 μF；电容扫描电源电流最小在 652.1 μF（45.739 A，φ = 0.949°），700 μF 起 φ < 0，1300 μF 电流 64.288 A、cosφ 0.7230；450 μF 不切、负载阻抗 ×1.5 / 2 / 3 / 4：φ = −1.020 / −19.562 / −45.859 / −59.616°，k = 3、4 时电源电流 22.086 / 22.847 A 大于不补偿的 21.453 / 16.117 A，k = 4 母线 382.324 V；投入暂态（电容电压等于母线电压）电源电流矢量幅值峰值 100.338 A，约 88 ms 进入 ±1%，电容电压为 0 时投入峰值 459.761 A、a 相电压峰值 585.971 V；Specialized Power Systems 步骤（未在 Simulink 实测），Python 可运行脚本，MATLAB 脚本（计算部分经 Octave 9.4 核对，96 个字段及两张表与 Python 一致））

## 2026-12-09
- 新增 · `buck-voltage-loop` · Buck 变换器电压闭环 PI 案例卡（功率级接续 buck-pwm：Vin = 12 V、fs = 10 kHz、L = 1 mH，另加 rL = 0.1 Ω、C 改为 100 μF；f0 = 503.292 Hz、Z0 = 3.162 Ω、ζ = 0.277（6 Ω）/ 0.534（3 Ω）；数字 PI 每周期采样一次，Dmax = 0.9、钳位抗饱和；S1：0 ms 给定 6 V、10 ms 负载 6 → 3 Ω、20 ms 恢复：开环 D = 0.5 启动冲到 8.256 V、3 Ω 稳态 5.806452 V，PI-A（Kp = 0.02、Ki = 60，穿越 122.3 Hz、PM 91.9°、GM 7.86 dB）启动不超调 6.5 ms 进 ±1%，负载阶跃跌到 4.388 V（跌落 1.612 V，开环相对稳态 1.648 V）、3.9 ms 恢复、3 Ω 稳态 6.001 V / D = 0.5167，甩负载 8.059 V、7.3 ms 恢复；PI-B（Ki = 150）6 Ω 下 PM −3.5° 持续振荡、3 Ω 稳定，PI-C（Ki = 20）10 ms 只到 5.251 V，PI-D（Kp = 0.1）跌落 1.474 V、2.7 ms 恢复但 6 Ω 下 PM 7.0° 振荡；开环跌落 C = 25/100/220/470 μF 为 2.169/1.646/1.332/1.065 V；S2 输入 12 → 6 V 10 ms：闭环最高 5.311 V，恢复后峰值无抗饱和 12.723 V（d 多停 0.9 ms）/ 钳位 11.517 V（0.1 ms）/ 钳位 + 输入前馈 6.457 V；Simscape Electrical + Discrete PID 步骤（未在 Simulink 实测），Python 可运行脚本，MATLAB 脚本（计算部分经 Octave 9.4 核对，113 个字段与 Python 一致））

## 2026-12-07
- 新增 · `three-phase-bridge-rectifier` · 三相桥式全控整流案例卡（相电压 U₂ = 220 V / 50 Hz，R = 10 Ω，L = 100 mH，Ls = 0；K = 3√6/π = 2.339090，课堂 2.34 在 α = 0 时高 0.200 V；阻感 E = 0、电流连续：α = 0/30/60° 仿真 Ud = 514.599889 / 445.656576 / 257.299944 V，与精确式之差 0，Id = 51.459989 / 44.565658 / 25.729994 A，每周期 6 个波头、间隔 3.333 ms 即 300 Hz；I_VT 在 α = 0 为 29.710508 A，平顶 Id/√3 = 29.710438 A；α = 90°、E = 0 断续 Ud = 13.052700 V 不是 0，L = 5 mH 时 63.392216 V；E = −50 V 时 Ud = 0、Id = 5.000000 A；纯电阻 α = 90° Ud = 68.943312 V、晶闸管 60°，α = 120° 为 0；α = 120°、E = −300 V 逆变 Ud = −257.299944 V、Id = 4.270006 A，E = 0 时 Ud = 0；α = 30°、E = 400 V、L = 100 mH 时 Ud 仍为 445.656576 V、Id = 4.565658 A，L = 5 mH 断续后 Ud = 460.747214 V；触发晚 100 μs 使 α = 60° 的 Ud 降到 243.174571 V；10° 单脉冲启动电流 0，双脉冲末周期 44.579126 A；Simscape Electrical 三相源 + Universal Bridge（Thyristors）+ 6 脉冲发生器步骤，Python 可运行脚本，MATLAB 脚本（计算部分经 Octave 8.4 核对，除宽脉冲 10 μs 定步长启动均值外与 Python 一致））
- 修改 · `single-phase-rectifier` · 相关链接指向已完成的 `three-phase-bridge-rectifier`
- 修改 · `pv-mppt-po` · 相关链接指向已完成的 `three-phase-bridge-rectifier`

## 2026-11-27
- 新增 · `pv-mppt-po` · 光伏 MPPT 扰动观察法案例卡（单二极管 PV 阵列 3 × 60 片串联，n = 1.3、Rs = 0.9 Ω、Rsh = 750 Ω、I0 = 6.3495e-8 A；1000 W/m² MPP 89.158 V / 7.808 A / 696.168 W，600 W/m² 88.655 V / 412.515 W；Boost 平均模型接 200 V 母线，L = 3 mH、Cin = 47 μF，L–Cin fn = 423.8 Hz、ζ = 0.362；P&O 周期 20 ms，ΔD = 0.002 / 0.005 / 0.02：从开路附近启动跟踪到 99% Pmpp 0.961 / 0.400 / 0.101 s，稳态功率峰峰 0.17 / 1.75 / 26.99 W，稳态跟踪效率 99.993% / 99.937% / 99.291%，0~3 s 全程 88.182% / 94.987% / 97.657%；1.5 s 辐照 1000 → 600 W/m² 功率瞬间跌到新 Pmpp 的 74~80%、约 1.1 ms 回到 99%，P&O 把 −280 W 误当扰动结果掉头一步；ΔD 0.001~0.03 扫描；600 → 1000 W/m² 斜坡下 ΔD = 0.002 误判漂移 0/50 次升/降压、Vpv 偏离 19.80 V、斜坡期间 η = 92.601%；D0 = 0.45 在 600 W/m² 下 (1 − D0)·Vbus > Voc 导致 P = 0 卡死；Simscape Electrical PV Array + Boost + MATLAB Function P&O 步骤，Python 可运行脚本，MATLAB 脚本（计算部分经 Octave 核对一致））
- 修改 · `pll-grid-sync` · 相关链接指向已完成的 `pv-mppt-po`

## 2026-11-25
- 新增 · `pll-grid-sync` · SRF-PLL 锁相案例卡（380 V / 50 Hz 三相电网，Vm = 310.269 V，等幅 Clarke + Park 鉴相 vq ≈ Vm·(θg − θ̂)，PI + 积分器；按小信号二阶系统 fn = 20 Hz、ζ = 0.707 设计 Kp = 2ζωn/Vm = 0.57278、Ki = ωn²/Vm = 50.8958，闭环 −3 dB 41.13 Hz；A 相位跳变 +30°：32.73 ms 进入 ±2°、47.69 ms 进入 ±0.1 Hz，反向超调 20.77%（线性 20.79%），频率尖峰 14.131 Hz（Kp·Vm·sin30°/2π = 14.142 Hz）；B 频率阶跃 50 → 49.5 Hz：相位误差峰值 −0.6531°（线性一致）、稳态 0、20.04 ms 锁频；C −5 Hz/s 斜坡：稳态相位误差 −0.1139° vs 理论 2πR/ωn² = −0.1140°；D 暂降 0.5 pu + 30°：不归一化等效 ζ = 0.5、锁定 96.25 ms、超调 29.82%，vq 除以 |vαβ| 归一化后与 A 相同；E 10% 负序 + 5% 5 次谐波：vq 100/300 Hz 脉动峰峰 77.56 V，相位误差峰峰 3.795°、频率峰峰 6.657 Hz，FFT 1.635°/0.270° 与 k·|H(jω)| 一致；fn 5~80 Hz 扫描锁定 159.43 → 17.98 ms、畸变相位峰峰 0.946° → 13.013°，ζ 0.5/0.707/1.0 扫描；Simulink 基础库 / Simscape Electrical PLL (3ph) 步骤，Python 可运行脚本（RK4 + scipy.signal 线性模型核对），MATLAB 脚本（计算部分经 Octave 核对一致））
- 修改 · `three-phase-short-circuit` · 相关链接指向已完成的 `pll-grid-sync`

## 2026-11-23
- 新增 · `three-phase-short-circuit` · 三相短路电流暂态案例卡（10.5 kV 无限大电源经 X = 0.5 Ω、R = 0.031831 Ω（X/R = 15.708，Ta = 50 ms）线路供电，短路前负荷 13.6 + j6.6 Ω/相（394.416 A，cos φ0 = 0.887），t_f = 40 ms 三相金属性接地短路；Ipm = 17.112 kA、Ip = 12.100 kA、Sk = 220.05 MVA；A（α = 177.98°，a 相非周期分量最大）i_ap0 = −16.830 kA、冲击电流 30.939 kA（Kim = 1.808）；B（α = 87.98°，a 相无非周期分量）c 相仍 29.490 kA（1.723 Ipm）；C（空载 α = φk + 90°）31.145 kA，Kim = 1.820 vs 教材 1 + e^(−0.01/Ta) = 1.8187；α 扫描三相最大瞬时值 29.103~30.967 kA（≥ 1.70 Ipm）；三相 i_ap0 之和 ~1e-12 A；每周期平均值拟合 Ta = 50.000 ms；X/R 扫描 Kim 精确值 vs 近似（3 → 1.3786 / 1.3509，50 → 1.9395 / 1.9391）；RK4 与解析解最大偏差 1.3e-13 Ipm；Simulink 基础库 / Simscape Electrical Three-Phase Fault 步骤，Python 可运行脚本，MATLAB 脚本）
- 修改 · `transformer-inrush` · 相关链接指向已完成的 `three-phase-short-circuit`

## 2026-11-20
- 新增 · `transformer-inrush` · 变压器励磁涌流案例卡（单相 10 kVA、220 V / 50 Hz 空载合闸；R = 0.01 pu（0.0484 Ω）、Lσ = 0.02 pu（0.3081 mH）、Lm = 50 pu（0.7703 H，空载电流 2%）、两段线性 λ-i 饱和拐点 1.2 pu、空心电感 0.13 pu（2.0028 mH）、剩磁 ±0.8 pu；α = 0° + 剩磁 0.8 峰值 634.052 A（13.949 倍额定，忽略 R 粗估 687.222 A），α = 0° 无剩磁 325.036 A，α = 90° 无剩磁无涌流（1.285 A），α = 90° + 剩磁 249.301 A，选相 α = 143.130° 无涌流（1.295 A）；首周期二次谐波 17.771% / 55.430% / 65.146%（A 落在 15%~20% 制动整定之间）；A 等效衰减时间常数 171.228 ms、28 个周期后低于额定电流峰值；Simulink 基础库 / Simscape Electrical Saturable Transformer 步骤，Python 可运行脚本（RK4 + Radau 核对），MATLAB 脚本）
- 修改 · `pi-speed-loop` · 相关链接指向已完成的 `transformer-inrush`

## 2026-11-18
- 新增 · `pi-speed-loop` · 直流电机 PI 转速环案例卡（电机同 `dc-motor-open-loop`；理想电压源 0–220 V 限幅、钳位抗饱和；给定 1500 r/min、1 s 斜坡，1.5 s 加 20 N·m；P（Kp = 4）静差：空载 1199.400、带载 1180.311 r/min；PI-A（4, 45，零点约消电机慢极点，ζ = 0.702）跌落 18.608 r/min、231.9 ms 回到 ±2 r/min、带载 Va = 167.472 V；PI-B（4, 200，ζ = 0.285）超调 20.286 r/min、电流 46.782 A；阶跃给定电流峰值仍 367.288 A，无抗饱和超调 334.696 r/min；Simulink PID Controller 步骤，Python 可运行脚本（RK45 + Radau 核对），MATLAB 脚本）
- 修改 · `dc-motor-open-loop` · 相关链接指向已完成的 `pi-speed-loop`

## 2026-11-16
- 新增 · `dc-motor-open-loop` · 直流电机开环启动案例卡（他励励磁恒定 / 永磁示例，Va = 220 V、Ra = 0.5 Ω、La = 5 mH、Ke = Kt = 1 V·s/rad、J = 0.2 kg·m²、B = 0.005 N·m·s；堵转电流 Va/Ra = 440 A（22 倍额定），直接启动峰值 367.289 A @ 26.642 ms；τ_e = 10 ms、τ_m = 100 ms，真实时间常数 11.271 / 88.505 ms；空载 2095.606 r/min，0.8 s 加 20 N·m 后 2000.351 r/min、21.047 A、轴功率 4189.526 W；串 5 Ω 启动电阻峰值 39.798 A、1.5 s 转速 1541.150 r/min；Simulink 基础库 / Simscape Electrical DC Motor 步骤，MATLAB / Python 可运行脚本）
- 修改 · `rl-step`、`motor-vf` · 相关链接指向已完成的 `dc-motor-open-loop`

## 2026-11-13
- 新增 · `motor-vf` · 异步电机 V/f 恒压频比控制案例卡（4 极示例，Y 接，380 V / 50 Hz；Rs = 2.2 Ω、Rr = 1.8 Ω、Lls = Llr = 0.012 H、Lm = 0.24 H、J = 0.04 kg·m²；空载 1500 r/min；15 N·m 时滑差 0.035724、转速 1446.414 r/min、轴功率 2272.022 W；5 Hz、8 N·m 无补偿 95.613 r/min，低频提升 Vboost = 25 V 后 142.469 r/min，最大转矩比 4.102879 等于电压比的平方；Simscape Electrical 步骤，MATLAB / Python 可运行脚本）
- 修改 · `three-phase-inverter-spwm` · 相关链接指向已完成的 `motor-vf`

## 2026-11-11
- 新增 · `three-phase-inverter-spwm` · 三相 SPWM 逆变器案例卡（Vdc = 200 V、m = 0.8、f1 = 50 Hz、mf = 21、fc = 1050 Hz；线性区 V_LL,1(peak) = (√3/2)·m·Vdc = 138.564 V；过调制 m = 1.2 时自然采样 191.196 V，不再外推到 207.846 V；六阶梯上限 (2√3/π)·Vdc = 220.532 V；星形 RL 为 R = 10 Ω、L = 20 mH；Simulink 步骤，MATLAB / Python 可运行脚本）
- 修改 · `single-phase-rectifier` · 相关链接指向已完成的 `three-phase-inverter-spwm`

## 2026-11-06
- 新增 · `single-phase-rectifier` · 单相桥式整流 + 电容滤波案例卡（Vm = 100 V、f = 50 Hz、R = 100 Ω、C = 1000 μF；不接电容平均 2Vm/π ≈ 63.662 V；纹波估算 ΔV = 10 V、平均估算 95 V；导通角解析纹波 8.282 V、平均 96.007 V；C 加倍估算 5 V；过零合闸电流约 10π A；峰值合闸串 1 Ω 时 i(0+) = 100 A；Simscape Electrical 步骤，MATLAB / Python 可运行脚本）
- 修改 · `boost-pwm` · 相关链接指向已完成的 `single-phase-rectifier`

## 2026-11-04
- 新增 · `boost-pwm` · Boost 变换器开环 PWM 案例卡（Vin = 12 V、D = 0.5、fs = 10 kHz、L = 1 mH、C = 100 μF、R = 48 Ω；Vo = 24 V，IL = 1 A，ΔiL = 0.6 A，Δvo = 0.25 V；CCM/DCM 边界 R = 160 Ω，R = 320 Ω 断续约 30.7 V；启动过冲约 43.7 V；Simscape Electrical 步骤，MATLAB / Python 可运行脚本）
- 修改 · `buck-pwm` · 相关链接指向已完成的 `boost-pwm`

## 2026-11-02
- 新增 · `buck-pwm` · Buck 变换器开环 PWM 案例卡（Vin = 12 V、D = 0.5、fs = 10 kHz、L = 1 mH、C = 25 μF、R = 6 Ω；Vo = 6 V，ΔiL = 0.3 A，Δvo ≈ 0.15 V；CCM/DCM 边界 R = 40 Ω；Simscape Electrical 步骤，MATLAB / Python 可运行脚本）
- 修改 · `rlc-series-step` · 相关链接指向已完成的 `buck-pwm`

## 2026-10-30
- 新增 · `rlc-series-step` · RLC 串联阶跃案例卡（L = 100 mH、C = 10 μF 固定，ω0 = 1000 rad/s；R = 100/200/400 Ω 对应 ζ = 0.5/1/2；欠阻尼超调 16.3%；Simulink 步骤，MATLAB / Python 可运行脚本）
- 修改 · `rl-step`、`rc-charge` · 相关链接指向已完成的 `rlc-series-step`

## 2026-10-28
- 新增 · `rc-charge` · RC 充放电案例卡（τ = RC = 10 ms；充电电压 63.2%，放电电压 36.8%；Simulink 步骤，MATLAB / Python 可运行脚本）
- 修改 · `rl-step` · 相关链接改为指向已完成的 `rc-charge` 案例卡

## 2026-10-27
- 新增 · `rl-step` · RL 电路阶跃响应案例卡（τ = L/R = 10 ms；Simulink 步骤，MATLAB / Python 可运行脚本）

## 2026-10-26
- 初始化仓库骨架：README、规范文档、主题队列、索引、LICENSE（MIT + 教学声明）。
