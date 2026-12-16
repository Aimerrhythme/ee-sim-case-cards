# Simulink 搭建步骤 · lc-harmonic-filter

参数和案例卡第 3 节一致：380 V / 50 Hz 三相电源经系统阻抗 Rs = 0.01 Ω、Ls = 0.31831 mH（Xs = 0.1 Ω）供电；PCC 上接六脉波电流谱的谐波电流源负载（I1 = 100 A 滞后 30°，I_h = I1/h，h = 5、7、11、13），0.2 s 投入单调谐滤波器（每相 Rf = 0.055262 Ω、Lf = 1.099405 mH、Cf = 400 μF，调谐 4.8 次，Q = 30）。本目录只放步骤，不提交二进制 `.slx`。

说明：本仓库自动化环境没有 MATLAB / Simulink，以下步骤均未在 Simulink 中实测；读数来自 Python 脚本（MATLAB 脚本已在 GNU Octave 9.4 中核对，打印结果与 Python 逐字一致）。模块参数名以你所用版本的帮助文档为准，上课前请先跑一遍并对照。

## 1. Simscape Electrical Specialized Power Systems

1. 放一个 **powergui**，Simulation type 选 `Discrete`，Sample time = `2e-5`。不要用 Phasor 模式，它只算基波，看不到谐波。
2. **Three-Phase Source**：Phase-to-phase voltage = `380`，Phase angle of phase A = `90`（该块输出按 sin 定义，加 90° 让 a 相为 cos，与脚本一致；只看幅值和 THD 时相位无所谓），Frequency = `50`，Internal connection = `Yg`；不勾选 Specify impedance using short-circuit level，直接填 Source resistance = `0.01`，Source inductance = `0.31831e-3`。
3. **负载电流源**：三个 **Controlled Current Source**（… / Sources），星形连接，一端接 PCC 各相，另一端接公共中性点（与电源中性点相连或接地）。注意电流方向：块的箭头方向要表示电流从 PCC 流入负载。
   - 用一个 **Clock** 加三个 **MATLAB Fcn / Fcn** 块生成输入。a 相：
     `sqrt(2)*100*(cos(w*u-pi/6) - cos(5*(w*u-pi/6))/5 + cos(7*(w*u-pi/6))/7 - cos(11*(w*u-pi/6))/11 + cos(13*(w*u-pi/6))/13)`，其中 `w = 2*pi*50`（Fcn 块里直接写数值 `314.159265`）。
   - b 相把 `u` 换成 `(u-1/150)`，c 相换成 `(u+1/150)`。整体时移 1/3 周期后，5、11 次自动成为负序，7、13 次为正序。
4. **Three-Phase Breaker**：Initial status = `open`，Switching times = `[0.2]`，Snubber 用默认值（会带来很小的差别）。
5. **Three-Phase Series RLC Branch**（滤波器）：Branch type = `RLC`，Resistance = `0.055262`，Inductance = `1.099405e-3`，Capacitance = `400e-6`，接在 Breaker 之后，星形中性点接地。
   - 也可以用 **Three-Phase Harmonic Filter** 块（Type = Single-tuned，Tuning frequency = `240`，Quality factor = `30`），但它的无功参数换算方式要按帮助文档核对，建议先用 Series RLC Branch 对上数字。
6. **Three-Phase V-I Measurement**：一个放在电源与 PCC 之间（测 is 和 PCC 相电压，Voltage measurement = phase-to-ground），一个放在滤波器支路（测 if）。输出接 Scope，并在 Scope 里勾选 Log data to workspace（Structure with time），供 FFT 用。
7. Stop time = `0.8`。

## 2. FFT 与对照读数

powergui → FFT Analysis：信号选电源电流 a 相，Start time = `0.18`（无滤波器）或 `0.78`（有滤波器），Number of cycles = `1`，Fundamental = `50`，Max frequency = `2000`。

| 量 | 无滤波器（0.18 s 起） | 有滤波器（0.78 s 起） |
|----|---:|---:|
| 电源电流 THD | 27.311% | 14.997% |
| 电源基波电流 | 100.000 A | 90.547 A |
| 电源 5 次 / 7 次 / 11 次 / 13 次 | 20.000 / 14.286 / 9.091 / 7.692 A | 4.579 / 9.241 / 6.696 / 5.761 A |
| PCC 电压 THD | 9.361% | 5.795% |
| PCC 基波相电压 | 213.683 V | 216.525 V |
| 滤波器电流有效值 | — | 33.002 A |
| 电容电压峰值 | — | 325.482 V |

FFT 窗口给出的是峰值还是有效值，看工具的显示设置；上表为有效值。投入暂态：滤波器电流峰值约 196.3 A、电源电流峰值约 281.6 A、电容电压峰值约 557.0 V（Breaker 的 snubber 和离散化会让这几个峰值略有出入）。

## 3. 调谐点 / Q 值实验

- 改调谐点：保持 C = `400e-6`，L 改为 `1/((hn*2*pi*50)^2*400e-6)`，R 改为 `hn*2*pi*50*L/30`。对照案例卡第 4 节调谐扫描表：hn = 5.0 时电源 5 次约 2.105 A，hn = 5.5 时约 24.25 A（比不装还大）。
- 改 Q：R = `sqrt(L/C)/Q`。

## 4. 没有 Simscape 时

用基础库搭案例卡第 2 节的两状态方程：两个 Integrator 积 if 和 vc，负载电流 iL 及其导数用 Fcn 块按上式和它的解析导数写出；或者把 `matlab/lc_harmonic_filter.m` 里的 `flc` 函数放进 MATLAB Function 模块，外面接一个 2 维 Integrator，Integrator 用带复位或 Enable 子系统实现 0.2 s 投入。求解器 ode4 定步长 `2e-5`。
