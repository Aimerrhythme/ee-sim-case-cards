# Simulink 搭建步骤 · induction-motor-dol-start

参数和案例卡第 3 节一致：380 V / 50 Hz 三相电源直接合闸，4 极 Y 接笼型异步电机（R_s = 2.2 Ω、R_r = 1.8 Ω、L_ls = L_lr = 0.012 H、L_m = 0.24 H、J = 0.04 kg·m²、p = 2）。本目录只放步骤，不提交二进制 `.slx`。

说明：本仓库自动化环境没有 MATLAB / Simulink，以下步骤均未在 Simulink 中实测；读数来自 Python 脚本（MATLAB 脚本的计算部分已在 GNU Octave 9.4 中核对一致）。上课前请先跑一遍并对照。

## 1. Simscape Electrical Specialized Power Systems

1. 放一个 **powergui**，Simulation type 选 `Discrete`，Sample time = `5e-5`。不要用 Phasor 模式，它看不到电磁暂态和转矩振荡。
2. **Three-Phase Programmable Voltage Source**：Positive-sequence = `[380 0 50]`（线电压有效值、相位、频率）。
   - S1/S2/S3：Time variation = `None`。
   - S4：Time variation of = `Amplitude`，Type = `Table of time-amplitude pairs`，Amplitude values = `[1/sqrt(3) 1/sqrt(3)]`，Time values = `[0 10]`。
   - S5：Amplitude values = `[1/sqrt(3) 1]`，Time values = `[0 1.2]`。
3. **Three-Phase Breaker**：Initial status = `open`，Switching times = `[1e-4]`，Snubber 用默认值。
4. **Asynchronous Machine SI Units**：
   - Rotor type = `Squirrel-cage`，Reference frame = `Stationary`（与脚本一致）。
   - Nominal power, voltage, frequency = `[2.2e3 380 50]`。
   - Stator resistance and inductance = `[2.2 0.012]`；Rotor = `[1.8 0.012]`；Mutual inductance = `0.24`。
   - Inertia, friction, pole pairs = `[0.04 0 2]`。
   - Initial conditions：slip = `1`，其余为 0。
   - Mechanical input = `Torque Tm`。
5. 负载接 Tm 端口：
   - 恒转矩（S2/S4）：Constant `15`。注意 S4 中电机起不来时，常数转矩会把转子反拖成负转速；脚本里用的是被动负载。可用 `15*min(1, max(0, u)/0.5)`（u 为转速 rad/s）一类的写法近似静摩擦，或者只观察电流与转矩、不看负转速。
   - 风机（S3/S5）：Bus Selector 取 `<Rotor speed (wm)>`，接 Fcn `15*(u/151.468)^2`。
6. 测量：Bus Selector 取 `<Stator current is_a>`、`is_b`、`is_c`、`<Electromagnetic torque Te>`、`<Rotor speed (wm)>`（乘 `60/(2*pi)` 得 r/min），接 Scope 或 To Workspace。
7. Stop time：S1–S4 = `1.0`，S5 = `1.6`。

## 2. 对照读数（来自 Python）

| 工况 | 最大相电流 | 转速到 95% | 稳态 |
|------|---:|---:|---|
| S1 空载 | 44.665 A | 205.3 ms | 1500 r/min，2.770 A |
| S2 恒 15 N·m | 44.778 A | 409.1 ms | 1446.414 r/min，4.914 A |
| S3 风机 | 44.665 A | 224.2 ms | 1446.414 r/min，4.914 A |
| S4 1/√3 电压 + 恒 15 N·m | 25.881 A | 起不来 | 堵转 15.204 A |
| S5 1/√3 电压 + 风机 → 1.2 s 全压 | 切换后 27.996 A | 切换时 1311.754 r/min | 1446.414 r/min |

Breaker 在 0.1 ms 合闸、θ0 略有不同，最大电流会差零点几安（合闸相位扫描范围 44.7–46.1 A）。

## 3. 没有 Simscape 时

用基础库搭案例卡第 2 节的五阶方程：两个 Integrator 积 ψ_rα、ψ_rβ，两个积 i_sα、i_sβ，一个积 ω_m；或者把 `matlab/induction_motor_dol_start.m` 里的 `fdol` 函数放进 MATLAB Function 模块，外面接一个 5 维 Integrator。求解器 ode4（Runge-Kutta）定步长 `5e-5`。
