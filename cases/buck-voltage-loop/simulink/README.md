# Simulink 搭建步骤（buck-voltage-loop）

本仓库不附带 `.slx`。下面两种搭法都从 [`buck-pwm`](../../buck-pwm/simulink/README.md) 的模型改起，参数与案例卡第 3 节一致：`Vin = 12 V`、`fs = 10 kHz`、`L = 1 mH`、`rL = 0.1 Ω`、`C = 100 μF`、`Vref = 6 V`，负载 6 Ω，10–20 ms 并上另一只 6 Ω（合成 3 Ω）。

说明：本仓库自动化环境没有 MATLAB / Simulink，以下步骤均未在 Simulink 中实测；读数表里的数字来自 Python 脚本（MATLAB 脚本的计算部分已在 GNU Octave 9.4 中核对一致）。上课前请先跑一遍并对照。

## 1. Simscape Electrical（开关模型，推荐）

### 功率级改动

在 buck-pwm 第 1 节的电路上：

1. Inductor：Inductance = `1e-3`，**Series resistance = `0.1`**，初始电流 `0`。
2. Capacitor：Capacitance = **`100e-6`**，ESR = `0`，初始电压 `0`。
3. 原负载 Resistor 保持 `6` Ω，记为 R1。
4. 再放一只 Resistor R2 = `6` Ω，串一个 Switch（Simscape / Foundation Library / Electrical / Electrical Elements / Switch，Threshold = `0.5`），整条支路并在 `vo` 和参考地之间。
5. Switch 的控制端：两个 Step（Step time `0.01`、Final `1`；Step time `0.02`、Final `1`）相减，经 Simulink-PS Converter 接入。这样 10 ms 闭合、20 ms 断开。
6. 删掉 buck-pwm 里驱动开关的 Pulse Generator，栅极改由下面的控制器驱动。

### 控制器

| 模块 | 库路径 | 参数 |
|------|--------|------|
| Voltage Sensor + PS-Simulink Converter | Simscape / Foundation / Electrical Sensors；Simscape / Utilities | 单位 `V`，测 `vo` |
| Constant `Vref` | Simulink / Sources | `6` |
| Sum | Simulink / Math Operations | 符号 `+-`，正端 Vref，负端 vo |
| Discrete PID Controller | Simulink / Discrete | Controller = `PI`，Form = `Parallel`，P = `0.02`，I = `60`，Sample time = `1e-4`，Integrator method = `Forward Euler` |
| （PID 块 Output Saturation 页） | | 勾 *Limit output*，Upper = `0.9`，Lower = `0`；*Anti-windup method* = `clamping` |
| Repeating Sequence | Simulink / Sources | Time values = `[0 1e-4]`，Output values = `[0 1]` |
| Relational Operator | Simulink / Logic and Bit Operations | Operator = `>`；上端接 PID 输出 d，下端接锯齿 |
| Data Type Conversion | Simulink / Signal Attributes | Output data type = `double` |
| Simulink-PS Converter | Simscape / Utilities | 接开关栅极 G；不要开输入滤波 |
| Scope ×3 | Simulink / Sinks | `vo`、`iL`、PID 输出 d |

Discrete PID 每 100 μs 更新一次，输出在周期内保持；锯齿从 0 升到 1，`d > 锯齿` 时开关导通。这就是脚本里「周期开头采样、开头开通、`d·Ts` 后关断」的写法。

Integrator method 选 Forward Euler 才和脚本一致：先用上一拍的积分值算输出，再把本拍误差加进积分器。

### 求解器

| 项 | 取值 |
|----|------|
| Stop time | `0.03` |
| Type | Variable-step |
| Solver | `ode23t` |
| Max step size | `1e-6` |
| Relative tolerance | `1e-4` |

### 读数（对照案例卡第 4 节，周期平均电压）

| 改动 | 应看到 |
|------|--------|
| 默认（PI-A） | 启动不超调，约 6.5 ms 进 5.94–6.06 V；10 ms 跌到约 4.39 V，约 3.9 ms 回来；20 ms 冲到约 8.06 V，约 7.3 ms 回来 |
| PID 换成 Constant `0.5`（开环） | 启动冲到约 8.26 V；6 Ω 稳态约 5.90 V，3 Ω 稳态约 5.81 V |
| I = `150` | 6 Ω 时大幅振荡收不住；3 Ω 那 10 ms 能稳住 |
| P = `0.1` | 负载阶跃恢复约 2.7 ms，但 6 Ω 下长时间振荡 |
| I = `20` | 10 ms 只爬到约 5.25 V |

示波器上的原始 `vo` 带着约 0.04 V 的纹波。读跌落时可以接一个 Moving Average（窗口 `1e-4` s）看周期平均，或直接读最低点（PI-A 约 4.36 V）。

### 欠压工况（S2）

1. 负载开关的 Step 全部置 0（保持 6 Ω）。
2. DC Voltage Source 换成 Controlled Voltage Source，控制端接 `12 − Step(0.01, 6) + Step(0.02, 6)`，经 Simulink-PS Converter。
3. Anti-windup method 在 `none` 和 `clamping` 之间切换：输入恢复后峰值约 12.7 V / 11.5 V。
4. 输入前馈：PID 输出后乘 `12/Vin`（Vin 用同一个控制信号，经 Zero-Order Hold `1e-4`），再接一个 Saturation（0–0.9）。此时 PID 块自己的 Limit output 要相应放宽或去掉，否则钳位判据和脚本不同。脚本里峰值约 6.46 V。

## 2. 只有基础库时（平均模型）

没有 Simscape 时，用平均模型看闭环动态。它没有开关纹波，也不会断续，只适合连续导通段（启动头 0.4 ms 和开关模型差约 0.19 V，之后差在 0.07 V 以内）。

```text
d --×(Vin)-->(+) Sum(+--) --> Gain(1/L) --> Integrator --> iL
                  (-) vo
                  (-) rL·iL

iL -->(+) Sum(+-) --> Gain(1/C) --> Integrator --> vo
       (-)
        ^
        +---- Product( vo , 1/R(t) )

1/R(t) = 1/6 + Step(0.01, 1/6) − Step(0.02, 1/6)
```

| 模块 | 参数 |
|------|------|
| Gain `Vin` | `12`，输入是 Discrete PID 的输出 d |
| Gain `rL` | `0.1`，输入 iL |
| Gain `1/L` | `1000` |
| Gain `1/C` | `10000` |
| Integrator ×2 | 初值 `0` |
| Constant + Step ×2 + Sum | 产生 `1/R(t)` |
| Product | `vo × 1/R(t)` |
| Discrete PID Controller | 同上一节 |

求解器 **Variable-step / ode45**，Stop time = `0.03`，Max step size = `1e-5`。开环、PI-A、PI-C 的读数与上一节的周期平均值相差不到约 0.015 V；PI-B、PI-D 本身在振荡，两种模型差得多。
