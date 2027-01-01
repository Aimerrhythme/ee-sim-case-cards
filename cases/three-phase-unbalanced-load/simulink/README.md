# Simulink 搭建步骤 · three-phase-unbalanced-load

参数和案例卡第 3 节一致：对称电源 380 V / 50 Hz（相电压 219.393 V），星形负载 A 相 22 Ω、B 相 44 Ω、C 相 22 Ω + 70.028 mH，中性线电阻可取 0、5 Ω 或断开。本目录只放步骤，不提交二进制 `.slx`。

说明：本仓库自动化环境没有 MATLAB / Simulink，以下步骤均未在 Simulink 中实测。读数来自 Python 脚本；同一套方程的 MATLAB 脚本已在 GNU Octave 8.4 中核对，打印结果与 Python 逐字一致。模块参数名以所用版本的帮助文档为准，上课前请先跑一遍并对照。

电源是理想对称三相电压源，没有电源阻抗。线电压始终是 380 V；不对称出现在负载相电压上。

## 1. Simscape Electrical Specialized Power Systems

三相负载各不相同，不要用一个 `Three-Phase Series RLC Branch` 填同一组 R、L。三相要分开搭。

1. 放一个 **powergui**。看 50 Hz 稳态时，Simulation type 选 `Phasor`，Frequency = `50`。要看合闸后的瞬时波形，改成 `Discrete`，Sample time = `2e-5`。本卡曲线是稳态正弦，相量模式足够读有效值。
2. **Three-Phase Source**：Phase-to-phase rms voltage = `380`，Phase angle of phase A = `90`（该块按 sin 定义，加 90° 后 A 相为 cos，与脚本一致；只核对幅值时相位可留 0，但相角表要一起改），Frequency = `50`，Internal connection = `Yg`。电源电阻、电感都填 `0`，或改用三个 **AC Voltage Source**：峰值 `310.268701`，A 相 Phase = `90`，B 相 `-30`，C 相 `210`（同样是为了从 sin 块得到 cos 参考）。三个单相电源的公共点就是电源中性点 N。
3. 负载（各用 **Series RLC Branch**，不要三相一体）：
   - A 相：Branch type = `R`，Resistance = `22`。
   - B 相：Branch type = `R`，Resistance = `44`。
   - C 相：Branch type = `RL`，Resistance = `22`，Inductance = `70.028175e-3`。
   - 三个负载的另一端接在一起，这一点是负载中性点 N'。
4. 中性线：N' 与 N 之间串 **Series RLC Branch**。
   - 理想中性线：Resistance 填一个很小的值，例如 `1e-4`，不要填精确的 0（有的版本会报错）。本卡解析值按 0 计算，`1e-4 Ω` 带来的偏移远小于 0.01 V。
   - 有阻抗的中性线：Resistance = `5`。
   - 断开：删掉这条支路，或串一个 **Breaker**，Initial status = `open`。
5. 测量：
   - 三个 **Voltage Measurement**，分别测 A、B、C 对 N' 的负载相电压。
   - 一个 **Voltage Measurement**，测 N' 对 N，这就是 `U_N'N`。
   - 四个 **Current Measurement**，测 IA、IB、IC 和中性线电流 IN。电流正方向取从电源流向负载；中性线电流正方向取从 N' 流向 N。
6. 用 **RMS** 或 **Fourier**（Fundamental = `50`）读有效值和相角。相量模式下直接看幅值、相角。

Stop time：相量模式 `0.1` 即可；离散模式取 `0.12`，读最后 20 ms。

### 读数（对照案例卡第 4 节，有效值）

| 工况 | \|U_N'N\| | ∠U_N'N | \|I_N\| | 最高负载相电压 |
|------|---:|---:|---:|---:|
| 中性线 0 Ω | 0 | — | 9.633 A | 219.393 V |
| 中性线 5 Ω | 33.012 V | 19.467° | 6.602 A | 245.422 V（B 相） |
| 中性线断开 | 102.795 V | 29.036° | 0 | 312.054 V（B 相） |
| 中性线断开且 A 相开路 | 50.788 V | 131.565° | 0 | B 相 240.333 V |
| 中性线断开且 A 相短路 | 219.393 V | 0° | 0 | B、C 相 380.000 V |

A 相开路时，电压表若仍接在 A 端与 N' 之间，读到的是开路端电压 255.926 V，不是负载电压。A 相短路用一根导线把 A 端和 N' 连上，同时中性线保持断开。

### 浮地节点与代数环

- 中性线断开后，N' 不再通过元件连到电源中性点。Specialized Power Systems 通常仍能解，因为 N 经 `Yg` 或接地模块成为参考点。若改用 Simscape 基础库，每个电气网络都要有 **Solver Configuration**，并且 N 要接到参考点；N' 悬空时不要再给 N' 另接一个接地。
- 不要为了“消除浮地”在 N' 与地之间加一个很小的电阻。那等于偷偷接回了中性线，`U_N'N` 会被压低。若求解器坚持要参考，只把电源中性点 N 接地。
- 电压测量模块的输出是信号，不要再送回同一个电路的受控电压源去“设定”N' 电压。中性点电压是电路解出来的，不是外加的。这样接容易出现代数环：Algebraic loop containing … Voltage Measurement。
- 理想中性线电阻填 0、同时又用电流表串在中性线上时，个别版本会提示短路或代数约束。改成 `1e-4 Ω` 再核对 `U_N'N` 是否仍接近 0。

## 2. 故障演示

在中性线已经断开的模型上再改 A 相：

1. **A 相开路**：删掉 A 相 22 Ω，或串一只初始断开的 Breaker。B、C 两相变成跨在线电压 BC 上的串联电路，电流大小相等、方向相反，约 5.462 A。B 相电压升到 240.333 V，C 相降到 169.941 V。
2. **A 相短路**：用导线连接 A 端与 N'。N' 被拉到 A 相电位，`U_N'N` 的有效值等于相电压 219.393 V，B、C 相电压升到线电压 380 V。不要在中性线仍然接通时做这个短路，那时短路电流只受导线电阻限制，会到几千安，而且 B、C 相电压仍是 219.393 V。

## 3. 只有基础库时

用三个正弦源和案例卡第 2 节的瞬时节点方程：

```text
u_N'N = (u_A/R_A + u_B/R_B + i_C) / (1/R_A + 1/R_B + 1/R_N)
L_C di_C/dt = (u_C − u_N'N) − R_C i_C
```

中性线断开时去掉 `1/R_N`，并令 `i_N = 0`。中性线电阻为 0 时直接令 `u_N'N = 0`。求解器 `ode4`，定步长 `2e-5`。这与 `matlab/three_phase_unbalanced_load.m` 是同一组方程。
