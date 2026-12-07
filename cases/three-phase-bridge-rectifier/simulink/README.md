# Simulink 搭建步骤 · three-phase-bridge-rectifier

物理电路用 Simscape Electrical 里的 Specialized Power Systems。本目录只放步骤，不提交二进制 `.slx`。

参数与案例卡一致：相电压有效值 `U₂ = 220 V`，所以线电压有效值填 `220*sqrt(3)`；`f = 50 Hz`；负载 `R = 10 Ω`、`L = 0.1 H`；主工况反电势为 0，电源电感为 0。α 依次用 0°、30°、60°、90°。

电流连续时，平均电压对精确式 `(3*sqrt(6)/pi)*220*cos(α)`，α = 0° / 30° / 60° 分别是 514.600 V、445.657 V、257.300 V。课堂的 `2.34*U₂*cos α` 在 α = 0 时是 514.800 V，比精确式高 0.200 V。

## 1. Specialized Power Systems

新建空白模型，保存为 `three_phase_bridge_rectifier.slx`。

```text
        Ls = 0（跑不通再用 1e-6 H）
  A ----------+----|>| VT1 ----+
              |                |
  B ----------+----|>| VT3 ----+------ + ---- [ R = 10 ] ---- ( L = 0.1 ) ---- −
              |                |
  C ----------+----|>| VT5 ----+
              |                |
              +----|<| VT4 ----+
              |    |<| VT6     |
              +----|<| VT2 ----+
                   Universal Bridge（3 个桥臂，Thyristors）
                   门极来自 6 脉冲发生器，alpha 为 Constant
```

上排 VT1、VT3、VT5 是共阴极，下排 VT4、VT6、VT2 是共阳极。脉冲编号必须和这个顺序一致：VT1→VT2→VT3→VT4→VT5→VT6，间隔 60°。

### 模块与参数

| 模块 | 库路径 | 参数 |
|------|--------|------|
| powergui | Simscape / Electrical / Specialized Power Systems / Fundamental Blocks / powergui | Simulation type = `Discrete`，Sample time = `1e-5` |
| Three-Phase Source | 同上目录 / Electrical Sources | Phase-to-phase voltage (Vrms) = `220*sqrt(3)`，Frequency = `50`，Internal connection = `Y`。Specify impedance 时电阻 `0`、电感 `0` |
| Universal Bridge | 同上 / Power Electronics | Number of bridge arms = `3`，Power Electronic device = `Thyristors`。Ron = `1e-3` Ω，Lon = `0`，Forward voltage = `0`。Snubber resistance Rs = `inf`，Snubber capacitance Cs = `0` |
| Synchronized 6-Pulse Generator | 同上 / Power Electronics / Control（有的版本叫 Pulse Generator (Thyristor, 6-Pulse)，在 Control & Measurements） | Frequency = `50` Hz。Pulse width = `10` 度并使用双脉冲，或 Pulse width > `60` 度。alpha 输入接 Constant |
| Constant | Simulink / Sources | 先填 `0`，单位是度。对照时改成 `30`、`60`、`90` |
| Series RLC Branch | Specialized Power Systems / Passives | Branch type = RL，Resistance = `10`，Inductance = `0.1` |
| Voltage Measurement | 同上 / Sensors and Measurements | 并在直流正负之间，读 ud |
| Current Measurement | 同上 | 串在直流负载支路，读 id |
| Scope | Simulink / Sinks | 同时看 ud 和 id |

同步输入是桥交流侧的三路线电压 Vab、Vbc、Vca，用三个 Voltage Measurement 量好再 Mux 进去。不要把相电压 ua、ub、uc 送进去。相电压的过零比自然换相点早 30°，宽脉冲会把刻度 30° 做成实际上的 α = 0，Ud 仍在 514.6 V 附近，而不是 445.7 V。

缓冲如果必须留下才能过编译，用阻性缓冲 Rs = `1e6`、Cs = `inf`，不要把 Rs 改成几十欧。默认的小缓冲会把直流电压拉低、把竖跳的边沿磨圆。

Ron 不要填 0。`1e-3` Ω 两只串联，α = 0、Id ≈ 51.5 A 时只掉约 0.1 V。若有人把 Ron 设成 `0.1` Ω，压降约 `2*0.1*51.46 = 10.3 V`，就不能再和 514.600 V 逐位去对。

### 连线顺序

1. 放下 powergui、三相源、Universal Bridge、6 脉冲发生器、RL 负载、电压表、电流表。
2. 三相源的 A、B、C 接到桥的 A、B、C。主工况不要再串电感。
3. 桥的直流正端经电流表接到 RL 负载，负载另一端回到桥的直流负端。
4. 电压表并在负载两端，正端在桥的正极一侧。
5. 三路线电压测量接到脉冲发生器的同步口，顺序是 Vab、Vbc、Vca。
6. Constant 接到 alpha。脉冲输出是 6 维向量，接到 Universal Bridge 的门极 g。

脉冲顺序反了，或 B、C 两相对调，α = 0 时平均电压会远低于 514.6 V，波头也不再是整齐的六个圆顶。先把这条对上，再改 α。

### 求解器

powergui 用离散，模型求解器也改成 Fixed-step / discrete，固定步长 = `1e-5`，Stop time = `0.2`。

100 μs 的步长在 α = 60° 时相当于触发晚了 1.8°，平均电压会从 257.300 V 掉到约 243.175 V。10 μs 大约低 1.4 V。不要用连续求解器配零电感的晶闸管桥，换相瞬间没有 di/dt 的着落，会报代数环。

电源电感和桥路电感都保持 0 若报错，只把 Three-Phase Source 的电感改成 `1e-6` H。换相压降 `(3*ω*Ls/π)*Id` 在这个电感上远小于 0.1 V。不要改成 1 mH：α = 0 时那一项大约是 15.4 V。

### 读数

α = 0，看 100–200 ms：

- ud 在约 467 V 和 539 V 之间，20 ms 里 6 个圆顶，没有竖跳
- 平均约 514.6 V。手算 `2.34*220 = 514.8 V`，高 0.2 V，是 2.34 的舍入
- id 约 51.5 A，纹波峰峰不到 0.4 A

α = 30：平均约 445.7 V。每个波头在触发瞬间从约 269 V 竖跳到 539 V。id 约 44.6 A。

α = 60：每个波头都落到 0 V 附近再跳起，平均约 257.3 V，id 约 25.7 A，仍然连续。

α = 90：没有反电势时电流会断续，平均不是 0，而是十几伏（L = 0.1 H 时脚本是 13.053 V）。不要用这一条去否定公式。要看平均为 0 的正负对称波头，做下面的反电势。

Universal Bridge 若打开测量端口，VT1 的电流应是 120° 宽的脉冲，高度约等于 id，有效值约 `Id/sqrt(3)`。a 相电流是正的 120°、停 60°、负的 120°、再停 60°。

## 2. 反电势和逆变

整流对照：α = 30，在负载回路里串 DC Voltage Source，正极朝桥的正极（反对电流），幅值 `400` V。电流连续时 ud 的平均仍是 445.657 V，id 约 4.566 A，不是 44.6 A。反电势只改电流，不改连续时的电压波形。

把电感改成 `0.005` H 再跑。电流出现断续，ud 在关断区间回到 400 V 附近，平均高于 445.7 V（脚本是 460.747 V）。这就是「电感太小，公式偏低」。

逆变：α = `120`，直流源正极改接到桥的负端、负极接到桥的正端，幅值 `300` V，也就是顺着晶闸管推 300 V，且 300 > 257。ud 的平均约 −257.3 V，id 仍为正，约 4.27 A。功率从直流侧送回交流侧。

同一模型把直流源去掉或幅值改成 0：id 停在 0，ud 也不是 −257 V。没有这个电动势，负的平均电压建立不起来。

## 3. 只有基础库时

不装 Specialized Power Systems，也可以把第 2 节的分段电压做成方框图，用来对平均电压。它不包含器件压降。

三路 Sine Wave：

| 相 | Amplitude | Frequency | Phase |
|----|-----------|-----------|-------|
| A | `220*sqrt(2)` | `100*pi` | `0` |
| B | `220*sqrt(2)` | `100*pi` | `-2*pi/3` |
| C | `220*sqrt(2)` | `100*pi` | `2*pi/3` |

Frequency 的单位是 rad/s。填 `50` 得到的是大约 126 ms 的周期。

MATLAB Function 的输入是 `t`、`alphaDeg` 和三相电压，输出 `ud`。α = 0 的换相点在 `pi/6`，每 `pi/3` 换一对，导通对与案例卡第 2 节的表相同；α 不为 0 时整段后移 `alphaDeg*pi/180`。Integrator 的输入是 `(ud - R*i - E)/L`，初值 0，输出再乘 R 与 ud 一起进 Scope。

求解器：Variable-step / ode45，Stop time = `0.2`，Max step size = `1e-5`。α = 0 / 30 / 60、E = 0 时，后 40 ms 的平均应分别接近 514.600 V、445.657 V、257.300 V。这个方框图默认电流可以一直按分段电压走；α = 90° 且 E = 0 时它不会自己断续，平均会接近 0，和带断续判断的脚本（13.053 V）不是同一个数。
