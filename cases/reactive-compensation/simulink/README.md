# Simulink 搭建步骤 · reactive-compensation

参数和案例卡第 3 节一致：电源 380 V / 50 Hz，线路 Rs = 0.02 Ω、Xs = 0.08 Ω，星形负载 R = 2.4 Ω、L = 7.6 mH，60 ms 投入星形电容 450 μF/相，260 ms 负载阻抗加倍（半载）。本目录只放步骤，不提交二进制 `.slx`。

说明：本仓库自动化环境没有 MATLAB / Simulink，以下步骤均未在 Simulink 中实测；读数来自 Python 脚本（MATLAB 脚本的计算部分已在 GNU Octave 9.4 中核对一致）。上课前请先跑一遍并对照。

## 1. Simscape Electrical Specialized Power Systems

1. 放一个 **powergui**，Simulation type 选 `Discrete`，Sample time = `2e-6`。相量模式只能算稳态，看不到投入暂态。
2. **Three-Phase Source**：Phase-to-phase rms voltage = `380`，Phase angle of phase A = `0`，Frequency = `50`，Internal connection = `Yg`。设置阻抗：Source resistance = `0.02`，Source inductance = `0.254648e-3`（Xs/ω）。若所用版本的模块只能用短路容量和 X/R 指定阻抗，就改为理想电源后串一个 Three-Phase Series RLC Branch（R = `0.02`，L = `0.254648e-3`）。
3. **Three-Phase V-I Measurement**：接在线路之后、母线处，测三相母线电压和电源电流。
4. 负载：
   - 满载支路：Three-Phase Breaker（初始 `closed`，Switching times = `[0.26]`）串 Three-Phase Series RLC Branch（`RL`，R = `2.4`，L = `7.6e-3`）。
   - 半载支路：Three-Phase Breaker（初始 `open`，Switching times = `[0.26]`）串 Three-Phase Series RLC Branch（`RL`，R = `4.8`，L = `15.2e-3`）。
   - 两支路都接成星形并接地。260 ms 时满载支路断开、半载支路接入，相当于负载阻抗乘 2。
5. 电容：Three-Phase Breaker（初始 `open`，Switching times = `[0.06]`）串 Three-Phase Series RLC Branch（Branch type = `C`，C = `450e-6`），星形接地，并在母线上。
6. 电容初始电压：主工况假定投入瞬间电容电压等于母线电压。在电容支路中设置初始电容电压：a 相 `303.884`，b 相 `-155.187`，c 相 `-148.697`（单位 V）。若保留 0，合闸时会出现冲击：脚本中电源电流矢量幅值峰值 459.761 A，a 相电压峰值 585.971 V。
7. 示波器：母线 a 相电压、电源 a 相电流、负载 a 相电流、电容 a 相电流。负载电流和电容电流可以各加一个 Current Measurement。
8. 功率：用电压、电流信号计算 P、Q；稳态取每段最后一个周期的平均。

Stop time = `0.44`。

### 读数（对照案例卡第 4 节）

| 时段 | 电源电流有效值 | 母线线电压 | cosφ | φ |
|------|---:|---:|---:|---:|
| 20–60 ms（满载，未补偿） | 63.478 A | 372.209 V | 0.7089 | 44.852° |
| 200–260 ms（满载，450 μF） | 47.773 A | 376.363 V | 0.9525 | 17.732° |
| 380–440 ms（半载，450 μF） | 24.399 A | 380.320 V | 0.9423 | −19.562° |

投入后（电容电压等于母线电压）电源电流矢量幅值峰值约 100.3 A，约 88 ms 进入新稳态 ±1%。

### 其他工况

- 过补偿：电容改成 `900e-6`，满载电源电流约 48.84 A，φ 约 −19.6°，cosφ 约 0.942。
- 电容扫描：逐次改 C，记录稳态电源电流和 φ 的符号。

## 2. 只有基础库时

基础 Simulink 库没有三相电路元件。可以按案例卡第 2 节的 αβ 方程用积分器搭：电源用 Sine Wave 产生 `e_a`、`e_b`，按未投电容和投入后的方程分别积分。这样做比较繁琐，建议直接运行 MATLAB 脚本对照。
