# Buck 变换器电压闭环 PI（buck-voltage-loop）

> 适用课程：电力电子技术 / 开关电源控制 / 自动控制原理 ｜ 难度：★★★ ｜ 课时：约 60 分钟

参数是课堂用的圆整值，不是某一台电源的实测数据。本卡只讲「电压环 PI 在 Buck 上管什么、管不了什么」，不作为毕业设计或课程设计的电源成品，也不是 Type III 补偿器的设计教程。

和 [`buck-pwm`](../buck-pwm/README.md) 接在一起看：功率电路沿用那张卡的 `Vin = 12 V`、`fs = 10 kHz`、`L = 1 mH`、目标 6 V、`R = 6 Ω`。那张卡是开环固定 `D = 0.5`；这张卡把输出电压采回来，用数字 PI 每个开关周期改一次占空比。

为了让闭环「有事可做」，功率电路改了两处，上课时先把这两处讲清楚：

1. **电感串 `rL = 0.1 Ω`**（电感铜阻 + 开关导通电阻的合计）。理想无损 Buck 开环就是 `Vo = D·Vin`，换负载平均电压不变，闭环纠正不了什么。有了 rL，开环 `D = 0.5` 在 6 Ω 下只有 5.901639 V，换到 3 Ω 再掉到 5.806452 V。
2. **电容从 25 μF 换成 100 μF**（和 [`boost-pwm`](../boost-pwm/README.md) 的电容相同）。25 μF 是为了把纹波凑成 0.15 V 取的，输出特征阻抗 `√(L/C) = 6.3 Ω`，1 A 的负载阶跃开环就要掉 2.17 V。100 μF 时 `√(L/C) = 3.16 Ω`。

## 1. 目标

看懂电压单环 PI 在 Buck 负载阶跃里的四件事。

**积分消静差，但第一下跌落主要看 LC。** 负载 6 Ω → 3 Ω（1 A → 2 A）。开环 D = 0.5 稳在 5.806452 V，静差 0.19 V；PI-A 稳在 6.001 V，3.9 ms 回到 6 V ± 1%。可是第一下跌落：开环从稳态掉 1.648 V，PI-A 掉 1.597 V，几乎一样。原因是电压单环 PI 的穿越频率（PI-A 约 122 Hz）必须远低于 LC 谐振频率 503 Hz，阶跃后头零点几毫秒里环路还没反应过来，电流差额只能由电容出。想要跌得浅：加大 C、提高 fs 以便减小 L，或者加电流内环 / 用 Type III 补偿把带宽推高。

**Ki 和 Kp 都不是越大越好。** Ki 从 60 加到 150（PI-B），6 Ω 时环路相位裕度算出来是 −3.5°（计入一个采样周期延时），启动就冲到 8.212 V 并一直大幅振荡；同一组参数在 3 Ω 时相位裕度 46°，又是稳定的——负载越轻，LC 谐振峰越尖，越难稳。Kp 从 0.02 加到 0.1（PI-D），跌落小了一点（1.474 V），恢复也快（2.7 ms），但穿越频率被推到谐振峰以上，6 Ω 时相位裕度只有 7°，启动后在 6 V 附近长时间振荡，10 ms 都进不了 ±1%。Ki 太小（PI-C，Ki = 20），10 ms 只爬到 5.25 V。

**闭环把开环的启动冲击也收住了。** 开环 D = 0.5 直接起，电压冲到 8.256 V、电感电流峰值 2.239 A；PI-A 从 0 起积分，占空比慢慢爬，不超调，电流峰值 1.169 A，6.5 ms 进 ±1%。代价是慢。

**占空比限幅要配抗饱和；输入跌落最好再加前馈。** 输入 12 V 掉到 6 V 时，6 V 输出要 `D = 1.017`，超过 `Dmax = 0.9`，最多只能给到 5.311 V。无抗饱和时，积分器在限幅里继续涨，输入恢复后占空比在 0.9 上多停了 0.9 ms，输出冲到 12.72 V；钳位抗饱和只停 0.1 ms，峰值 11.52 V；再加输入电压前馈 `d = u·12/Vin`，峰值只有 6.46 V。剩下那 5.5 V 的过冲不是积分饱和造成的，是 0.9 的占空比碰上了恢复的 12 V，只有前馈能提前把它改掉。

## 2. 接线图示意

主电路沿用 buck-pwm，电感串 rL，负载用两只 6 Ω 电阻，一只通过开关 S_L 在 10–20 ms 并上去：

```text
                         iL →
   Vin = 12 V ---+---[ S ]---+---( L )--[ rL ]---+--------+--------+---- vo
   (S2 时 6 V)   |           |                   |        |        |
                 |          [D]                 === C    [R1]    [S_L]  10–20 ms 闭合
                 |       阳极在下                 |      6 Ω       |
                 |           |                   |        |      [R2] 6 Ω
                 +-----------+-------------------+--------+--------+---- 参考地

      vo ──► 采样（每周期开头一次，Ts = 100 μs）──► 数字 PI ──► d ──► PWM（10 kHz）──► S
```

控制框图：

```mermaid
flowchart LR
    REF["Vref = 6 V"] --> S0((Σ))
    S0 -->|e| PI["数字 PI<br/>u = Kp·e + z<br/>z += Ki·Ts·e"]
    PI --> FF["×(12 / Vin)<br/>（可选前馈）"]
    FF --> SAT["限幅 0…0.9<br/>钳位抗饱和"]
    SAT -->|d| PWM["PWM 10 kHz"]
    PWM --> PS["Buck 功率级<br/>L = 1 mH, rL = 0.1 Ω<br/>C = 100 μF, R = 6 / 3 Ω"]
    PS -->|vo| ZOH["每周期采样一次"]
    ZOH -->|负反馈| S0
```

方程：

```text
开关导通:       L·diL/dt = Vin − vo − rL·iL
关断且 iL > 0:  L·diL/dt =     − vo − rL·iL        （二极管续流）
两端都断:       iL 保持 0                            （断续，只在启动头几个周期出现）
                C·dvo/dt = iL − vo/R

第 k 个周期开头：e = Vref − vo(kTs)
                 u = Kp·e + z
                 d = min(max(u, 0), 0.9)
                 若 (u > 0.9 且 e > 0) 或 (u < 0 且 e < 0)：z 不变        （钳位抗饱和）
                 否则：z ← z + Ki·Ts·e
```

平均模型（把开关换成 `d·Vin`）的控制到输出传递函数：

```text
Gvd(s) = vo/d = Vin·R / (L·C·R·s² + (L + rL·R·C)·s + R + rL)
```

## 3. 参数表

| 符号 | 含义 | 取值 | 单位 |
|------|------|------|------|
| Vin | 直流输入（S2 欠压时 6 V） | 12 | V |
| fs / Ts | 开关频率 / 控制周期 | 10000 / 100e-6 | Hz / s |
| L | 电感（同 buck-pwm） | 1e-3 | H |
| rL | 电感铜阻 + 开关导通电阻 | 0.1 | Ω |
| C | 输出电容（buck-pwm 是 25 μF） | 100e-6 | F |
| R | 负载：0–10 ms、20–30 ms 6 Ω；10–20 ms 3 Ω | 6 / 3 | Ω |
| Vref | 电压给定，t = 0 阶跃 | 6 | V |
| Dmax | 占空比上限 | 0.9 | — |
| D_open | 开环对照的固定占空比 | 0.5 | — |
| Kp, Ki（PI-A，推荐） | 比例 / 积分增益 | 0.02 / 60 | 1/V，1/(V·s) |
| Kp, Ki（PI-B） | Ki 偏大 | 0.02 / 150 | 同上 |
| Kp, Ki（PI-C） | Ki 偏小 | 0.02 / 20 | 同上 |
| Kp, Ki（PI-D） | Kp 偏大 | 0.10 / 60 | 同上 |
| 误差带 | 恢复时间的判据 Vref ± 1% | ±0.06 | V |
| t_end | 仿真时长 | 30 | ms |

由参数算出的量（脚本打印）：

| 量 | 值 | 说明 |
|----|---:|------|
| f0 = 1/(2π√(LC)) | 503.292 Hz | LC 谐振频率 |
| Z0 = √(L/C) | 3.162 Ω | 输出特征阻抗 |
| ζ（R = 6 Ω / 3 Ω） | 0.277 / 0.534 | 负载越轻阻尼越小，含 rL 的贡献 |
| 开环 D = 0.5 的输出（6 Ω / 3 Ω） | 5.901639 / 5.806452 V | `D·Vin·R/(R + rL)` |
| 输出 6 V 需要的 D（6 Ω / 3 Ω） | 0.508333 / 0.516667 | `Vref·(R + rL)/(R·Vin)` |
| Vin = 6 V、D = 0.9 时最高输出 | 5.311475 V | S2 欠压时闭环也到不了 6 V |
| ΔiL 公式 / 开关模型 | 0.300000 / 0.300992 A | 负载阶跃前最后一个周期 |
| Δvo 公式 / 开关模型 | 0.037500 / 0.038844 V | 100 μF 时纹波只有 buck-pwm 的四分之一 |

Kp 的单位是「每伏误差给多少占空比」。`Kp = 0.02` 意味着差 1 V 只多给 0.02 的占空比，乘上 `Vin = 12 V` 才是 0.24 V。环路增益里 `Vin` 是串在里面的：同一组 Kp、Ki，输入电压翻倍，穿越频率也差不多翻倍。

## 4. 预期曲线

对照下图（由 `python/buck_voltage_loop.py` 生成）。主工况 S1：0 ms 给定 6 V；10 ms 负载 6 → 3 Ω；20 ms 恢复 6 Ω。S2：R = 6 Ω，10–20 ms 输入 12 V → 6 V。

![S1：PI-A 启动不超调、10 ms 负载阶跃跌到约 4.39 V 后 3.9 ms 回到 6 V ± 1%，开环稳在 5.81 V；PI-B 在 6 Ω 下持续振荡，PI-D 振荡收不住，PI-C 太慢；开环跌落随 C 加大而变浅；S2 输入跌落时无抗饱和峰值约 12.7 V、钳位约 11.5 V、加前馈约 6.5 V](img/buck_voltage_loop_curves.png)

所有指标都用**每个开关周期的平均电压**计算，把 0.04 V 的开关纹波平均掉。跌落 = 6 V − 区间里的最低周期平均值；恢复时间 = 从事件时刻到周期平均值进入并**保持**在 6 V ± 1% 以内；「—」表示到区间结束（10 ms）都没进带。开关模型（S1，表中数字）：

| 量 | 开环 D = 0.5 | PI-A（0.02, 60） | PI-B（0.02, 150） | PI-C（0.02, 20） | PI-D（0.10, 60） |
|----|---:|---:|---:|---:|---:|
| 启动最高电压 | 8.256 V | 5.996 V | 8.212 V | 5.317 V | 6.098 V |
| 启动电感电流峰值 | 2.239 A | 1.169 A | 2.064 A | 1.049 A | 2.067 A |
| 启动到 ±1% | — | 6.5 ms | —（振荡） | —（太慢） | —（振荡） |
| 9–10 ms 平均电压（6 Ω） | 5.903 V | 5.985 V | 5.485 V | 5.251 V | 5.886 V |
| 负载阶跃最低电压 | 4.255 V | 4.388 V | 4.100 V | 3.931 V | 4.526 V |
| 跌落（相对 6 V） | 1.745 V | 1.612 V | 1.900 V | 2.069 V | 1.474 V |
| 负载阶跃恢复到 ±1% | —（静差） | 3.9 ms | 6.0 ms | — | 2.7 ms |
| 3 Ω 稳态电压 | 5.806 V | 6.001 V | 5.997 V | 5.910 V | 6.001 V |
| 3 Ω 稳态占空比 | 0.500 | 0.5167 | 0.5170 | 0.5094 | 0.5168 |
| 甩负载最高电压 | 7.947 V | 8.059 V | 8.216 V | 7.961 V | 7.752 V |
| 甩负载恢复到 ±1% | —（静差） | 7.3 ms | —（振荡） | 5.5 ms | 8.1 ms |

几个读法：

- **静差。** 开环 3 Ω 稳态 5.806452 V，就是 `D·Vin·R/(R + rL)`；PI-A 的占空比自己从 0.508 涨到 0.5167，正好是参数表里算的 0.516667。
- **跌落主要看 LC。** 开环从阶跃前稳态（5.903 V）算起掉 1.648 V，PI-A 从 5.985 V 算起掉 1.597 V，只差 0.05 V。PI-D 的 Kp 大五倍也只少掉 0.14 V，还换来了振荡。看最低点的原始波形（含纹波）：开环 4.233 V，PI-A 4.364 V。
- **甩负载同样靠电容硬扛。** 电感里多出来的 1 A 只能先充进电容。相对 6 V，PI-A 上冲 2.059 V，比开环的 1.947 V 还大；但开环甩负载前停在 5.806 V，相对各自甩负载前的电压，开环涨了 2.140 V，PI-A 涨了 2.058 V，差不多。
- **PI-B 的振荡和负载有关。** 6 Ω 时一直大幅振荡（启动段最高 8.212 V、甩负载后最高 8.216 V，都收不回来），并上 3 Ω 以后 6.0 ms 就稳在 5.997 V。下表的裕度解释了这件事。
- **平均模型和开关模型基本重合。** PI-A 两个模型的周期平均电压，2 ms 以后最大差 0.069 V（启动头 0.4 ms 差 0.19 V，那时电感电流很小，开关模型短暂断续，平均模型不会）。表中开环、PI-A、PI-C 的电压指标两种模型相差不到 0.015 V，时间指标相同；PI-B、PI-D 本身在振荡，两种模型差得多（如 PI-D 启动最高 6.098 / 6.268 V）。

环路裕度（平均模型连续近似 `L(s) = (Kp + Ki/s)·Gvd(s)`，再乘 `e^(−s·Ts)` 计入数字控制一个周期的延时）：

| 组 | R | 穿越频率 | 相位裕度（不计延时 / 计入延时） | 增益裕度（计入延时） |
|----|---|---:|---:|---:|
| PI-A | 6 Ω | 122.3 Hz | 96.3° / 91.9° | 7.86 dB |
| PI-A | 3 Ω | 116.6 Hz | 89.3° / 85.1° | 15.56 dB |
| PI-B | 6 Ω | 528.4 Hz | 15.6° / **−3.5°** | **−0.34 dB** |
| PI-B | 3 Ω | 317.3 Hz | 57.8° / 46.4° | 5.92 dB |
| PI-C | 6 Ω | 38.9 Hz | 101.3° / 99.9° | 14.34 dB |
| PI-D | 6 Ω | 701.7 Hz | 32.3° / 7.0° | 1.76 dB |
| PI-D | 3 Ω | 557.2 Hz | 71.2° / 51.1° | 8.41 dB |

PI-A 的增益裕度只有 7.86 dB，来自 503 Hz 的谐振峰：所以负载阶跃和甩负载后都能看到一串频率接近谐振、衰减得不快的小振荡。这不是仿真误差，是电压单环 PI 的典型样子。

开环跌落随 C 的变化（开关模型，从开环稳态起步，负载 6 → 3 Ω）：

| C | √(L/C) | 阶跃前稳态 | 跌落（相对阶跃前） |
|---|---:|---:|---:|
| 25 μF（buck-pwm） | 6.32 Ω | 5.902 V | 2.169 V |
| 100 μF（本卡） | 3.16 Ω | 5.902 V | 1.646 V |
| 220 μF | 2.13 Ω | 5.906 V | 1.332 V |
| 470 μF | 1.46 Ω | 5.923 V | 1.065 V |

C 加大跌落变浅，但不是按 √(L/C) 成比例：负载是电阻，电压掉下去它要的电流也跟着少。470 μF 那一行阶跃前还带着一点启动振荡的尾巴。注意 PI-A 的增益只针对 100 μF 调过；换 C 以后谐振频率和峰值都变，要重新调。

S2：R = 6 Ω，10–20 ms 输入 12 V → 6 V（开关模型）：

| 量 | 开环 D = 0.5 | PI-A 无抗饱和 | PI-A 钳位抗饱和 | PI-A 钳位 + 输入前馈 |
|----|---:|---:|---:|---:|
| 欠压期间末尾电压 | 2.950 V | 5.311 V | 5.311 V | 5.311 V |
| 欠压期间限幅时长（10 ms 中） | 0 | 5.8 ms | 5.8 ms | 10.0 ms |
| 输入恢复后占空比停在 0.9 的时长 | 0 | 0.9 ms | 0.1 ms | 0 |
| 输入恢复后最高电压 | 7.079 V | 12.723 V | 11.517 V | 6.457 V |
| 输入恢复后回到 ±1% | — | 9.0 ms | 8.8 ms | 4.7 ms |

欠压期间三条闭环曲线都停在 5.311 V，就是 `0.9 × 6 × 6/6.1`，闭环也变不出电压。区别都在输入恢复之后。抗饱和只解决「积分器欠的账」（0.9 ms → 0.1 ms、峰值少 1.2 V）；前馈在输入跳回 12 V 的那个周期就把占空比减半，才是压住过冲的主力。没有前馈时，限幅期间还能看到占空比被积分慢慢推到 0.9（右下图蓝 / 红线 10–14 ms），前馈时它一步跳到 0.9。

## 5. 常见报错

| 现象 | 原因 | 处理 |
|------|------|------|
| 一闭环输出就冲到 12 V 或掉到 0 | 反馈接成正反馈（Sum 是 `-+`），或 PI 输出的符号反了 | Sum 用 `+-`，正端 Vref、负端 vo；先开环把功率级复现出 5.90 V |
| PI 参数照抄却一直振荡 | Ki 填成了 600、Kp 填成了 2 之类：把「占空比 / 伏」误当成「伏 / 伏」，少除了 Vin | 本卡 Kp、Ki 输出的是占空比（0–1）。若 PI 输出接受控电压源（伏），增益要乘 12 |
| PI-A 在 3 Ω 很好，回到 6 Ω 就振 | 轻载 LC 阻尼更小（ζ 0.534 → 0.277），谐振峰更高 | 按最轻负载校核裕度；本卡 PI-B 就是这个例子 |
| 加大 Kp 想压跌落，结果越调越振 | 电压单环的穿越频率被推过 503 Hz 谐振峰，相位裕度没了 | 跌落主要靠 C 或电流内环；电压单环 PI 的穿越频率留在 f0 的四分之一左右 |
| 理想 Buck 开环、闭环换负载电压都不变，看不出闭环的用处 | 功率级无损，`Vo = D·Vin` 与负载无关 | 电感串 rL（本卡 0.1 Ω），或做输入电压阶跃 |
| 输入掉电恢复后输出冲到十几伏 | 占空比顶在 Dmax，且积分器继续累积（无抗饱和） | PID 块 *Anti-windup* 选 `clamping`；再加输入电压前馈 `d = u·Vin_nom/Vin` |
| Discrete PID 的结果和脚本对不上一个周期 | 积分方法不同：脚本是「先用 z 再更新」，相当于 Forward Euler | Discrete PID Controller 的 Integrator method 选 **Forward Euler**，Sample time = `1e-4` |
| 周期平均电压正常，但示波器读到的跌落多 0.02 V | 读的是含纹波的原始波形 | 本卡表中是周期平均；原始波形最低点 PI-A 4.364 V，开环 4.233 V |
| 恢复时间每次读都不一样 | 用了 ±2% 或 ±5%，或从波形「看着差不多」那一刻算 | 本卡统一 ±1%（±0.06 V），而且要求进带后不再出带 |
| 开关模型仿真很慢或纹波发毛 | 最大步长大于开关周期的百分之一 | Max step size ≤ `1e-6`；脚本每周期约 200 步，开关沿落在步长边界 |
| 启动头几个周期电流贴在 0 | 占空比从 0 慢慢涨，电流还很小，二极管 Buck 进入断续 | 正常现象；平均模型这一小段会和开关模型差约 0.19 V |
| Python 报 `ModuleNotFoundError: scipy`（或 matplotlib） | 未装案例依赖 | `pip install -r cases/buck-voltage-loop/python/requirements.txt` |
| MATLAB 报「脚本中的函数定义必须出现在文件末尾」 | 版本早于 R2016b | 用 R2016b 以上；或把末尾 3 个函数各存成同名 `.m` |

## 6. 平台指引

三个平台用同一组参数。Python 与 MATLAB 都给出可运行脚本；Simulink 按下面的模块清单搭，不附带 `.slx`。逐步说明见 [`simulink/README.md`](simulink/README.md)。

本环境没有 MATLAB / Simulink。Simulink 的模块清单没有在 Simulink 里点过；表中数字全部来自 Python 脚本的实际运行。MATLAB 脚本的计算部分在 GNU Octave 9.4 里实际跑过（函数移到文件开头以适配 Octave，约 33 s），打印的 113 个字段与 Python 逐位相同；绘图部分因本环境缺字体、无显示没有出图。第一次上课前请在 MATLAB 中先跑一遍，对照第 4 节的数字。

### Simulink

在 buck-pwm 的 Simscape 电路上改：

| 模块 | 库路径 | 参数 |
|------|--------|------|
| 电感 Inductor | Simscape / Foundation Library / Electrical / Electrical Elements | `1e-3` H，Series resistance = `0.1` Ω，初始电流 0 |
| 电容 Capacitor | 同上 | `100e-6` F，ESR = 0，初始电压 0 |
| 负载 R1、R2 | 同上 | 各 `6` Ω；R2 串一个 Switch（Simscape / Foundation / Electrical / Electrical Elements），控制端接 Step 组合：10 ms 闭合、20 ms 断开 |
| Voltage Sensor → PS-Simulink Converter | Simscape / Foundation / Electrical Sensors、Simscape / Utilities | 单位 `V` |
| Constant `Vref` | Simulink / Sources | `6` |
| Sum | Simulink / Math Operations | `+-` |
| Discrete PID Controller | Simulink / Discrete | Controller = PI，Form = Parallel，P = `0.02`，I = `60`，Sample time = `1e-4`，Integrator method = Forward Euler；Output saturation：Upper `0.9`、Lower `0`，Anti-windup = `clamping` |
| Repeating Sequence | Simulink / Sources | Time values = `[0 1e-4]`，Output values = `[0 1]`（0→1 锯齿，周期 100 μs） |
| Relational Operator | Simulink / Logic and Bit Operations | `>`：上端 PID 输出 d，下端锯齿；输出经 Data Type Conversion（double）得到 0/1 栅极信号 |
| Simulink-PS Converter | Simscape / Utilities | 接开关栅极，不开输入滤波 |

求解器：**Variable-step / ode23t**，Stop time = `0.03`，Max step size = `1e-6`，Relative tolerance = `1e-4`。

读数：0–10 ms 电压从 0 爬到 6 V、不超调，约 6.5 ms 进 5.94–6.06 V；10 ms 掉到约 4.4 V（周期平均），约 3.9 ms 回到 ±1%；20 ms 冲到约 8.06 V，约 7.3 ms 回来。开环对照：PID 换成 Constant `0.5`，3 Ω 时稳在约 5.81 V。开关管 Ron、二极管模型和脚本不完全一样，第 3 位小数对不上很正常。

没有 Simscape 时用平均模型（只适合连续导通段）：`d·Vin` 进 `(… − vo − rL·iL)/L` 积分得 iL，`(iL − vo·(1/R))/C` 积分得 vo，`1/R` 用 `1/6 + Step(0.01, 1/6) − Step(0.02, 1/6)` 产生。细节见搭建步骤。

### MATLAB

脚本：[`matlab/buck_voltage_loop.m`](matlab/buck_voltage_loop.m)。只用基础函数（定步长 RK4 循环、`plot`），不需要工具箱。文件末尾的局部函数从 R2016b 起属于基础语言。环路裕度那张表需要频域函数，只在 Python 里算。

```matlab
run('cases/buck-voltage-loop/matlab/buck_voltage_loop.m')
```

打印的字段是 Python 的子集（理论量、S1 各组主要指标、C 对比、S2），积分器、步长和控制器写法相同，数字应逐位一致。MATLAB 打印 `NaN` 的地方，Python 打印 `nan`，都表示到区间结束没回到 ±1%。图片写到 `img/buck_voltage_loop_curves_matlab.png`（运行后才有）。

### Python

脚本：[`python/buck_voltage_loop.py`](python/buck_voltage_loop.py)。依赖 numpy、scipy、matplotlib，见 [`python/requirements.txt`](python/requirements.txt)。`scipy.signal` 用于环路裕度。运行约 3 s。

```bash
pip install -r cases/buck-voltage-loop/python/requirements.txt
python cases/buck-voltage-loop/python/buck_voltage_loop.py
```

控制台应出现（节选；完整输出约 250 行）：

```text
Buck voltage-mode PI loop, load step
[theory]
  f0_Hz                                    = 503.292121
  Z0_ohm                                   = 3.162278
  zeta_R6                                  = 0.277035
  Vo_open_D0.5_R3_V                        = 5.806452
  D_needed_R3                              = 0.516667
  Vo_max_at_Vin6V_R6_V                     = 5.311475
[loop margins: continuous L(s) = (Kp + Ki/s)*Gvd(s); 'delay' multiplies e^(-s*Ts)]
  PI-A_R6_fc_delay_Hz                      = 122.301216
  PI-A_R6_pm_delay_deg                     = 91.895546
  PI-A_R6_gm_delay_dB                      = 7.856767
  PI-B_R6_pm_delay_deg                     = -3.461890
[S1: startup 0-10 ms | load step 10-20 ms (6->3 ohm) | release 20-30 ms (3->6 ohm); metrics on per-period mean vo, band +/-1%]
  S1_sw_open_step_dip_from_pre_V           = 1.647585
  S1_sw_open_Vend_3ohm_V                   = 5.806452
  S1_sw_PI-A_start_vmax_V                  = 5.996122
  S1_sw_PI-A_start_trec_ms                 = 6.500000
  S1_sw_PI-A_step_vmin_V                   = 4.387889
  S1_sw_PI-A_step_dip_V                    = 1.612111
  S1_sw_PI-A_step_dip_from_pre_V           = 1.597364
  S1_sw_PI-A_step_trec_ms                  = 3.900000
  S1_sw_PI-A_Vend_3ohm_V                   = 6.001023
  S1_sw_PI-A_release_vmax_V                = 8.058871
  S1_sw_PI-A_release_trec_ms               = 7.300000
  S1_sw_PI-D_step_dip_V                    = 1.474019
  S1_sw_PI-D_step_trec_ms                  = 2.700000
[C sweep, open loop D = 0.5, switched model, load step 6->3 ohm (started from open-loop steady state; PI gains are tuned for 100 uF only)]
  open_C25uF_step_dip_from_pre_V           = 2.168867
  open_C470uF_step_dip_from_pre_V          = 1.064555
[S2: Vin 12 -> 6 V at 10 ms, back to 12 V at 20 ms, R = 6 ohm]
  S2_sw_PI-A-noaw_after20ms_d_at_Dmax_ms   = 0.900000
  S2_sw_PI-A-noaw_recover_vmax_V           = 12.723315
  S2_sw_PI-A_after20ms_d_at_Dmax_ms        = 0.100000
  S2_sw_PI-A_recover_vmax_V                = 11.517434
  S2_sw_PI-A-ff_recover_vmax_V             = 6.457226
[check]
  max_abs_vavg_diff_after_2ms_V            = 0.069488
  ripple_vo_pp_6ohm_meas_V                 = 0.038844
  ripple_iL_pp_6ohm_meas_A                 = 0.300992
```

字段前缀 `S1_sw_` 是开关模型，`S1_avg_` 是平均模型；`_dip_V` 相对 6 V，`_dip_from_pre_V` 相对阶跃前最后 1 ms 的平均值。曲线保存为 [`img/buck_voltage_loop_curves.png`](img/buck_voltage_loop_curves.png)。没有图形界面时只保存图片、不弹窗。

想自己调参：改脚本开头的 `PI_SETS` 字典，例如加一行 `"PI-E": (0.01, 40.0)`；作图只画 PI-A~D 四组，新加的一组只打印数字。

## 7. 课堂提问

1. 理想无损 Buck 开环换负载，平均电压变不变？本卡为什么要在电感上串 0.1 Ω？把 rL 改成 0，开环和 PI-A 在 3 Ω 下的稳态各是多少？
2. PI-A 和开环的第一下跌落只差 0.05 V，那闭环到底改善了什么？如果领导要求「跌落不超过 0.3 V」，你会先动 C、L、fs，还是先动 Kp、Ki？
3. 同一组 PI-B，为什么 3 Ω 稳定、6 Ω 振荡？用 ζ = 0.534 和 0.277 解释谐振峰，再对照裕度表。
4. 把 Kp 从 0.02 加到 0.1，负载阶跃恢复快了，为什么启动后反而振个不停？穿越频率从 122 Hz 跑到了多少？
5. S2 里钳位抗饱和只把峰值从 12.72 V 降到 11.52 V，剩下的过冲是谁造成的？前馈 `d = u·12/Vin` 为什么一步就能解决？如果 Vin 的采样有 10% 误差，会怎样？
6. 想把跌落压下去，给电压环里面再套一个电感电流环。内环该测平均电流还是谷值电流？内环带宽受什么限制（提示：fs = 10 kHz、一个周期的计算延时）？

## 8. 相关链接

- 案例卡字段约定：[docs/case-convention.md](../../docs/case-convention.md)
- 功率级从这里来：[Buck 变换器开环 PWM（buck-pwm）](../buck-pwm/README.md)。那边 `C = 25 μF`、理想无损，`Vo = D·Vin`；本卡 `C = 100 μF`、`rL = 0.1 Ω`，开环 6 Ω 时 5.90 V。
- 同样的「PI + 限幅 + 抗饱和」在电机上：[直流电机 PI 转速环（pi-speed-loop）](../pi-speed-loop/README.md)。那边的结论「单环 + 限幅压不住启动电流，要靠电流内环」在这里换成了「单环压不住负载阶跃的第一下跌落」。
- 输出 LC 的二阶振荡：[RLC 串联阶跃（rlc-series-step）](../rlc-series-step/README.md)。本卡电阻并联在电容上，`ζ` 的写法见 buck-pwm。
