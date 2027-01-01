# 主题队列 · 仿真案例卡

状态：`todo` 待做 / `doing` 进行中 / `done` 已完成。自动化按顺序取第一条 `todo`。

| # | slug | 主题 | 状态 | 备注 |
|---|------|------|------|------|
| 1 | `rl-step` | RL 电路阶跃响应 | done | 时间常数 τ=L/R |
| 2 | `rc-charge` | RC 充放电 | done | τ=RC，63.2% |
| 3 | `rlc-series-step` | RLC 串联阶跃：欠/临界/过阻尼 | done | ζ 对比 |
| 4 | `buck-pwm` | Buck 变换器开环 PWM | done | 纹波与占空比 |
| 5 | `boost-pwm` | Boost 变换器开环 PWM | done | Vo=Vin/(1-D) |
| 6 | `single-phase-rectifier` | 单相桥式整流 + 电容滤波 | done | 纹波估算 |
| 7 | `three-phase-inverter-spwm` | 三相 SPWM 逆变器 | done | 调制比与线电压 |
| 8 | `motor-vf` | 异步电机 V/f 恒压频比控制 | done | 低频补偿 |
| 9 | `dc-motor-open-loop` | 直流电机开环启动 | done | 电流冲击 |
| 10 | `pi-speed-loop` | 直流电机 PI 转速环 | done | Kp/Ki 调试 |
| 11 | `transformer-inrush` | 变压器励磁涌流 | done | 合闸角影响 |
| 12 | `three-phase-short-circuit` | 三相短路电流暂态 | done | 非周期分量 |
| 13 | `pll-grid-sync` | SRF-PLL 锁相 | done | 动态跟踪 |
| 14 | `pv-mppt-po` | 光伏 MPPT 扰动观察法 | done | 步长取舍 |
| 15 | `three-phase-bridge-rectifier` | 三相桥式全控整流（触发角 α） | done | Ud=2.34U₂cosα，阻感负载 |
| 16 | `buck-voltage-loop` | Buck 变换器电压闭环 PI | done | 负载阶跃，接上 buck-pwm |
| 17 | `reactive-compensation` | 并联电容无功补偿 | done | cosφ 提升与过补偿 |
| 18 | `induction-motor-dol-start` | 异步电机直接启动 | done | 启动电流倍数与转矩，接上 motor-vf |
| 19 | `lc-harmonic-filter` | 单调谐 LC 滤波器抑制 5 次谐波 | done | 调谐点与品质因数 |
| 20 | `grid-tie-inverter-pr` | 单相并网逆变器 PR 电流环 | done | 电流 THD，接上 pll-grid-sync |
| 21 | `three-phase-unbalanced-load` | 三相不对称负载的星形连接 | todo | 中性线通断与中性点偏移 |
| 22 | `transformer-voltage-regulation` | 变压器外特性与效率 | todo | 负载率及功率因数的影响 |
| 23 | `pv-partial-shading` | 光伏组串局部遮挡 | todo | 旁路二极管与多峰 P-V 曲线，接 pv-mppt-po |
| 24 | `dc-motor-cascade-control` | 直流电机转速电流双闭环调速 | todo | 电流限幅与负载扰动，接 pi-speed-loop |
| 25 | `inverter-dead-time` | 三相逆变器死区效应 | todo | 输出电压偏差与谐波，接 three-phase-inverter-spwm |
| 26 | `microgrid-droop-control` | 孤岛微电网逆变器下垂控制 | todo | 功率分配与频率偏差，接 grid-tie-inverter-pr |
