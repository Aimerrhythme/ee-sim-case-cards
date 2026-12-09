#!/usr/bin/env python3
"""Buck 变换器电压闭环 PI，负载阶跃（教学演示）。

功率电路接续 buck-pwm：Vin = 12 V，fs = 10 kHz，L = 1 mH，给定 6 V，R = 6 Ω。
两处改动：电容换成 100 μF（25 μF 时输出特征阻抗 √(L/C) = 6.3 Ω，1 A 负载阶跃
开环就要掉 2 V 以上，不适合讲闭环）；电感串 0.1 Ω 的等效电阻 rL（电感铜阻
+ 开关导通电阻的合计），让开环输出随负载变化，闭环才有东西可以纠正。

状态是电感电流 iL 和输出电压 vo::

    开关导通:        L diL/dt = Vin - vo - rL*iL
    关断且 iL > 0:   L diL/dt =     - vo - rL*iL   （二极管续流）
    两端都断:        iL 保持 0（断续，DCM）
    C dvo/dt = iL - vo/R

两种模型：
- 开关模型（sw）：按占空比通断，定步长 RK4，每个开关周期约 200 步，开通和关断都落在步长边界上；
- 平均模型（avg）：开关换成 d*Vin 的受控源，同样的步长。只在连续导通时等价。

控制器是数字的，每个开关周期开头采样一次 vo（以及 iL），算出本周期的占空比::

    电压单环 PI：  e = Vref - vo,  u = Kp*e + z,  d = sat(u, 0, Dmax)
                    z += Ki*Ts*e   （钳位抗饱和：u > Dmax 且 e > 0，或 u < 0 且 e < 0 时不积分）
    输入前馈（可选）：d = sat(u * Vin_nom / Vin, 0, Dmax)

工况（主工况 S1）：t = 0 给定 6 V（阶跃）；10 ms 负载 6 Ω → 3 Ω；20 ms 负载 3 Ω → 6 Ω；30 ms 结束。
工况 S2：R = 6 Ω，10 ms 输入 12 V → 6 V（欠压，占空比顶到 Dmax），20 ms 恢复 12 V，
比较无抗饱和 / 钳位抗饱和 / 钳位 + 输入前馈。

指标用每个开关周期的平均电压（把开关纹波平均掉）计算：
跌落 = Vref - 最低周期平均值；恢复时间 = 从阶跃时刻到周期平均值进入并保持在 Vref ± 1% 以内。

用法（在仓库根目录或本目录均可）::

    python cases/buck-voltage-loop/python/buck_voltage_loop.py

无图形界面时只保存图片、不弹窗。依赖见 requirements.txt。
"""

from __future__ import annotations

import math
import os
import sys
from pathlib import Path

if not os.environ.get("DISPLAY") and not os.environ.get("WAYLAND_DISPLAY"):
    import matplotlib

    matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from scipy import signal

VIN = 12.0  # V
FS = 10_000.0  # Hz
T_SW = 1.0 / FS
L = 1e-3  # H
C = 100e-6  # F（buck-pwm 是 25 μF，见文件头说明）
C_PWM = 25e-6  # F，buck-pwm 原值，只用于开环跌落对照
R_L = 0.1  # Ω，电感铜阻 + 开关导通电阻
VREF = 6.0  # V
R_LIGHT = 6.0  # Ω，1 A
R_HEAVY = 3.0  # Ω，2 A
D_MAX = 0.9
D_OPEN = 0.5
N_PER = 200  # 每个开关周期的 RK4 步数（开通、关断各自取整）
T_LOAD_ON = 10e-3
T_LOAD_OFF = 20e-3
T_END = 30e-3
BAND = 0.01 * VREF  # ±1 %
VIN_SAG = 6.0  # S2 欠压时的输入

# 电压单环 PI 三组：Kp 单位 1/V（占空比/伏），Ki 单位 1/(V·s)
PI_SETS = {
    "PI-A": (0.02, 60.0),
    "PI-B": (0.02, 150.0),
    "PI-C": (0.02, 20.0),
    "PI-D": (0.10, 60.0),
}
C_SWEEP = (25e-6, 100e-6, 220e-6, 470e-6)  # 开环跌落对 C 的依赖


# ---------------------------------------------------------------- 仿真核心

def load_r(t: float, scenario: str) -> float:
    if scenario == "S1" and T_LOAD_ON <= t < T_LOAD_OFF:
        return R_HEAVY
    return R_LIGHT


def vin_at(t: float, scenario: str) -> float:
    if scenario == "S2" and T_LOAD_ON <= t < T_LOAD_OFF:
        return VIN_SAG
    return VIN


def simulate(
    model: str,
    ctrl: dict,
    scenario: str = "S1",
    cap: float = C,
    t_end: float = T_END,
    x0: tuple[float, float] = (0.0, 0.0),
) -> dict[str, np.ndarray]:
    """model = 'sw' 或 'avg'。ctrl['kind'] = 'open' / 'pi'；'aw' 抗饱和开关，'ff' 输入电压前馈。"""
    n_cyc = int(round(t_end / T_SW))
    il, vo = x0
    z = 0.0
    t_list: list[float] = []
    il_list: list[float] = []
    vo_list: list[float] = []
    tk = np.arange(n_cyc) * T_SW
    vavg = np.empty(n_cyc)
    duty = np.empty(n_cyc)
    sat_k = np.zeros(n_cyc, dtype=bool)
    for k in range(n_cyc):
        t0 = k * T_SW
        res = load_r(t0, scenario)
        vin = vin_at(t0, scenario)
        kind = ctrl["kind"]
        if kind == "open":
            d = ctrl["D"]
        else:  # pi
            e = VREF - vo
            u = ctrl["Kp"] * e + z
            gain = VIN / vin if ctrl.get("ff", False) else 1.0  # 输入电压前馈
            d_raw = u * gain
            d = min(max(d_raw, 0.0), D_MAX)
            hold = (d_raw > D_MAX and e > 0.0) or (d_raw < 0.0 and e < 0.0)
            sat_k[k] = d_raw > D_MAX or d_raw < 0.0
            if ctrl.get("aw", True) is False or not hold:
                z += ctrl["Ki"] * T_SW * e
        duty[k] = d

        if model == "sw":
            segs = []
            n_on = int(math.ceil(d * N_PER - 1e-9))
            n_off = int(math.ceil((1.0 - d) * N_PER - 1e-9))
            if n_on > 0:
                segs.append((1.0, d * T_SW / n_on, n_on))
            if n_off > 0:
                segs.append((0.0, (1.0 - d) * T_SW / n_off, n_off))
        else:
            segs = [(d, T_SW / N_PER, N_PER)]

        area = 0.0
        t = t0
        for q, h, n in segs:
            for _ in range(n):
                idle = model == "sw" and q == 0.0 and il <= 0.0

                def f(i: float, v: float) -> tuple[float, float]:
                    if idle:
                        return 0.0, -v / (res * cap)
                    return (q * vin - v - R_L * i) / L, (i - v / res) / cap

                a1, b1 = f(il, vo)
                a2, b2 = f(il + 0.5 * h * a1, vo + 0.5 * h * b1)
                a3, b3 = f(il + 0.5 * h * a2, vo + 0.5 * h * b2)
                a4, b4 = f(il + h * a3, vo + h * b3)
                v_prev = vo
                il += h / 6.0 * (a1 + 2 * a2 + 2 * a3 + a4)
                vo += h / 6.0 * (b1 + 2 * b2 + 2 * b3 + b4)
                if model == "sw" and q == 0.0 and il < 0.0:
                    il = 0.0
                area += 0.5 * (v_prev + vo) * h
                t += h
                t_list.append(t)
                il_list.append(il)
                vo_list.append(vo)
        vavg[k] = area / T_SW
    return {
        "t": np.array(t_list),
        "il": np.array(il_list),
        "vo": np.array(vo_list),
        "tk": tk,
        "vavg": vavg,
        "duty": duty,
        "sat": sat_k,
    }


def window_metrics(run: dict, t_a: float, t_b: float) -> dict[str, float]:
    """[t_a, t_b) 区间内，用周期平均电压算跌落/上冲/恢复时间。"""
    tk = run["tk"]
    m = (tk >= t_a - 1e-12) & (tk < t_b - 1e-12)
    va = run["vavg"][m]
    bad = np.where(np.abs(va - VREF) > BAND)[0]
    if len(bad) == 0:
        t_rec = 0.0
    elif bad[-1] == len(va) - 1:
        t_rec = float("nan")  # 到区间结束都没回到带内
    else:
        t_rec = (bad[-1] + 1) * T_SW
    tr = run["t"]
    mr = (tr > t_a) & (tr <= t_b)
    return {
        "vmin": float(va.min()),
        "vmax": float(va.max()),
        "t_rec_ms": t_rec * 1e3,
        "v_end": float(va[-10:].mean()),  # 区间最后 1 ms
        "vmin_raw": float(run["vo"][mr].min()),
        "vmax_raw": float(run["vo"][mr].max()),
        "d_end": float(run["duty"][m][-10:].mean()),
        "il_max": float(run["il"][mr].max()),
    }


# ---------------------------------------------------------------- 线性分析

def plant_tf(res: float, cap: float = C) -> tuple[np.ndarray, np.ndarray]:
    """平均模型 vo/d（CCM）：Vin*R / (L*C*R s² + (L + rL*R*C) s + R + rL)。"""
    return np.array([VIN * res]), np.array([L * cap * res, L + R_L * res * cap, res + R_L])


def loop_margins(kp: float, ki: float, res: float) -> dict[str, float]:
    """连续近似 L(s) = (Kp + Ki/s)·Gvd(s)，再乘 e^(-s·Ts) 计入数字控制一个周期的延时。"""
    nump, denp = plant_tf(res)
    num = np.polymul([kp, ki], nump)
    den = np.polymul([1.0, 0.0], denp)
    w = np.logspace(0, math.log10(math.pi * FS), 200_000)
    _, h = signal.freqs(num, den, w)
    out = {}
    for tag, hh in (("nodelay", h), ("delay", h * np.exp(-1j * w * T_SW))):
        mag = np.abs(hh)
        ph = np.unwrap(np.angle(hh))
        ic = np.where(np.diff(np.sign(mag - 1.0)) != 0)[0]
        ip = np.where(np.diff(np.sign(ph + math.pi)) != 0)[0]
        i_c = ic[-1] if len(ic) else None  # 最后一次穿越 0 dB
        out[f"fc_{tag}_Hz"] = w[i_c] / (2 * math.pi) if i_c is not None else float("nan")
        out[f"pm_{tag}_deg"] = 180.0 + math.degrees(ph[i_c]) if i_c is not None else float("nan")
        out[f"gm_{tag}_dB"] = -20.0 * math.log10(mag[ip[0]]) if len(ip) else float("inf")
    return out


# ---------------------------------------------------------------- 打印、画图

def _line(key: str, value: float) -> str:
    return f"  {key:<40s} = {value:.6f}"


def _enable_cjk() -> None:
    for path in (
        "/usr/share/fonts/truetype/wqy/wqy-microhei.ttc",
        "/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf",
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
    ):
        if Path(path).is_file():
            font_manager.fontManager.addfont(path)
            name = font_manager.FontProperties(fname=path).get_name()
            plt.rcParams["font.family"] = ["DejaVu Sans", name]
            plt.rcParams["axes.unicode_minus"] = False
            return


def _events(ax) -> None:
    for tv in (T_LOAD_ON, T_LOAD_OFF):
        ax.axvline(tv * 1e3, color="k", lw=0.6, ls=":")
    ax.axhspan(VREF - BAND, VREF + BAND, color="C1", alpha=0.15)


def plot_all(runs: dict, c_sweep: dict, out: Path) -> None:
    _enable_cjk()
    fig, axes = plt.subplots(3, 2, figsize=(13, 11.5))
    ms = 1e3
    half = 0.5 * T_SW * ms  # 周期平均值画在周期中点

    ax = axes[0, 0]
    r = runs["S1_sw_PI-A"]
    ra = runs["S1_avg_PI-A"]
    ro = runs["S1_sw_open"]
    ax.plot(r["t"] * ms, r["vo"], color="0.7", lw=0.6, label="vo 开关模型（含纹波，PI-A）")
    ax.plot(r["tk"] * ms + half, r["vavg"], color="C0", lw=1.4, label="周期平均（PI-A）")
    ax.plot(ra["tk"] * ms + half, ra["vavg"], "--", color="C3", lw=1.0, label="平均模型（PI-A）")
    ax.plot(ro["tk"] * ms + half, ro["vavg"], color="C2", lw=1.0, label="开环 D = 0.5")
    _events(ax)
    ax.set_ylim(0, 9)
    ax.set_xlabel("t / ms")
    ax.set_ylabel("vo / V")
    ax.set_title("S1：0 ms 给定 6 V → 10 ms 负载 6→3 Ω → 20 ms 恢复 6 Ω")
    ax.legend(loc="lower right", fontsize=8, frameon=False)

    ax = axes[0, 1]
    ax.plot(r["t"] * ms, r["il"], color="C0", lw=0.5, label="iL（PI-A）")
    ax.plot(ro["t"] * ms, ro["il"], color="C2", lw=0.5, alpha=0.6, label="iL（开环）")
    ax.set_ylim(0, 3.5)
    ax2 = ax.twinx()
    ax2.step(r["tk"] * ms, r["duty"], where="post", color="C3", lw=1.0, label="d（PI-A）")
    ax2.set_ylabel("占空比 d")
    ax2.set_ylim(0.3, 0.7)
    ax.set_xlabel("t / ms")
    ax.set_ylabel("iL / A")
    ax.set_title("电感电流与占空比（开关模型）")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=8, frameon=False)

    ax = axes[1, 0]
    for name, col in (("PI-A", "C0"), ("PI-B", "C3"), ("PI-C", "C2"), ("PI-D", "C4")):
        rr = runs[f"S1_sw_{name}"]
        kp, ki = PI_SETS[name]
        ax.plot(rr["tk"] * ms + half, rr["vavg"], color=col, lw=1.1, label=f"{name}  Kp={kp:g}, Ki={ki:g}")
    _events(ax)
    ax.set_ylim(3.5, 9)
    ax.set_xlabel("t / ms")
    ax.set_ylabel("vo 周期平均 / V")
    ax.set_title("Kp / Ki 对比（开关模型）")
    ax.legend(loc="upper left", fontsize=8, frameon=False, ncol=2)

    ax = axes[1, 1]
    for (cap, rr), col in zip(c_sweep.items(), ("C3", "C2", "C0", "C4")):
        ax.plot(rr["tk"] * ms + half, rr["vavg"], color=col, lw=1.1, label=f"开环 C = {cap * 1e6:g} μF")
    _events(ax)
    ax.set_xlim(8, 30)
    ax.set_ylim(3.5, 8.5)
    ax.set_xlabel("t / ms")
    ax.set_ylabel("vo 周期平均 / V")
    ax.set_title("第一下跌落主要看 C（开环 D = 0.5，开关模型）")
    ax.legend(loc="upper left", fontsize=8, frameon=False, ncol=2)

    ax = axes[2, 0]
    for key, col, lab in (
        ("S2_sw_open", "C2", "开环 D = 0.5"),
        ("S2_sw_PI-A-noaw", "C3", "PI-A 无抗饱和"),
        ("S2_sw_PI-A", "C0", "PI-A 钳位抗饱和"),
        ("S2_sw_PI-A-ff", "C4", "PI-A 钳位 + 输入前馈"),
    ):
        rr = runs[key]
        ax.plot(rr["tk"] * ms + half, rr["vavg"], color=col, lw=1.1, label=lab)
    _events(ax)
    ax.set_xlim(5, 30)
    ax.set_ylim(0, 13)
    ax.set_xlabel("t / ms")
    ax.set_ylabel("vo 周期平均 / V")
    ax.set_title("S2：10–20 ms 输入 12 V → 6 V，R = 6 Ω")
    ax.legend(loc="upper left", fontsize=8, frameon=False, ncol=2)

    ax = axes[2, 1]
    for key, col, lab in (
        ("S2_sw_PI-A-noaw", "C3", "无抗饱和"),
        ("S2_sw_PI-A", "C0", "钳位抗饱和"),
        ("S2_sw_PI-A-ff", "C4", "钳位 + 输入前馈"),
    ):
        rr = runs[key]
        ax.step(rr["tk"] * ms, rr["duty"], where="post", color=col, lw=1.0, label=f"d（{lab}）")
    ax.axhline(D_MAX, color="k", lw=0.6, ls="--", label="Dmax = 0.9")
    for tv in (T_LOAD_ON, T_LOAD_OFF):
        ax.axvline(tv * ms, color="k", lw=0.6, ls=":")
    ax.set_xlim(5, 30)
    ax.set_ylim(0, 1)
    ax.set_xlabel("t / ms")
    ax.set_ylabel("d")
    ax.set_title("S2 占空比：出欠压后 d 在 0.9 上停多久")
    ax.legend(loc="lower left", fontsize=8, frameon=False)

    fig.suptitle(
        "Buck 电压闭环 PI：Vin = 12 V，fs = 10 kHz，L = 1 mH，C = 100 μF，rL = 0.1 Ω，Vref = 6 V",
        fontsize=12,
    )
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


def _sat_hold_ms(run: dict, t_from: float) -> float:
    """t_from 之后占空比连续停在 Dmax 的时长。"""
    m = run["tk"] >= t_from - 1e-12
    d = run["duty"][m]
    n = 0
    for x in d:
        if x >= D_MAX - 1e-12:
            n += 1
        else:
            break
    return n * T_SW * 1e3


def main() -> int:
    here = Path(__file__).resolve().parent
    img = here.parent / "img" / "buck_voltage_loop_curves.png"
    img.parent.mkdir(exist_ok=True)

    print("Buck voltage-mode PI loop, load step")
    for k, v in (
        ("Vin_V", VIN), ("fs_Hz", FS), ("L_H", L), ("C_F", C), ("rL_ohm", R_L),
        ("Vref_V", VREF), ("R_light_ohm", R_LIGHT), ("R_heavy_ohm", R_HEAVY), ("D_max", D_MAX),
    ):
        print(_line(k, v))

    w0 = 1.0 / math.sqrt(L * C)
    print("[theory]")
    print(_line("f0_Hz", w0 / (2 * math.pi)))
    print(_line("Z0_ohm", math.sqrt(L / C)))
    for res in (R_LIGHT, R_HEAVY):
        a2, a1, a0 = L * C * res, L + R_L * res * C, res + R_L
        tag = f"R{res:g}"
        print(_line(f"zeta_{tag}", a1 / (2.0 * math.sqrt(a2 * a0))))
        print(_line(f"Vo_open_D0.5_{tag}_V", D_OPEN * VIN * res / (res + R_L)))
        print(_line(f"D_needed_{tag}", VREF * (res + R_L) / (res * VIN)))
    print(_line("Vo_max_at_Vin6V_R6_V", D_MAX * VIN_SAG * R_LIGHT / (R_LIGHT + R_L)))
    print(_line("ripple_iL_theory_A", (VIN - VREF) * (VREF / VIN) / (L * FS)))
    print(_line("ripple_vo_theory_V", (VIN - VREF) * (VREF / VIN) / (L * FS) / (8 * C * FS)))

    print("[loop margins: continuous L(s) = (Kp + Ki/s)*Gvd(s); 'delay' multiplies e^(-s*Ts)]")
    for name, (kp, ki) in PI_SETS.items():
        for res in (R_LIGHT, R_HEAVY):
            mg = loop_margins(kp, ki, res)
            for key in ("fc_delay_Hz", "pm_nodelay_deg", "pm_delay_deg", "gm_delay_dB"):
                print(_line(f"{name}_R{res:g}_{key}", mg[key]))

    runs: dict[str, dict] = {}
    open_ctrl = {"kind": "open", "D": D_OPEN}
    runs["S1_sw_open"] = simulate("sw", open_ctrl)
    runs["S1_avg_open"] = simulate("avg", open_ctrl)
    for name, (kp, ki) in PI_SETS.items():
        ctrl = {"kind": "pi", "Kp": kp, "Ki": ki, "aw": True}
        runs[f"S1_sw_{name}"] = simulate("sw", ctrl)
        runs[f"S1_avg_{name}"] = simulate("avg", ctrl)
    pia = {"kind": "pi", "Kp": PI_SETS["PI-A"][0], "Ki": PI_SETS["PI-A"][1], "aw": True}
    runs["S2_sw_open"] = simulate("sw", open_ctrl, "S2")
    runs["S2_sw_PI-A"] = simulate("sw", pia, "S2")
    runs["S2_sw_PI-A-noaw"] = simulate("sw", dict(pia, aw=False), "S2")
    runs["S2_sw_PI-A-ff"] = simulate("sw", dict(pia, ff=True), "S2")
    # C 对比从开环稳态起步（iL = Vo/R，vo = D·Vin·R/(R + rL)），排除启动振荡没衰减完的影响
    vo_ss = D_OPEN * VIN * R_LIGHT / (R_LIGHT + R_L)
    c_sweep = {cap: simulate("sw", open_ctrl, cap=cap, x0=(vo_ss / R_LIGHT, vo_ss)) for cap in C_SWEEP}

    names = ["open", *PI_SETS.keys()]
    print("[S1: startup 0-10 ms | load step 10-20 ms (6->3 ohm) | release 20-30 ms (3->6 ohm); metrics on per-period mean vo, band +/-1%]")
    for mdl in ("sw", "avg"):
        for nm in names:
            r = runs[f"S1_{mdl}_{nm}"]
            st = window_metrics(r, 0.0, T_LOAD_ON)
            ld = window_metrics(r, T_LOAD_ON, T_LOAD_OFF)
            rl = window_metrics(r, T_LOAD_OFF, T_END)
            p = f"S1_{mdl}_{nm}"
            print(_line(f"{p}_start_vmax_V", st["vmax"]))
            print(_line(f"{p}_start_trec_ms", st["t_rec_ms"]))
            print(_line(f"{p}_start_iLmax_A", st["il_max"]))
            print(_line(f"{p}_Vend_6ohm_V", st["v_end"]))
            print(_line(f"{p}_step_vmin_V", ld["vmin"]))
            print(_line(f"{p}_step_dip_V", VREF - ld["vmin"]))
            print(_line(f"{p}_step_dip_from_pre_V", st["v_end"] - ld["vmin"]))
            print(_line(f"{p}_step_trec_ms", ld["t_rec_ms"]))
            print(_line(f"{p}_Vend_3ohm_V", ld["v_end"]))
            print(_line(f"{p}_Dend_3ohm", ld["d_end"]))
            print(_line(f"{p}_release_vmax_V", rl["vmax"]))
            print(_line(f"{p}_release_rise_V", rl["vmax"] - VREF))
            print(_line(f"{p}_release_trec_ms", rl["t_rec_ms"]))
            print(_line(f"{p}_Vend_final_V", rl["v_end"]))
            if mdl == "sw":
                print(_line(f"{p}_step_vmin_raw_V", ld["vmin_raw"]))
                print(_line(f"{p}_release_vmax_raw_V", rl["vmax_raw"]))

    print("[C sweep, open loop D = 0.5, switched model, load step 6->3 ohm (started from open-loop steady state; PI gains are tuned for 100 uF only)]")
    for cap in C_SWEEP:
        tag = f"C{cap * 1e6:g}uF"
        lo = window_metrics(c_sweep[cap], T_LOAD_ON, T_LOAD_OFF)
        pre = window_metrics(c_sweep[cap], 0.0, T_LOAD_ON)
        print(_line(f"open_{tag}_Vpre_V", pre["v_end"]))
        print(_line(f"open_{tag}_step_dip_from_pre_V", pre["v_end"] - lo["vmin"]))

    print("[S2: Vin 12 -> 6 V at 10 ms, back to 12 V at 20 ms, R = 6 ohm]")
    for key in ("S2_sw_open", "S2_sw_PI-A-noaw", "S2_sw_PI-A", "S2_sw_PI-A-ff"):
        r = runs[key]
        sg = window_metrics(r, T_LOAD_ON, T_LOAD_OFF)
        rc = window_metrics(r, T_LOAD_OFF, T_END)
        m = (r["tk"] >= T_LOAD_ON) & (r["tk"] < T_LOAD_OFF)
        print(_line(f"{key}_sag_Vend_V", sg["v_end"]))
        print(_line(f"{key}_sag_saturated_ms", float(np.sum(r["sat"][m])) * T_SW * 1e3))
        print(_line(f"{key}_after20ms_d_at_Dmax_ms", _sat_hold_ms(r, T_LOAD_OFF)))
        print(_line(f"{key}_recover_vmax_V", rc["vmax"]))
        print(_line(f"{key}_recover_overshoot_V", rc["vmax"] - VREF))
        print(_line(f"{key}_recover_trec_ms", rc["t_rec_ms"]))

    print("[check]")
    ra, rs = runs["S1_avg_PI-A"], runs["S1_sw_PI-A"]
    dif = np.abs(rs["vavg"] - ra["vavg"])
    print(_line("max_abs_vavg_sw_minus_avg_PI-A_V", float(dif.max())))
    print(_line("t_of_max_diff_ms", float(rs["tk"][int(np.argmax(dif))] * 1e3)))
    m = rs["tk"] >= 2e-3
    print(_line("max_abs_vavg_diff_after_2ms_V", float(dif[m].max())))
    mr = (rs["t"] > T_LOAD_ON - T_SW - 1e-12) & (rs["t"] <= T_LOAD_ON + 1e-12)  # 负载阶跃前最后一个开关周期
    print(_line("ripple_vo_pp_6ohm_meas_V", float(rs["vo"][mr].max() - rs["vo"][mr].min())))
    print(_line("ripple_iL_pp_6ohm_meas_A", float(rs["il"][mr].max() - rs["il"][mr].min())))

    plot_all(runs, c_sweep, img)
    print(f"figure: {img.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
