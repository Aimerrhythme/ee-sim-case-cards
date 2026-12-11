#!/usr/bin/env python3
"""并联电容无功补偿：cosφ 提升与过补偿（教学演示）。

三相 380 V / 50 Hz 电源经线路阻抗 Rs + jXs 给星形 RL 负载供电，负载母线上并联
星形电容组。参数是课堂用的圆整值，不是某个现场的实测数据。

三相对称，用 αβ 分量计算（ia + jb 形式），c 相 = −a − b。状态：
    未投电容:  is = il,  (Ls + kL) dis/dt = e − (Rs + kR) is
    投入电容:  Ls dis/dt = e − Rs is − v
               kL dil/dt = v − kR il
               C  dv/dt  = is − il
    k 是负载阻抗倍数：k = 1 满载，k = 2 半载（功率因数不变）。
投入瞬间假定电容电压等于当时的母线电压（例如投入前已通过放电电阻以外的方式预充，
或只看投入后的稳态）；电容电压为 0 的投入另算，只用来说明合闸冲击。

时域用定步长 RK4（每周期 400 步）。稳态量同时用相量法直接算，两者互相对照。
符号约定：电流滞后电压（感性）时相位差 φ > 0、Q > 0；超前（容性）时 φ < 0、Q < 0。
功率因数本身不带符号，超前 / 滞后要看 φ 或 Q。

时间线：0–60 ms 满载、未补偿；60 ms 投入 450 μF；260 ms 负载减为半载，电容不切；440 ms 结束。

用法（仓库根目录）::

    python cases/reactive-compensation/python/reactive_compensation.py

无图形界面时只保存图片、不弹窗。依赖见 requirements.txt。
"""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager

UN = 380.0
F = 50.0
W = 2 * np.pi * F
E = UN / np.sqrt(3)          # 电源相电压有效值
RS = 0.02
XS = 0.08
LS = XS / W
R0 = 2.4
L0 = 7.6e-3
C_BANK = 450e-6              # 星形每相
T_SW = 0.06
T_LOAD = 0.26
T_END = 0.44
K_LIGHT = 2.0
NPER = 400
DT = 1 / (F * NPER)


def src(t):
    return np.sqrt(2) * E * np.cos(W * t), np.sqrt(2) * E * np.sin(W * t)


def phasor(C, k=1.0):
    """稳态相量解。C 为星形每相电容。返回母线处看到的电源侧量。"""
    Zs = complex(RS, XS)
    Zl = k * complex(R0, W * L0)
    Zp = Zl if C == 0 else 1 / (1 / Zl + 1j * W * C)
    I = E / (Zs + Zp)
    V = I * Zp
    S = 3 * V * np.conj(I)
    Il = V / Zl
    Ic = V * 1j * W * C if C else 0
    ang = np.degrees(np.angle(V / I))
    return {
        "I": abs(I), "VLL": abs(V) * np.sqrt(3), "P": S.real, "Q": S.imag,
        "S": abs(S), "pf": S.real / abs(S), "ang": ang,
        "Il": abs(Il), "Ic": abs(Ic), "Ploss": 3 * abs(I) ** 2 * RS,
        "PL": 3 * abs(Il) ** 2 * Zl.real, "QL": 3 * abs(Il) ** 2 * Zl.imag,
        "QC": 3 * abs(Ic) ** 2 / (W * C) if C else 0.0,
    }


def rk4_segment(f, t0, t1, x0):
    n = int(round((t1 - t0) / DT))
    ts = t0 + DT * np.arange(n + 1)
    xs = np.empty((n + 1, len(x0)))
    xs[0] = x0
    x = np.array(x0, dtype=float)
    for i in range(n):
        t = ts[i]
        k1 = f(t, x)
        k2 = f(t + DT / 2, x + DT / 2 * k1)
        k3 = f(t + DT / 2, x + DT / 2 * k2)
        k4 = f(t + DT, x + DT * k3)
        x = x + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        xs[i + 1] = x
    return ts, xs


def simulate(C=C_BANK, t_sw=T_SW, t_load=T_LOAD, t_end=T_END, k_light=K_LIGHT, precharge=True):
    Zs = complex(RS, XS)
    Zl = complex(R0, W * L0)
    I0 = E / (Zs + Zl)
    x0 = [np.sqrt(2) * I0.real, np.sqrt(2) * I0.imag]

    def f_no(t, x):
        ea, eb = src(t)
        Lt, Rt = LS + L0, RS + R0
        return np.array([(ea - Rt * x[0]) / Lt, (eb - Rt * x[1]) / Lt])

    t1, x1 = rk4_segment(f_no, 0.0, t_sw, x0)
    ea, eb = src(t1)
    dia = (ea - (RS + R0) * x1[:, 0]) / (LS + L0)
    dib = (eb - (RS + R0) * x1[:, 1]) / (LS + L0)
    va = ea - RS * x1[:, 0] - LS * dia
    vb = eb - RS * x1[:, 1] - LS * dib
    pre = dict(t=t1, isa=x1[:, 0], isb=x1[:, 1], ila=x1[:, 0], ilb=x1[:, 1],
               va=va, vb=vb, ica=np.zeros_like(t1), icb=np.zeros_like(t1))

    def make_f(k):
        def f(t, x):
            isa, isb, ila, ilb, va, vb = x
            ea, eb = src(t)
            return np.array([
                (ea - RS * isa - va) / LS, (eb - RS * isb - vb) / LS,
                (va - k * R0 * ila) / (k * L0), (vb - k * R0 * ilb) / (k * L0),
                (isa - ila) / C, (isb - ilb) / C,
            ])
        return f

    vc = (va[-1], vb[-1]) if precharge else (0.0, 0.0)
    x = [x1[-1, 0], x1[-1, 1], x1[-1, 0], x1[-1, 1], vc[0], vc[1]]
    segs = [(t_sw, t_end, 1.0)] if t_load is None else [(t_sw, t_load, 1.0), (t_load, t_end, k_light)]
    parts = [pre]
    for a, b, k in segs:
        ts, xs = rk4_segment(make_f(k), a, b, x)
        x = xs[-1]
        parts.append(dict(t=ts[1:], isa=xs[1:, 0], isb=xs[1:, 1], ila=xs[1:, 2], ilb=xs[1:, 3],
                          va=xs[1:, 4], vb=xs[1:, 5], ica=xs[1:, 0] - xs[1:, 2], icb=xs[1:, 1] - xs[1:, 3]))
    return {q: np.concatenate([p[q] for p in parts]) for q in pre}


def window(r, t1, t2):
    """一个周期窗口内的有效值、功率、基波相位差。窗口长度须为整周期。"""
    m = (r["t"] >= t1 - 1e-12) & (r["t"] < t2 - 1e-12)
    t = r["t"][m]
    n = m.sum()

    def ph(a, b):
        z = r[a][m] + 1j * r[b][m]
        return np.sum(z * np.exp(-1j * W * t)) / n / np.sqrt(2)

    V, I = ph("va", "vb"), ph("isa", "isb")
    S = 3 * V * np.conj(I)
    vrms = np.sqrt(np.mean(r["va"][m] ** 2 + r["vb"][m] ** 2) / 2) * np.sqrt(3)
    irms = np.sqrt(np.mean(r["isa"][m] ** 2 + r["isb"][m] ** 2) / 2)
    p = np.mean(1.5 * (r["va"][m] * r["isa"][m] + r["vb"][m] * r["isb"][m]))
    il = np.sqrt(np.mean(r["ila"][m] ** 2 + r["ilb"][m] ** 2) / 2)
    ic = np.sqrt(np.mean(r["ica"][m] ** 2 + r["icb"][m] ** 2) / 2)
    return dict(VLL=vrms, I=irms, P=p, Q=S.imag, pf=p / (np.sqrt(3) * vrms * irms),
                ang=np.degrees(np.angle(V / I)), Il=il, Ic=ic)


def peak_mag(r, a, b, t0, ka="isa", kb="isb"):
    m = (r["t"] >= a - 1e-12) & (r["t"] < b - 1e-12)
    mag = np.sqrt(r[ka][m] ** 2 + r[kb][m] ** 2)
    j = int(np.argmax(mag))
    return mag[j], (r["t"][m][j] - t0) * 1e3


def line(k, v):
    return f"  {k:<40s} = {v:.6f}"


def cjk():
    for p in ("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
              "/usr/share/fonts/opentype/noto/NotoSerifCJK-Regular.ttc",
              "/usr/share/fonts/truetype/wqy/wqy-microhei.ttc"):
        if Path(p).is_file():
            font_manager.fontManager.addfont(p)
            plt.rcParams["font.family"] = ["DejaVu Sans", font_manager.FontProperties(fname=p).get_name()]
            plt.rcParams["axes.unicode_minus"] = False
            return
    for f in font_manager.fontManager.ttflist:
        if "CJK" in f.name:
            plt.rcParams["font.family"] = ["DejaVu Sans", f.name]
            plt.rcParams["axes.unicode_minus"] = False
            return


def main():
    out = {}
    print("Shunt capacitor reactive power compensation (Python)")
    print("[parameters]")
    Zl = complex(R0, W * L0)
    print(line("load_pf_R_over_Z", R0 / abs(Zl)))
    print(line("Ls_mH", LS * 1e3))
    print(line("Xl_ohm", W * L0))
    print(line("f_res_Ls_C_Hz", 1 / (2 * np.pi * np.sqrt(LS * C_BANK))))

    base = phasor(0)
    comp = phasor(C_BANK)
    print("[phasor steady state, full load]")
    for tag, d in (("nocomp", base), ("C450", comp)):
        for k in ("I", "VLL", "P", "Q", "pf", "ang", "Il", "Ic", "Ploss", "S", "QL", "QC"):
            print(line(f"{tag}_{k}", d[k]))
    print(line("Qc_450uF_at_380V_var", W * C_BANK * UN ** 2))
    print(line("source_current_drop_pct", (1 - comp["I"] / base["I"]) * 100))
    print(line("line_loss_drop_pct", (1 - comp["Ploss"] / base["Ploss"]) * 100))

    print("[textbook sizing Qc = P (tan phi1 - tan phi2), from pre-compensation P and bus voltage]")
    for tgt in (0.90, 0.95, 1.00):
        Qc = base["P"] * (np.tan(np.arccos(base["pf"])) - np.tan(np.arccos(tgt)))
        Cy = Qc / (W * base["VLL"] ** 2)
        d = phasor(Cy)
        print(line(f"target_{tgt:.2f}_Qc_var", Qc))
        print(line(f"target_{tgt:.2f}_Cstar_uF", Cy * 1e6))
        print(line(f"target_{tgt:.2f}_Cdelta_uF", Cy * 1e6 / 3))
        print(line(f"target_{tgt:.2f}_pf_check", d["pf"]))
        print(line(f"target_{tgt:.2f}_ang_check", d["ang"]))

    print("[C sweep, full load, phasor]")
    sweep = []
    for cu in range(0, 1301, 50):
        d = phasor(cu * 1e-6)
        sweep.append((cu, d))
        print(f"  C={cu:5d} uF  I={d['I']:.3f} A  V={d['VLL']:.3f} V  P={d['P']:.1f} W  "
              f"Q={d['Q']:.1f} var  pf={d['pf']:.4f}  phi={d['ang']:.3f} deg  Ploss={d['Ploss']:.1f} W")
    cs = np.linspace(0, 1200e-6, 12001)
    ii = np.array([phasor(c)["I"] for c in cs])
    j = int(np.argmin(ii))
    dm = phasor(cs[j])
    print(line("C_at_min_source_current_uF", cs[j] * 1e6))
    print(line("min_source_current_A", dm["I"]))
    print(line("pf_at_min_source_current", dm["pf"]))
    print(line("phi_at_min_source_current_deg", dm["ang"]))

    print("[load level, same pf, C = 450 uF kept in, phasor]")
    loads = []
    for k in (1.0, 1.5, 2.0, 3.0, 4.0):
        a, b = phasor(0, k), phasor(C_BANK, k)
        loads.append((k, a, b))
        print(f"  k={k:.1f}  noC: I={a['I']:.3f} A V={a['VLL']:.3f} V P={a['P']:.1f} W | "
              f"C450: I={b['I']:.3f} A V={b['VLL']:.3f} V P={b['P']:.1f} W Q={b['Q']:.1f} var "
              f"pf={b['pf']:.4f} phi={b['ang']:.3f} deg Il={b['Il']:.3f} A Ic={b['Ic']:.3f} A")

    print("[time domain RK4]")
    r = simulate()
    wins = (("before_0.02_0.06", 0.02, 0.06), ("comp_full_0.20_0.26", 0.20, 0.26), ("comp_half_0.38_0.44", 0.38, 0.44))
    td = {}
    for name, a, b in wins:
        d = window(r, a, b)
        td[name] = d
        for k in ("I", "VLL", "P", "Q", "pf", "ang", "Il", "Ic"):
            print(line(f"td_{name}_{k}", d[k]))
    pk, tpk = peak_mag(r, T_SW, T_SW + 0.04, T_SW)
    print(line("td_switch_peak_source_current_mag_A", pk))
    print(line("td_switch_peak_time_after_ms", tpk))
    pkc, tpkc = peak_mag(r, T_SW, T_SW + 0.04, T_SW, "ica", "icb")
    print(line("td_switch_peak_cap_current_mag_A", pkc))
    print(line("td_switch_peak_cap_time_after_ms", tpkc))
    m = (r["t"] >= T_SW) & (r["t"] < T_SW + 0.04)
    vm = np.sqrt(r["va"][m] ** 2 + r["vb"][m] ** 2)
    print(line("td_switch_peak_phase_voltage_V", vm.max()))
    print(line("steady_phase_voltage_peak_comp_V", comp["VLL"] * np.sqrt(2) / np.sqrt(3)))

    r2 = simulate(t_load=None, t_end=0.40)
    m = r2["t"] >= T_SW
    mag = np.sqrt(r2["isa"][m] ** 2 + r2["isb"][m] ** 2)
    dev = np.abs(mag - np.sqrt(2) * comp["I"])
    idx = np.where(dev > 0.01 * np.sqrt(2) * comp["I"])[0]
    print(line("td_switch_settle_1pct_ms", (r2["t"][m][idx[-1]] - T_SW) * 1e3))

    r3 = simulate(t_load=None, t_end=0.16, precharge=False)
    pk, tpk = peak_mag(r3, T_SW, T_SW + 0.02, T_SW)
    print(line("td_discharged_switch_peak_source_current_mag_A", pk))
    print(line("td_discharged_switch_peak_time_after_ms", tpk))
    m = (r3["t"] >= T_SW) & (r3["t"] < T_SW + 0.02)
    print(line("td_discharged_switch_peak_phase_voltage_V", np.abs(r3["va"][m]).max()))

    print("[check: time domain vs phasor, relative difference]")
    for name, ref in (("before_0.02_0.06", base), ("comp_full_0.20_0.26", comp), ("comp_half_0.38_0.44", phasor(C_BANK, K_LIGHT))):
        for k in ("I", "VLL", "P"):
            print(line(f"rel_{name}_{k}", abs(td[name][k] - ref[k]) / abs(ref[k])))
        print(line(f"abs_{name}_ang_deg", abs(td[name]["ang"] - ref["ang"])))

    plot(r, sweep, loads)


def plot(r, sweep, loads):
    cjk()
    fig, axs = plt.subplots(2, 3, figsize=(16, 8.6))
    tms = r["t"] * 1e3

    def wave(ax, a, b, title):
        m = (tms >= a) & (tms <= b)
        ax.plot(tms[m], r["va"][m], color="C0", label="母线 a 相电压 va")
        ax.set_ylabel("va (V)", color="C0")
        ax2 = ax.twinx()
        ax2.plot(tms[m], r["isa"][m], color="C3", label="电源 a 相电流 isa")
        ax2.plot(tms[m], r["ila"][m], color="C2", ls="--", lw=0.9, label="负载 a 相电流 ila")
        if np.any(np.abs(r["ica"][m]) > 0):
            ax2.plot(tms[m], r["ica"][m], color="C1", ls=":", lw=1.1, label="电容 a 相电流 ica")
        ax2.set_ylabel("电流 (A)")
        ax.set_xlabel("t (ms)")
        ax.set_title(title, fontsize=10)
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax.set_ylim(-330, 560)
        ax2.set_ylim(-110, 190)
        ax.legend(h1 + h2, l1 + l2, loc="upper center", fontsize=7, frameon=False, ncol=4)
        ax.grid(alpha=0.3)

    wave(axs[0, 0], 0, 60, "满载、未补偿：isa 滞后 va 约 44.9°，cosφ ≈ 0.709")
    wave(axs[0, 1], 200, 260, "满载、投入 450 μF 后：滞后约 17.7°，cosφ ≈ 0.952")
    wave(axs[0, 2], 380, 440, "半载、450 μF 未切：isa 超前 va 约 19.6°，过补偿")

    ax = axs[1, 0]
    m = (tms >= 30) & (tms <= 440)
    ax.plot(tms[m], np.sqrt(r["isa"][m] ** 2 + r["isb"][m] ** 2) / np.sqrt(2), color="C3", label="电源电流 |iαβ|/√2（等效有效值）")
    ax.axvline(T_SW * 1e3, color="k", lw=0.6, ls=":")
    ax.axvline(T_LOAD * 1e3, color="k", lw=0.6, ls=":")
    ax.set_xlabel("t (ms)")
    ax.set_ylabel("A")
    ax.set_title("全程：60 ms 投电容，260 ms 负载减半", fontsize=10)
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.3)

    ax = axs[1, 1]
    cu = np.array([s[0] for s in sweep])
    ax.plot(cu, [s[1]["I"] for s in sweep], "o-", ms=3, color="C3", label="电源电流 I (A)")
    ax.plot(cu, [s[1]["VLL"] / 10 for s in sweep], "s-", ms=3, color="C0", label="母线线电压 / 10 (V)")
    ax.set_xlabel("星形每相电容 C (μF)")
    ax.set_ylabel("I (A)，V/10 (V)")
    ax2 = ax.twinx()
    ax2.plot(cu, [s[1]["ang"] for s in sweep], "^-", ms=3, color="C2", label="φ = ∠va − ∠ia (°)")
    ax2.axhline(0, color="C2", lw=0.6)
    ax2.set_ylabel("φ (°)，< 0 为超前", color="C2")
    ax.axvline(450, color="k", lw=0.6, ls=":")
    ax.set_title("满载电容扫描：电流先降后升，φ 由正变负", fontsize=10)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7, frameon=False, loc="upper center")
    ax.grid(alpha=0.3)

    ax = axs[1, 2]
    ks = [x[0] for x in loads]
    xpos = np.arange(len(ks))
    ax.bar(xpos - 0.2, [x[1]["I"] for x in loads], 0.4, label="未补偿电源电流", color="C0")
    ax.bar(xpos + 0.2, [x[2]["I"] for x in loads], 0.4, label="450 μF 电源电流", color="C3")
    ax.set_xticks(xpos)
    ax.set_xticklabels([f"k={k:g}\n({1 / k:.0%})" for k in ks])
    ax.set_xlabel("负载阻抗倍数 k（括号内为相对满载的功率）")
    ax.set_ylabel("电源电流有效值 (A)")
    for i, x in enumerate(loads):
        ax.text(i + 0.2, x[2]["I"] + 0.8, f"{x[2]['ang']:.1f}°", ha="center", fontsize=7)
    ax.set_title("负载变轻、电容不切：轻载时电流反而变大（柱上为 φ）", fontsize=10)
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.3, axis="y")

    fig.suptitle("并联电容无功补偿：cosφ 提升与过补偿", fontsize=13)
    fig.tight_layout()
    out = Path(__file__).resolve().parent.parent / "img" / "reactive_compensation_curves.png"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=120)
    print(f"saved {out}")


if __name__ == "__main__":
    main()
