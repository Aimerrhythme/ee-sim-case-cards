#!/usr/bin/env python3
"""异步电机直接启动（induction-motor-dol-start）

电机参数与 motor-vf 相同：4 极 Y 接 380 V / 50 Hz 笼型示例电机（约 2.2 kW 档，课堂圆整参数）。
静止 αβ 坐标五阶模型（幅值不变 Clarke），定步长 RK4。
只依赖 numpy、matplotlib。
"""
import math
import os

import numpy as np

# ---------------- 参数 ----------------
NP = 2            # 极对数（4 极）
F = 50.0          # Hz
W = 2 * math.pi * F
VLL = 380.0
VPH = VLL / math.sqrt(3)
RS, RR = 2.2, 1.8
LLS, LLR, LM = 0.012, 0.012, 0.24
LSS, LRR = LLS + LM, LLR + LM
SIGMA = 1 - LM * LM / (LSS * LRR)
TAU_R = LRR / RR
J0 = 0.04
TL_N = 15.0       # 额定负载转矩（与 motor-vf 50 Hz 负载相同）
K_RED = 1 / math.sqrt(3)   # 降压启动：绕组电压 1/√3（Y-Δ 启动时每相绕组电压）
H = 5e-5          # RK4 步长 50 μs
N_SYNC = 60 * F / NP
W_SYNC_M = W / NP


# ---------------- 稳态 T 型等效电路 ----------------
def t_circuit(s, k=1.0):
    zs = complex(RS, W * LLS)
    zm = complex(0, W * LM)
    zr = complex(RR / s, W * LLR)
    zin = zs + zm * zr / (zm + zr)
    i_s = k * VPH / zin
    i_r = i_s * zm / (zm + zr)
    te = 3 * abs(i_r) ** 2 * RR / s / W_SYNC_M
    return i_s, te


def bisect(fun, a, b, n=200):
    fa = fun(a)
    for _ in range(n):
        m = 0.5 * (a + b)
        fm = fun(m)
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    return 0.5 * (a + b)


S_N = bisect(lambda s: t_circuit(s)[1] - TL_N, 1e-5, 0.2)
IS_N, _ = t_circuit(S_N)
I_N = abs(IS_N)
N_N = N_SYNC * (1 - S_N)
W_N = W_SYNC_M * (1 - S_N)
IS_ST, T_ST = t_circuit(1.0)
I_ST = abs(IS_ST)
I_0 = abs(t_circuit(1e-9)[0])
S_GRID = np.linspace(1e-4, 1.0, 20000)
T_GRID = np.array([t_circuit(s)[1] for s in S_GRID])
IMAX = int(np.argmax(T_GRID))
S_M, T_MAX = S_GRID[IMAX], T_GRID[IMAX]
# 解析 s_m（忽略... 不忽略 Rs，用戴维南等效）
ZTH = complex(RS, W * LLS) * complex(0, W * LM) / complex(RS, W * (LLS + LM))
VTH = abs(VPH * complex(0, W * LM) / complex(RS, W * (LLS + LM)))
S_M_TH = RR / abs(complex(ZTH.real, ZTH.imag + W * LLR))
T_MAX_TH = 3 * VTH ** 2 / (2 * W_SYNC_M * (ZTH.real + abs(complex(ZTH.real, ZTH.imag + W * LLR))))


# ---------------- 动态模型 ----------------
def load_const(tl0):
    return lambda wm: tl0


def load_fan(tl_rated):
    return lambda wm: tl_rated * (wm / W_N) ** 2


def simulate(t_end, load, k_of_t=lambda t: 1.0, theta0=0.0, J=J0, store=True):
    """返回 dict：t, ia, ib, ic, te, n（r/min）。负载为被动转矩：转子静止且 Te 不足时不倒转。"""
    n = int(round(t_end / H))
    x = [0.0, 0.0, 0.0, 0.0, 0.0]  # isα, isβ, ψrα, ψrβ, ωm

    def deriv(t, x):
        isa, isb, pra, prb, wm = x
        k = k_of_t(t)
        va = k * math.sqrt(2) * VPH * math.cos(W * t + theta0)
        vb = k * math.sqrt(2) * VPH * math.sin(W * t + theta0)
        wr = NP * wm
        dpra = -pra / TAU_R - wr * prb + LM / TAU_R * isa
        dprb = -prb / TAU_R + wr * pra + LM / TAU_R * isb
        disa = (va - RS * isa - LM / LRR * dpra) / (SIGMA * LSS)
        disb = (vb - RS * isb - LM / LRR * dprb) / (SIGMA * LSS)
        te = 1.5 * NP * LM / LRR * (pra * isb - prb * isa)
        tl = load(wm)
        if wm <= 0.0 and te <= tl:
            dwm = 0.0
        else:
            dwm = (te - tl) / J
        return [disa, disb, dpra, dprb, dwm], te

    if store:
        T = np.zeros(n + 1); IA = np.zeros(n + 1); IB = np.zeros(n + 1)
        TE = np.zeros(n + 1); WM = np.zeros(n + 1)
    t = 0.0
    for i in range(n + 1):
        d1, te = deriv(t, x)
        if store:
            T[i] = t; IA[i] = x[0]; IB[i] = x[1]; TE[i] = te; WM[i] = x[4]
        if i == n:
            break
        x2 = [x[j] + 0.5 * H * d1[j] for j in range(5)]
        d2, _ = deriv(t + 0.5 * H, x2)
        x3 = [x[j] + 0.5 * H * d2[j] for j in range(5)]
        d3, _ = deriv(t + 0.5 * H, x3)
        x4 = [x[j] + H * d3[j] for j in range(5)]
        d4, _ = deriv(t + H, x4)
        x = [x[j] + H / 6 * (d1[j] + 2 * d2[j] + 2 * d3[j] + d4[j]) for j in range(5)]
        if x[4] < 0.0:
            x[4] = 0.0
        t += H
    if not store:
        return x
    ia = IA
    ib_ = -0.5 * IA + math.sqrt(3) / 2 * IB
    ic = -0.5 * IA - math.sqrt(3) / 2 * IB
    return dict(t=T, ia=ia, ib=ib_, ic=ic, te=TE, n=WM * 60 / (2 * math.pi), ialpha=IA, ibeta=IB)


def cyc_rms(sig, t, t_from):
    """t_from 起一个工频周期的有效值"""
    m = (t >= t_from) & (t < t_from + 1 / F - 1e-12)
    return float(np.sqrt(np.mean(sig[m] ** 2)))


def peak_phase(r, t_to=None):
    m = slice(None) if t_to is None else (r["t"] <= t_to)
    return float(max(np.max(np.abs(r["ia"][m])), np.max(np.abs(r["ib"][m])), np.max(np.abs(r["ic"][m]))))


def t_reach(r, frac, n_final):
    """转速首次达到 frac·n_final 的时间（ms）"""
    idx = np.nonzero(r["n"] >= frac * n_final)[0]
    return float(r["t"][idx[0]] * 1000) if idx.size else float("nan")


def t_settle_current(r, i_final, band=0.05):
    """|is| 空间矢量幅值最后一次离开 i_final·√2·(1±band) 的时间（ms）"""
    mag = np.hypot(r["ialpha"], r["ibeta"])
    ref = math.sqrt(2) * i_final
    out = np.nonzero(np.abs(mag - ref) > band * ref)[0]
    return float(r["t"][out[-1]] * 1000) if out.size else 0.0


def kv(k, v):
    print(f"  {k:<44} = {v:.6f}" if isinstance(v, float) else f"  {k:<44} = {v}")


def main():
    print("Induction motor direct-on-line start (Python)")
    print("[parameters]")
    kv("V_phase_rms", VPH)
    kv("sigma", SIGMA)
    kv("tau_r_s", TAU_R)
    kv("n_sync_rpm", N_SYNC)
    print("[steady state, T-equivalent circuit]")
    kv("rated_slip_at_15Nm", S_N)
    kv("rated_speed_rpm", N_N)
    kv("rated_current_A", I_N)
    kv("rated_pf", math.cos(math.atan2(IS_N.imag, IS_N.real)))
    kv("rated_shaft_power_W", TL_N * W_N)
    kv("no_load_current_A", I_0)
    kv("locked_rotor_current_A", I_ST)
    kv("locked_rotor_pf", math.cos(math.atan2(IS_ST.imag, IS_ST.real)))
    kv("Ist_over_IN", I_ST / I_N)
    kv("locked_rotor_torque_Nm", T_ST)
    kv("Tst_over_TN", T_ST / TL_N)
    kv("breakdown_torque_Nm", float(T_MAX))
    kv("breakdown_slip", float(S_M))
    kv("breakdown_speed_rpm", float(N_SYNC * (1 - S_M)))
    kv("Tmax_over_TN", float(T_MAX / TL_N))
    kv("thevenin_s_m", S_M_TH)
    kv("thevenin_Tmax_Nm", T_MAX_TH)
    kv("reduced_V_locked_current_A", abs(t_circuit(1.0, K_RED)[0]))
    kv("reduced_V_locked_torque_Nm", t_circuit(1.0, K_RED)[1])
    kv("reduced_V_breakdown_torque_Nm", float(T_MAX * K_RED ** 2))

    print("[time domain RK4, h = 50 us, closing angle theta0 = 0 (a-phase voltage at positive peak)]")
    res = {}
    res["S1"] = simulate(0.8, load_const(0.0))
    res["S2"] = simulate(1.0, load_const(TL_N))
    res["S3"] = simulate(1.0, load_fan(TL_N))
    res["S4"] = simulate(1.0, load_const(TL_N), k_of_t=lambda t: K_RED)
    T_SW = 1.2
    res["S5"] = simulate(1.6, load_fan(TL_N), k_of_t=lambda t: K_RED if t < T_SW else 1.0)
    labels = {
        "S1": "no load, full voltage",
        "S2": "constant 15 Nm, full voltage",
        "S3": "fan load 15 Nm at rated speed, full voltage",
        "S4": "constant 15 Nm, 1/sqrt3 voltage",
        "S5": "fan load, 1/sqrt3 voltage, full voltage at 1.2 s",
    }
    finals = {"S1": N_SYNC, "S2": N_N, "S3": N_N}
    for key in ["S1", "S2", "S3"]:
        r = res[key]
        print(f"  -- {key}: {labels[key]}")
        kv(f"{key}_peak_phase_current_A", peak_phase(r))
        kv(f"{key}_peak_over_sqrt2_Ist", peak_phase(r) / (math.sqrt(2) * I_ST))
        kv(f"{key}_peak_over_sqrt2_IN", peak_phase(r) / (math.sqrt(2) * I_N))
        kv(f"{key}_ia_rms_cycle_60_80ms", cyc_rms(r["ia"], r["t"], 0.06))
        kv(f"{key}_Te_max_Nm", float(np.max(r["te"])))
        kv(f"{key}_Te_min_Nm", float(np.min(r["te"])))
        kv(f"{key}_t_to_95pct_final_speed_ms", t_reach(r, 0.95, finals[key]))
        kv(f"{key}_t_current_within_5pct_ms", t_settle_current(r, I_N if key != "S1" else I_0))
        kv(f"{key}_final_speed_rpm", float(r["n"][-1]))
        kv(f"{key}_final_ia_rms_A", cyc_rms(r["ia"], r["t"], r["t"][-1] - 1 / F))
    r = res["S4"]
    print(f"  -- S4: {labels['S4']}")
    kv("S4_peak_phase_current_A", peak_phase(r))
    kv("S4_max_speed_rpm", float(np.max(r["n"])))
    kv("S4_final_ia_rms_A", cyc_rms(r["ia"], r["t"], r["t"][-1] - 1 / F))
    kv("S4_ia_rms_over_IN", cyc_rms(r["ia"], r["t"], r["t"][-1] - 1 / F) / I_N)
    r = res["S5"]
    print(f"  -- S5: {labels['S5']}")
    pre = r["t"] < T_SW
    kv("S5_peak_phase_current_before_switch_A", peak_phase(r, T_SW - H / 2))
    kv("S5_ia_rms_cycle_60_80ms", cyc_rms(r["ia"], r["t"], 0.06))
    kv("S5_speed_at_switch_rpm", float(r["n"][pre][-1]))
    kv("S5_ia_rms_before_switch_A", cyc_rms(r["ia"], r["t"], T_SW - 1 / F))
    post = r["t"] >= T_SW
    pk_post = float(max(np.max(np.abs(r["ia"][post])), np.max(np.abs(r["ib"][post])), np.max(np.abs(r["ic"][post]))))
    kv("S5_peak_phase_current_after_switch_A", pk_post)
    kv("S5_peak_after_over_S3_peak", pk_post / peak_phase(res["S3"]))
    kv("S5_Te_max_after_switch_Nm", float(np.max(r["te"][post])))
    kv("S5_final_speed_rpm", float(r["n"][-1]))
    kv("S5_final_ia_rms_A", cyc_rms(r["ia"], r["t"], r["t"][-1] - 1 / F))

    print("[closing-angle sweep, S1 no load, first 60 ms]")
    sweep = []
    for deg in range(0, 61, 10):
        rr = simulate(0.06, load_const(0.0), theta0=math.radians(deg))
        sweep.append((deg, peak_phase(rr), float(np.max(np.abs(rr["ia"])))))
        print(f"  theta0 = {deg:3d} deg   max |i| any phase = {sweep[-1][1]:.3f} A   max |ia| = {sweep[-1][2]:.3f} A")

    print("[inertia sweep, S2 constant 15 Nm, full voltage]")
    for J in (0.02, 0.04, 0.08, 0.16):
        rr = simulate(2.5, load_const(TL_N), J=J)
        tt = t_reach(rr, 0.95, N_N)
        print(f"  J = {J:.2f} kg m2   t(95% n_N) = {tt:8.2f} ms   t(|is| within 5%) = {t_settle_current(rr, I_N):8.2f} ms")
    # 准静态估算：t = J ∫ dω / (Te(ω) − TL)
    ws = np.linspace(0.0, 0.95 * W_N, 4000)
    acc = np.array([t_circuit(max(1 - w / W_SYNC_M, 1e-6))[1] - TL_N for w in ws])
    inv = 1 / acc
    t_qs = float(J0 * np.sum(0.5 * (inv[1:] + inv[:-1]) * np.diff(ws))) * 1000
    print("[quasi-static estimate t = J * integral dw / (Te_static - TL), J = 0.04]")
    kv("quasi_static_t95_ms", t_qs)

    plot(res, T_SW, sweep)


def plot(res, t_sw, sweep):
    import matplotlib
    if not os.environ.get("DISPLAY"):
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    r = res["S2"]
    m = r["t"] <= 0.3
    for key, c in (("ia", "C0"), ("ib", "C1"), ("ic", "C2")):
        ax[0, 0].plot(r["t"][m] * 1000, r[key][m], c, lw=0.8, label=key)
    for y in (math.sqrt(2) * I_ST, -math.sqrt(2) * I_ST):
        ax[0, 0].axhline(y, color="k", ls="--", lw=0.6)
    ax[0, 0].set_title("S2 phase currents (dashed: ±√2·I_st)")
    ax[0, 0].set_xlabel("t / ms"); ax[0, 0].set_ylabel("A"); ax[0, 0].legend(loc="upper right")

    for key, lab in (("S1", "S1 no load"), ("S2", "S2 const 15 N·m"), ("S3", "S3 fan"),
                     ("S4", "S4 1/√3 V, const"), ("S5", "S5 1/√3 V fan → full")):
        ax[0, 1].plot(res[key]["t"], res[key]["n"], lw=1, label=lab)
    ax[0, 1].axhline(N_SYNC, color="k", ls=":", lw=0.6)
    ax[0, 1].set_title("speed"); ax[0, 1].set_xlabel("t / s"); ax[0, 1].set_ylabel("r/min")
    ax[0, 1].legend(fontsize=8)

    ax[0, 2].plot(r["t"], r["te"], lw=0.7)
    ax[0, 2].axhline(TL_N, color="r", ls="--", lw=0.8, label="T_L = 15")
    ax[0, 2].set_title("S2 electromagnetic torque"); ax[0, 2].set_xlabel("t / s"); ax[0, 2].set_ylabel("N·m")
    ax[0, 2].legend()

    nn = N_SYNC * (1 - S_GRID)
    ax[1, 0].plot(r["n"], r["te"], lw=0.5, color="C0", label="S2 dynamic")
    ax[1, 0].plot(nn, T_GRID, "k", lw=1.5, label="static T–n")
    ax[1, 0].axhline(TL_N, color="r", ls="--", lw=0.8)
    ax[1, 0].set_title("dynamic vs static torque–speed"); ax[1, 0].set_xlabel("r/min"); ax[1, 0].set_ylabel("N·m")
    ax[1, 0].legend(fontsize=8)

    ax[1, 1].plot(nn, T_GRID, "k", lw=1.5, label="U = 1.0 pu")
    ax[1, 1].plot(nn, T_GRID * K_RED ** 2, "C1", lw=1.5, label="U = 1/√3 pu")
    ax[1, 1].axhline(TL_N, color="r", ls="--", lw=1, label="constant 15 N·m")
    ax[1, 1].plot(nn, TL_N * (nn / N_N) ** 2, "g--", lw=1, label="fan 15·(n/n_N)²")
    ax[1, 1].set_ylim(0, 50); ax[1, 1].set_title("static torque–speed and load lines")
    ax[1, 1].set_xlabel("r/min"); ax[1, 1].set_ylabel("N·m"); ax[1, 1].legend(fontsize=8)

    r5 = res["S5"]
    mag = np.hypot(r5["ialpha"], r5["ibeta"]) / math.sqrt(2)
    mag3 = np.hypot(res["S3"]["ialpha"], res["S3"]["ibeta"]) / math.sqrt(2)
    ax[1, 2].plot(res["S3"]["t"], mag3, lw=0.8, label="S3 full-voltage DOL")
    ax[1, 2].plot(r5["t"], mag, lw=0.8, label="S5 reduced then full")
    ax[1, 2].axvline(t_sw, color="k", ls=":", lw=0.6)
    ax[1, 2].set_title("current envelope |i_s|/√2 (fan load)")
    ax[1, 2].set_xlabel("t / s"); ax[1, 2].set_ylabel("A"); ax[1, 2].legend(fontsize=8)

    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.tight_layout()
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "..", "img", "induction_motor_dol_start_curves.png")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=110)
    print(f"figure saved: {os.path.normpath(out)}")


if __name__ == "__main__":
    main()
