#!/usr/bin/env python3
"""单调谐 LC 滤波器抑制 5 次谐波（lc-harmonic-filter）

三相 380 V / 50 Hz 系统，按一相（星形等效）计算。
非线性负载用理想六脉波整流器的线电流谱近似：I_h = I1/h（h = 1, 5, 7, 11, 13），
作为谐波电流源接在公共连接点 PCC。PCC 上并联一组单调谐 R-L-C 滤波器（星形每相）。
两种方法互相对照：
  1) 各次谐波相量法（叠加）；
  2) 时域定步长 RK4（0.2 s 投入滤波器，看投入暂态与最后一个周期的 FFT）。
参数是课堂圆整值，不是某个现场的实测数据。只依赖 numpy、matplotlib。
"""
import math
import os

import numpy as np

# ---------------- 参数 ----------------
UN = 380.0
F = 50.0
W = 2 * math.pi * F
E = UN / math.sqrt(3)       # 电源相电压有效值
RS = 0.01                   # 系统（电源 + 线路）每相电阻
XS = 0.10                   # 系统每相电抗 @50 Hz
LS = XS / W
I1 = 100.0                  # 负载基波电流有效值
PHI1 = math.radians(30.0)   # 负载基波电流滞后电源电压 30°
HARM = (1, 5, 7, 11, 13)
SIGN = {1: 1, 5: -1, 7: 1, 11: -1, 13: 1}   # 六脉波电流傅里叶级数的符号
C_F = 400e-6                # 滤波电容，星形每相
HN = 4.8                    # 调谐次数
QF = 30.0                   # 品质因数 Q = X_n / R，X_n = sqrt(L/C)
T_SW = 0.2                  # 滤波器投入时刻（电容电压、电感电流为 0）
T_END = 0.8
NPER = 1000                 # 每个基波周期的 RK4 步数（20 μs）
DT = 1 / (F * NPER)


def filt_lr(hn=HN, q=QF, c=C_F):
    lf = 1 / ((hn * W) ** 2 * c)
    rf = hn * W * lf / q
    return lf, rf


def load_phasor(h):
    return SIGN[h] * I1 / h * np.exp(-1j * h * PHI1)


def zs(h):
    return RS + 1j * h * XS


def zf(h, lf, rf, c=C_F):
    return rf + 1j * (h * W * lf - 1 / (h * W * c))


def phasor(lf=None, rf=None, c=C_F, e5=0.0):
    """返回各次谐波的 Is、V、If 相量（相值，有效值）。lf=None 表示不接滤波器。
    e5 为电源背景 5 次谐波电压（占 E 的比例）。"""
    out = {}
    for h in HARM:
        il = load_phasor(h)
        eh = E if h == 1 else (e5 * E if h == 5 else 0.0)
        if lf is None:
            v = eh - zs(h) * il
            out[h] = dict(Is=il, V=v, If=0j, IL=il)
        else:
            z_f = zf(h, lf, rf, c)
            v = (eh - zs(h) * il) * z_f / (z_f + zs(h))
            i_f = v / z_f
            out[h] = dict(Is=il + i_f, V=v, If=i_f, IL=il)
    return out


def thd(d, key):
    a1 = abs(d[1][key])
    return math.sqrt(sum(abs(d[h][key]) ** 2 for h in HARM if h > 1)) / a1 * 100


def rms(d, key):
    return math.sqrt(sum(abs(d[h][key]) ** 2 for h in HARM))


def vc_rms(d, c=C_F):
    return math.sqrt(sum(abs(d[h]["If"] / (1j * h * W * c)) ** 2 for h in HARM))


def pf_disp(d):
    return math.cos(np.angle(d[1]["V"]) - np.angle(d[1]["Is"])), \
        math.cos(0 - np.angle(d[1]["Is"]))


# ---------------- 时域 ----------------
def i_load(t):
    s = 0.0
    ds = 0.0
    for h in HARM:
        a = math.sqrt(2) * SIGN[h] * I1 / h
        s += a * math.cos(h * (W * t - PHI1))
        ds += -a * h * W * math.sin(h * (W * t - PHI1))
    return s, ds


def e_src(t):
    return math.sqrt(2) * E * math.cos(W * t)


def deriv(t, x, lf, rf):
    i_f, vc = x
    il, dil = i_load(t)
    di_f = (e_src(t) - RS * (il + i_f) - LS * dil - rf * i_f - vc) / (LS + lf)
    return np.array([di_f, i_f / C_F])


def simulate(lf, rf):
    n = int(round(T_END / DT))
    t = np.arange(n + 1) * DT
    i_f = np.zeros(n + 1)
    vc = np.zeros(n + 1)
    nsw = int(round(T_SW / DT))
    x = np.zeros(2)
    for k in range(nsw, n):
        tk = t[k]
        k1 = deriv(tk, x, lf, rf)
        k2 = deriv(tk + DT / 2, x + DT / 2 * k1, lf, rf)
        k3 = deriv(tk + DT / 2, x + DT / 2 * k2, lf, rf)
        k4 = deriv(tk + DT, x + DT * k3, lf, rf)
        x = x + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        i_f[k + 1], vc[k + 1] = x
    il = np.empty(n + 1)
    dil = np.empty(n + 1)
    for k in range(n + 1):
        il[k], dil[k] = i_load(t[k])
    i_s = il + i_f
    di_f = np.zeros(n + 1)
    for k in range(nsw, n + 1):
        di_f[k] = deriv(t[k], np.array([i_f[k], vc[k]]), lf, rf)[0]
    e = math.sqrt(2) * E * np.cos(W * t)
    v = e - RS * i_s - LS * (dil + di_f)
    return dict(t=t, il=il, i_f=i_f, vc=vc, i_s=i_s, v=v)


def cycle_spectrum(sig, t0):
    k0 = int(round(t0 / DT))
    seg = sig[k0:k0 + NPER]
    X = np.fft.rfft(seg) / NPER * 2 / math.sqrt(2)    # 各次有效值
    return np.abs(X)


def kv(k, v):
    print(f"  {k:<44} = {v:.6f}" if isinstance(v, float) else f"  {k:<44} = {v}")


def main():
    lf, rf = filt_lr()
    xl1 = W * lf
    xc1 = 1 / (W * C_F)
    xn = math.sqrt(lf / C_F)
    hp = 1 / (W * math.sqrt((LS + lf) * C_F))
    print("Single-tuned LC harmonic filter (Python)")
    print("[parameters]")
    kv("E_phase_V", E)
    kv("Ls_mH", LS * 1e3)
    kv("Ssc_MVA", UN ** 2 / math.hypot(RS, XS) / 1e6)
    kv("Isc_over_IL", E / math.hypot(RS, XS) / I1)
    kv("Lf_mH", lf * 1e3)
    kv("Rf_ohm", rf)
    kv("XL1_ohm", xl1)
    kv("XC1_ohm", xc1)
    kv("Xn_sqrt_L_over_C_ohm", xn)
    kv("f_tuned_Hz", HN * F)
    kv("h_parallel_res", hp)
    kv("f_parallel_res_Hz", hp * F)
    kv("Qf1_at_380V_var", 3 * E ** 2 / (xc1 - xl1))
    kv("cap_fund_voltage_gain_h2_over_h2m1", HN ** 2 / (HN ** 2 - 1))

    d0 = phasor()
    d1 = phasor(lf, rf)
    print("[phasor, per harmonic: rms A / V]")
    print("   h     IL      Is_nofilt  Is_filt    If_filt    V_nofilt   V_filt   Is_filt/IL")
    rows = []
    for h in HARM:
        r = (h, abs(d0[h]["IL"]), abs(d0[h]["Is"]), abs(d1[h]["Is"]), abs(d1[h]["If"]),
             abs(d0[h]["V"]), abs(d1[h]["V"]), abs(d1[h]["Is"]) / abs(d1[h]["IL"]))
        rows.append(r)
        print("  %2d  %8.3f  %9.3f  %9.3f  %9.3f  %9.3f  %8.3f  %8.4f" % r)
    print("[phasor summary]")
    kv("THDi_source_nofilt_pct", thd(d0, "Is"))
    kv("THDi_source_filt_pct", thd(d1, "Is"))
    kv("THDv_pcc_nofilt_pct", thd(d0, "V"))
    kv("THDv_pcc_filt_pct", thd(d1, "V"))
    kv("Is1_nofilt_A", abs(d0[1]["Is"]))
    kv("Is1_filt_A", abs(d1[1]["Is"]))
    kv("Is_rms_nofilt_A", rms(d0, "Is"))
    kv("Is_rms_filt_A", rms(d1, "Is"))
    kv("V1_pcc_LL_nofilt_V", abs(d0[1]["V"]) * math.sqrt(3))
    kv("V1_pcc_LL_filt_V", abs(d1[1]["V"]) * math.sqrt(3))
    kv("disp_pf_at_pcc_nofilt", pf_disp(d0)[0])
    kv("disp_pf_at_pcc_filt", pf_disp(d1)[0])
    q1 = 3 * (d1[1]["V"] * np.conj(d1[1]["If"])).imag
    kv("filter_Q1_var", q1)
    kv("If_rms_A", rms(d1, "If"))
    kv("If1_A", abs(d1[1]["If"]))
    kv("If5_A", abs(d1[5]["If"]))
    kv("Vc_rms_V", vc_rms(d1))
    kv("Vc1_V", abs(d1[1]["If"] / (1j * W * C_F)))
    kv("filter_loss_W", 3 * rf * rms(d1, "If") ** 2)

    # 阻抗频率特性
    hh = np.linspace(1, 15, 14001)
    zsh = RS + 1j * hh * XS
    print("[impedance seen from PCC, |Zs || Zf| peak between h = 2 and 6 (parallel resonance)]")
    zp_tab = {}
    for q in (10.0, 30.0, 100.0):
        l_, r_ = filt_lr(HN, q)
        zfh = r_ + 1j * (hh * W * l_ - 1 / (hh * W * C_F))
        zp = zsh * zfh / (zsh + zfh)
        win = (hh >= 2) & (hh <= 6)          # 只在 2–6 次之间找并联谐振峰
        k = int(np.flatnonzero(win)[np.argmax(np.abs(zp[win]))])
        zp_tab[q] = (hh, np.abs(zfh), np.abs(zp))
        kv(f"Q{int(q)}_h_peak", float(hh[k]))
        kv(f"Q{int(q)}_Zpcc_peak_ohm", float(abs(zp[k])))
        kv(f"Q{int(q)}_peak_over_Zs", float(abs(zp[k]) / abs(zsh[k])))
        kv(f"Q{int(q)}_Zf_at_h5_ohm", float(abs(zf(5, l_, r_))))

    # 调谐点扫描（C 固定，改 L）
    print("[tuning sweep, C = 400 uF fixed, L changed; Is5 = 5th source current]")
    print("   hn     h_par   Is5(Q10)  Is5(Q30)  Is5(Q100)  THDi(Q30)%")
    tune_rows = []
    for hn in (4.5, 4.7, 4.8, 4.9, 5.0, 5.1, 5.2, 5.5):
        res = [hn]
        l_, _ = filt_lr(hn, 30)
        res.append(1 / (W * math.sqrt((LS + l_) * C_F)))
        for q in (10, 30, 100):
            l_, r_ = filt_lr(hn, q)
            res.append(abs(phasor(l_, r_)[5]["Is"]))
        l_, r_ = filt_lr(hn, 30)
        res.append(thd(phasor(l_, r_), "Is"))
        tune_rows.append(res)
        print("  %4.2f  %7.4f  %8.3f  %8.3f  %8.3f  %9.3f" % tuple(res))
    hns = np.linspace(4.3, 5.7, 1401)
    tune_curve = {}
    for q in (10, 30, 100):
        tune_curve[q] = np.array([abs(phasor(*filt_lr(x, q))[5]["Is"]) for x in hns])
        k = int(np.argmin(tune_curve[q]))
        kv(f"Q{q}_best_hn", float(hns[k]))
        kv(f"Q{q}_best_Is5_A", float(tune_curve[q][k]))

    # 品质因数扫描
    print("[Q sweep at hn = 4.8 and 5.0]")
    print("   Q    Is5@4.8   THDi@4.8%  loss@4.8W   Is5@5.0   THDi@5.0%  loss@5.0W")
    q_rows = []
    for q in (10, 20, 30, 50, 100):
        row = [q]
        for hn in (4.8, 5.0):
            l_, r_ = filt_lr(hn, q)
            d = phasor(l_, r_)
            row += [abs(d[5]["Is"]), thd(d, "Is"), 3 * r_ * rms(d, "If") ** 2]
        q_rows.append(row)
        print("  %3d  %8.3f  %9.3f  %9.2f  %8.3f  %9.3f  %9.2f" % tuple(row))

    # 电容偏差（L 固定在 4.8 次设计值）
    print("[capacitance drift, L and R fixed at design value (Q = 30): design hn = 4.8 | design hn = 5.0]")
    print("   dC%    hn_actual  Is5      THDi%   |  hn_actual  Is5      THDi%")
    l50, r50 = filt_lr(5.0, QF)
    drift_rows = []
    for dc in (-10, -5, 0, 5, 10):
        c = C_F * (1 + dc / 100)
        d = phasor(lf, rf, c)
        d50 = phasor(l50, r50, c)
        drift_rows.append((dc, 1 / (W * math.sqrt(lf * c)), abs(d[5]["Is"]), thd(d, "Is"),
                           1 / (W * math.sqrt(l50 * c)), abs(d50[5]["Is"]), thd(d50, "Is")))
        print("  %+4d  %9.4f  %7.3f  %7.3f   |  %9.4f  %7.3f  %7.3f" % drift_rows[-1])

    # 电源背景 5 次谐波
    print("[background 5th harmonic in source voltage (in phase with E), filter hn = 4.8, Q = 30]")
    print("   E5%    If5      If_rms   Vc_rms   Is5")
    bg_rows = []
    for e5 in (0.0, 0.01, 0.02, 0.03):
        d = phasor(lf, rf, e5=e5)
        bg_rows.append((e5 * 100, abs(d[5]["If"]), rms(d, "If"), vc_rms(d), abs(d[5]["Is"])))
        print("  %4.1f  %7.3f  %8.3f  %7.3f  %7.3f" % bg_rows[-1])

    # 时域
    sim = simulate(lf, rf)
    sp_s0 = cycle_spectrum(sim["i_s"], T_SW - 1 / F)
    sp_s1 = cycle_spectrum(sim["i_s"], T_END - 1 / F)
    sp_v0 = cycle_spectrum(sim["v"], T_SW - 1 / F)
    sp_v1 = cycle_spectrum(sim["v"], T_END - 1 / F)
    errs = []
    for h in HARM:
        for sp, ref in ((sp_s0, abs(d0[h]["Is"])), (sp_s1, abs(d1[h]["Is"])),
                        (sp_v0, abs(d0[h]["V"])), (sp_v1, abs(d1[h]["V"]))):
            errs.append(abs(sp[h] - ref) / ref)

    def thd_sp(sp):
        return math.sqrt(sum(sp[h] ** 2 for h in range(2, 40))) / sp[1] * 100

    m_after = sim["t"] >= T_SW
    m_last = sim["t"] >= T_END - 1 / F - 1e-12
    print("[time domain RK4, dt = 20 us, filter switched in at 0.2 s with zero initial state]")
    kv("td_THDi_nofilt_pct", thd_sp(sp_s0))
    kv("td_THDi_filt_pct", thd_sp(sp_s1))
    kv("td_THDv_nofilt_pct", thd_sp(sp_v0))
    kv("td_THDv_filt_pct", thd_sp(sp_v1))
    kv("td_Is5_filt_A", float(sp_s1[5]))
    kv("td_vs_phasor_max_rel_err", max(errs))
    kv("td_peak_is_nofilt_A", float(np.max(np.abs(sim["i_s"][sim["t"] < T_SW]))))
    kv("td_peak_is_filt_steady_A", float(np.max(np.abs(sim["i_s"][m_last]))))
    kv("td_switch_peak_if_A", float(np.max(np.abs(sim["i_f"][m_after]))))
    kv("td_switch_peak_vc_V", float(np.max(np.abs(sim["vc"][m_after]))))
    kv("td_steady_peak_vc_V", float(np.max(np.abs(sim["vc"][m_last]))))
    kv("td_switch_peak_is_A", float(np.max(np.abs(sim["i_s"][m_after]))))
    kv("td_peak_v_nofilt_V", float(np.max(np.abs(sim["v"][sim["t"] < T_SW]))))

    plot(sim, d0, d1, zp_tab, hns, tune_curve, sp_s0, sp_s1)


def plot(sim, d0, d1, zp_tab, hns, tune_curve, sp_s0, sp_s1):
    import matplotlib
    if not os.environ.get("DISPLAY"):
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t = sim["t"]
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    k0 = int(round((T_SW - 1 / F) / DT))
    k1 = int(round((T_END - 1 / F) / DT))
    tc = np.arange(NPER) * DT * 1000
    ax[0, 0].plot(tc, sim["i_s"][k0:k0 + NPER], "C3", lw=1.2, label="i_s, no filter (= i_L)")
    ax[0, 0].plot(tc, sim["i_s"][k1:k1 + NPER], "C0", lw=1.2, label="i_s, with filter")
    ax[0, 0].plot(tc, sim["i_f"][k1:k1 + NPER], "C2--", lw=0.9, label="i_f (filter)")
    ax[0, 0].set_title("source current over one cycle (phase a)")
    ax[0, 0].set_xlabel("t within cycle / ms"); ax[0, 0].set_ylabel("A"); ax[0, 0].legend(fontsize=8)

    ax[0, 1].plot(tc, sim["v"][k0:k0 + NPER], "C3", lw=1.0, label="v_pcc, no filter")
    ax[0, 1].plot(tc, sim["v"][k1:k1 + NPER], "C0", lw=1.0, label="v_pcc, with filter")
    ax[0, 1].set_title("PCC phase voltage over one cycle")
    ax[0, 1].set_xlabel("t within cycle / ms"); ax[0, 1].set_ylabel("V"); ax[0, 1].legend(fontsize=8)

    hs = np.array(HARM[1:])
    w = 0.35
    ax[0, 2].bar(hs - w / 2, [sp_s0[h] for h in hs], w, color="C3", label="no filter")
    ax[0, 2].bar(hs + w / 2, [sp_s1[h] for h in hs], w, color="C0", label="hn = 4.8, Q = 30")
    ax[0, 2].set_xticks(hs)
    ax[0, 2].set_title("source current harmonics (FFT of last cycle)")
    ax[0, 2].set_xlabel("harmonic order h"); ax[0, 2].set_ylabel("A rms"); ax[0, 2].legend(fontsize=8)

    for q, c in ((10.0, "C1"), (30.0, "C0"), (100.0, "C4")):
        hh, zf_, zp_ = zp_tab[q]
        ax[1, 0].semilogy(hh, zf_, c, lw=1, label=f"|Z_f|, Q = {int(q)}")
        ax[1, 0].semilogy(hh, zp_, c + "--", lw=1, label=f"|Z_s∥Z_f|, Q = {int(q)}")
    ax[1, 0].semilogy(hh, np.abs(RS + 1j * hh * XS), "k:", lw=1, label="|Z_s|")
    ax[1, 0].set_title("impedance vs harmonic order")
    ax[1, 0].set_xlabel("h"); ax[1, 0].set_ylabel("Ω"); ax[1, 0].legend(fontsize=7)

    for q, c in ((10, "C1"), (30, "C0"), (100, "C4")):
        ax[1, 1].plot(hns, tune_curve[q], c, lw=1.2, label=f"Q = {q}")
    ax[1, 1].axhline(I1 / 5, color="C3", ls=":", lw=1, label="no filter 20 A")
    ax[1, 1].axvline(HN, color="k", ls="--", lw=0.6)
    ax[1, 1].set_ylim(0, 30)
    ax[1, 1].set_title("5th source current vs tuning order (C fixed)")
    ax[1, 1].set_xlabel("tuning order hn"); ax[1, 1].set_ylabel("A rms"); ax[1, 1].legend(fontsize=8)

    m = (t >= 0.15) & (t <= 0.40)
    ax[1, 2].plot(t[m], sim["i_s"][m], "C0", lw=0.6, label="i_s")
    ax[1, 2].plot(t[m], sim["i_f"][m], "C2", lw=0.6, label="i_f")
    ax[1, 2].axvline(T_SW, color="k", ls=":", lw=0.6)
    ax[1, 2].set_title("filter switch-in at 0.2 s (zero initial state)")
    ax[1, 2].set_xlabel("t / s"); ax[1, 2].set_ylabel("A"); ax[1, 2].legend(fontsize=8)

    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.tight_layout()
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "..", "img", "lc_harmonic_filter_curves.png")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=110)
    print(f"figure saved: {os.path.normpath(out)}")


if __name__ == "__main__":
    main()
