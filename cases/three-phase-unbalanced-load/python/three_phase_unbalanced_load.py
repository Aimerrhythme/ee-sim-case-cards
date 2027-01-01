#!/usr/bin/env python3
"""三相不对称负载的星形连接：中性线通断与中性点偏移（教学演示）。

对称三相电源 380 V / 220 V、50 Hz，星形负载：
    A 相纯电阻 R_A = 22 Ω
    B 相纯电阻 R_B = 44 Ω
    C 相电阻加电感 R_C = 22 Ω、L_C 使 X_C = 22 Ω
中性线阻抗取电阻 R_N，可调；R_N = 0 为理想中性线，断开时导纳为 0。

节点电压法（电源中性点 N 为参考）：
    U_N'N = (E_A Y_A + E_B Y_B + E_C Y_C) / (Y_A + Y_B + Y_C + Y_N)
    U_A'N' = E_A − U_N'N，电流 I_A = U_A'N' / Z_A，I_N = U_N'N / Z_N

时域：C 相电感电流为状态，定步长 RK4；负载中性点电压由节点方程代数求出。
相量有效值约定：e_a = √2 E cos(ωt)，E_A 辐角 0°，正序 A-B-C。
参数是课堂圆整值，不是某个现场的实测数据。

用法（仓库根目录）::

    python cases/three-phase-unbalanced-load/python/three_phase_unbalanced_load.py
    pytest cases/three-phase-unbalanced-load/python/test_three_phase_unbalanced_load.py
"""

from __future__ import annotations

import math
import os
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np

UN = 380.0
F = 50.0
W = 2.0 * math.pi * F
E = UN / math.sqrt(3.0)
RA = 22.0
RB = 44.0
RC = 22.0
XC = 22.0
LC = XC / W
RN_FINITE = 5.0
NPER = 1000
DT = 1.0 / (F * NPER)
T_END = 0.12
A120 = 2.0 * math.pi / 3.0

EA = E + 0.0j
EB = E * np.exp(-1j * A120)
EC = E * np.exp(1j * A120)
ZA = RA + 0.0j
ZB = RB + 0.0j
ZC = RC + 1j * XC


def source_abc(t):
    """瞬时相电压，A 相为 cos。"""
    ua = math.sqrt(2.0) * E * np.cos(W * t)
    ub = math.sqrt(2.0) * E * np.cos(W * t - A120)
    uc = math.sqrt(2.0) * E * np.cos(W * t + A120)
    return ua, ub, uc


def solve_phasor(
    za=ZA,
    zb=ZB,
    zc=ZC,
    zn=0.0,
    *,
    n_open=False,
    a_open=False,
    a_short=False,
    ea=EA,
    eb=EB,
    ec=EC,
):
    """节点电压法。返回相量字典，电压、电流均为有效值。"""
    if a_short:
        unn = ea
        ua = 0.0j
        ub = eb - unn
        uc = ec - unn
        ib = ub / zb
        ic = uc / zc
        if n_open:
            inn = 0.0j
            ia = -(ib + ic)
        elif zn == 0:
            raise ValueError("理想中性线且 A 相短路时电流不受本模型约束")
        else:
            inn = unn / zn
            ia = inn - ib - ic
        return _pack(unn, ua, ub, uc, ia, ib, ic, inn)

    ya = 0.0j if a_open else 1.0 / za
    yb = 1.0 / zb
    yc = 1.0 / zc
    if n_open:
        yn = 0.0j
    elif zn == 0:
        unn = 0.0j
        ua, ub, uc = ea, eb, ec
        ia = 0.0j if a_open else ua / za
        ib = ub / zb
        ic = uc / zc
        inn = ia + ib + ic
        return _pack(unn, ua, ub, uc, ia, ib, ic, inn)
    else:
        yn = 1.0 / zn

    ysum = ya + yb + yc + yn
    if ysum == 0:
        raise ValueError("三相与中性线全部断开，节点电压无定义")
    unn = (ea * ya + eb * yb + ec * yc) / ysum
    ua = ea - unn
    ub = eb - unn
    uc = ec - unn
    ia = 0.0j if a_open else ua / za
    ib = ub / zb
    ic = uc / zc
    inn = 0.0j if n_open else (ia + ib + ic if zn == 0 else unn / zn)
    return _pack(unn, ua, ub, uc, ia, ib, ic, inn)


def _pack(unn, ua, ub, uc, ia, ib, ic, inn):
    def mag_ang(z):
        ang = 0.0 if abs(z) < 1e-14 else math.degrees(np.angle(z))
        return abs(z), ang

    ua_m, ua_a = mag_ang(ua)
    ub_m, ub_a = mag_ang(ub)
    uc_m, uc_a = mag_ang(uc)
    unn_m, unn_a = mag_ang(unn)
    ia_m, ia_a = mag_ang(ia)
    ib_m, ib_a = mag_ang(ib)
    ic_m, ic_a = mag_ang(ic)
    in_m, in_a = mag_ang(inn)
    return {
        "UNN": unn,
        "UA": ua,
        "UB": ub,
        "UC": uc,
        "IA": ia,
        "IB": ib,
        "IC": ic,
        "IN": inn,
        "UNN_mag": unn_m,
        "UNN_ang": unn_a,
        "UA_mag": ua_m,
        "UA_ang": ua_a,
        "UB_mag": ub_m,
        "UB_ang": ub_a,
        "UC_mag": uc_m,
        "UC_ang": uc_a,
        "IA_mag": ia_m,
        "IA_ang": ia_a,
        "IB_mag": ib_m,
        "IB_ang": ib_a,
        "IC_mag": ic_m,
        "IC_ang": ic_a,
        "IN_mag": in_m,
        "IN_ang": in_a,
        "Vmax": max(ua_m, ub_m, uc_m),
        "kcl": ia + ib + ic - inn,
    }


def neutral_voltage_instant(
    ua, ub, uc, ic, *, ra=RA, rb=RB, rn=0.0, n_open=False, a_open=False, a_short=False
):
    """由瞬时值求 u_N'N。C 相电流 ic 已知（电感电流）。"""
    if a_short:
        return ua
    ga = 0.0 if a_open else 1.0 / ra
    gb = 1.0 / rb
    if n_open:
        gn = 0.0
    elif rn == 0.0:
        return 0.0
    else:
        gn = 1.0 / rn
    # (ua-un)/ra + (ub-un)/rb + ic = un/rn     （A 断开时第一项为 0；中性线断开时右端为 0 且左边电流和为 0）
    # ua*ga + ub*gb + ic = un*(ga+gb+gn)
    gsum = ga + gb + gn
    return (ua * ga + ub * gb + ic) / gsum


def derivatives(t, ic, **kw):
    ua, ub, uc = source_abc(t)
    un = neutral_voltage_instant(ua, ub, uc, ic, **kw)
    # L di_c/dt = (uc - un) - Rc ic
    dic = ((uc - un) - RC * ic) / LC
    return dic, un, ua, ub, uc


def rk4_step(t, ic, dt, **kw):
    k1, *_ = derivatives(t, ic, **kw)
    k2, *_ = derivatives(t + 0.5 * dt, ic + 0.5 * dt * k1, **kw)
    k3, *_ = derivatives(t + 0.5 * dt, ic + 0.5 * dt * k2, **kw)
    k4, *_ = derivatives(t + dt, ic + dt * k3, **kw)
    return ic + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def simulate(
    *,
    rn=0.0,
    n_open=False,
    a_open=False,
    a_short=False,
    t_end=T_END,
    ic0=0.0,
    ra=RA,
    rb=RB,
):
    n = int(round(t_end / DT))
    t = DT * np.arange(n + 1)
    ic = np.empty(n + 1)
    un = np.empty(n + 1)
    ia = np.empty(n + 1)
    ib = np.empty(n + 1)
    ua_l = np.empty(n + 1)
    ub_l = np.empty(n + 1)
    uc_l = np.empty(n + 1)
    inn = np.empty(n + 1)
    ic[0] = ic0
    kw = dict(ra=ra, rb=rb, rn=rn, n_open=n_open, a_open=a_open, a_short=a_short)
    for k in range(n + 1):
        ua, ub, uc = source_abc(t[k])
        un[k] = neutral_voltage_instant(ua, ub, uc, ic[k], **kw)
        ua_l[k] = ua - un[k]
        ub_l[k] = ub - un[k]
        uc_l[k] = uc - un[k]
        ib[k] = ub_l[k] / rb
        if a_open:
            ia[k] = 0.0
        elif a_short:
            ia[k] = -(ib[k] + ic[k]) if n_open else (un[k] / rn - ib[k] - ic[k] if rn else float("nan"))
        else:
            ia[k] = ua_l[k] / ra
        if n_open:
            inn[k] = 0.0
        elif rn == 0.0:
            inn[k] = ia[k] + ib[k] + ic[k]
        else:
            inn[k] = un[k] / rn
        if k < n:
            ic[k + 1] = rk4_step(t[k], ic[k], DT, **kw)
    return {
        "t": t,
        "ua": ua_l,
        "ub": ub_l,
        "uc": uc_l,
        "unn": un,
        "ia": ia,
        "ib": ib,
        "ic": ic,
        "in": inn,
        "ea": source_abc(t)[0],
        "eb": source_abc(t)[1],
        "ec": source_abc(t)[2],
    }


def phasor_from_wave(t, x, t0, t1):
    """整周期窗口的基波有效值相量，对应 u = √2 Re{U e^{jωt}}。"""
    m = (t >= t0 - 1e-15) & (t < t1 - 1e-15)
    tt = t[m]
    xx = x[m]
    n = tt.size
    return np.sqrt(2.0) * np.sum(xx * np.exp(-1j * W * tt)) / n


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def last_cycle_metrics(sim, t_end=T_END):
    t0 = t_end - 1.0 / F
    t1 = t_end
    out = {}
    for key, name in (
        ("ua", "UA"),
        ("ub", "UB"),
        ("uc", "UC"),
        ("unn", "UNN"),
        ("ia", "IA"),
        ("ib", "IB"),
        ("ic", "IC"),
        ("in", "IN"),
    ):
        z = phasor_from_wave(sim["t"], sim[key], t0, t1)
        out[name] = z
        out[name + "_mag"] = abs(z)
        out[name + "_ang"] = 0.0 if abs(z) < 1e-10 else math.degrees(np.angle(z))
    m = (sim["t"] >= t0 - 1e-15) & (sim["t"] < t1 - 1e-15)
    out["Vmax"] = max(out["UA_mag"], out["UB_mag"], out["UC_mag"])
    out["UA_rms_td"] = rms(sim["ua"][m])
    out["IN_rms_td"] = rms(sim["in"][m])
    return out


def compare_td_phasor(td, ph):
    keys = ("UA", "UB", "UC", "UNN", "IA", "IB", "IC", "IN")
    mag_errs = []
    ang_errs = []
    for k in keys:
        if abs(ph[k]) < 1e-9:
            mag_errs.append(abs(td[k]))
        else:
            mag_errs.append(abs(td[k] - ph[k]) / abs(ph[k]))
            dang = abs(((td[k + "_ang"] - ph[k + "_ang"] + 180.0) % 360.0) - 180.0)
            ang_errs.append(dang)
    return max(mag_errs), max(ang_errs) if ang_errs else 0.0


def line(k, v, width=44):
    if isinstance(v, float):
        return f"  {k:<{width}s} = {v:.6f}"
    return f"  {k:<{width}s} = {v}"


def print_case(tag, d):
    print(f"[{tag}]")
    for key in ("UNN", "UA", "UB", "UC", "IA", "IB", "IC", "IN"):
        print(line(f"{key}_mag", d[f"{key}_mag"]))
        print(line(f"{key}_ang", d[f"{key}_ang"]))
    print(line("Vmax", d["Vmax"]))
    print(line("kcl_ residual_A", abs(d["kcl"])))


def cjk():
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    for p in (
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/truetype/wqy/wqy-microhei.ttc",
    ):
        if Path(p).is_file():
            font_manager.fontManager.addfont(p)
            plt.rcParams["font.family"] = [
                "DejaVu Sans",
                font_manager.FontProperties(fname=p).get_name(),
            ]
            plt.rcParams["axes.unicode_minus"] = False
            return
    for f in font_manager.fontManager.ttflist:
        if "CJK" in f.name or "WenQuanYi" in f.name:
            plt.rcParams["font.family"] = ["DejaVu Sans", f.name]
            plt.rcParams["axes.unicode_minus"] = False
            return


def draw_phasor(ax, d, title):
    def arrow(z, color, label, lw=1.4):
        ax.annotate(
            "",
            xy=(z.real, z.imag),
            xytext=(0.0, 0.0),
            arrowprops=dict(arrowstyle="->", color=color, lw=lw),
        )
        ax.text(z.real * 1.05, z.imag * 1.05, label, color=color, fontsize=8)

    arrow(EA, "0.45", "EA")
    arrow(EB, "0.45", "EB")
    arrow(EC, "0.45", "EC")
    arrow(d["UNN"], "C3", "UN'N", lw=1.8)
    # 负载相电压：从 N' 指向各相电源端，等于 E − UNN，图画在以 N 为原点的平面上时，
    # 向量终点仍是 EA/EB/EC，起点是 UNN。
    for e, lab, c in ((EA, "UA", "C0"), (EB, "UB", "C1"), (EC, "UC", "C2")):
        ax.annotate(
            "",
            xy=(e.real, e.imag),
            xytext=(d["UNN"].real, d["UNN"].imag),
            arrowprops=dict(arrowstyle="->", color=c, lw=1.2),
        )
    ax.plot([0], [0], "ko", ms=3)
    ax.plot([d["UNN"].real], [d["UNN"].imag], "o", color="C3", ms=4)
    ax.axhline(0, color="k", lw=0.4)
    ax.axvline(0, color="k", lw=0.4)
    ax.set_aspect("equal")
    ax.set_xlabel("Re (V)")
    ax.set_ylabel("Im (V)")
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)
    lim = 420
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)


def plot(cases, rn_sweep, unb_sweep, waves):
    import matplotlib.pyplot as plt

    cjk()
    fig, axs = plt.subplots(2, 3, figsize=(16, 8.8))

    ax = axs[0, 0]
    t_ms = waves["open"]["t"] * 1e3
    m = (t_ms >= 80.0) & (t_ms <= 120.0)
    ax.plot(t_ms[m], waves["solid"]["ua"][m], label="有中性线 UA")
    ax.plot(t_ms[m], waves["open"]["ua"][m], label="中性线断开 UA")
    ax.plot(t_ms[m], waves["open"]["ub"][m], label="中性线断开 UB")
    ax.plot(t_ms[m], waves["open"]["uc"][m], label="中性线断开 UC")
    ax.set_xlabel("t (ms)")
    ax.set_ylabel("负载相电压 (V)")
    ax.set_title("相电压：中性线把三相电压钳在 220 V", fontsize=10)
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.3)

    ax = axs[0, 1]
    ax.plot(t_ms[m], waves["solid"]["ia"][m], label="IA 有中性线")
    ax.plot(t_ms[m], waves["solid"]["ib"][m], label="IB 有中性线")
    ax.plot(t_ms[m], waves["solid"]["ic"][m], label="IC 有中性线")
    ax.plot(t_ms[m], waves["solid"]["in"][m], "k--", label="IN 有中性线")
    ax.set_xlabel("t (ms)")
    ax.set_ylabel("电流 (A)")
    ax.set_title("有中性线：线电流不对称，中性线电流不为 0", fontsize=10)
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.3)

    ax = axs[0, 2]
    ax.plot(t_ms[m], waves["open"]["ia"][m], label="IA")
    ax.plot(t_ms[m], waves["open"]["ib"][m], label="IB")
    ax.plot(t_ms[m], waves["open"]["ic"][m], label="IC")
    ax.plot(t_ms[m], waves["open"]["unn"][m], "k--", label="u_N'N")
    ax.set_xlabel("t (ms)")
    ax.set_ylabel("A 或 V")
    ax.set_title("中性线断开：IN = 0，中性点电压偏移", fontsize=10)
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.3)

    draw_phasor(axs[1, 0], cases["open"], "相量图：中性线断开，N' 离开 N")

    ax = axs[1, 1]
    rn = [p[0] for p in rn_sweep]
    unn = [p[1] for p in rn_sweep]
    vmax = [p[2] for p in rn_sweep]
    inn = [p[3] for p in rn_sweep]
    ax.plot(rn, unn, "o-", ms=3, label="|U_N'N| (V)")
    ax.plot(rn, vmax, "s-", ms=3, label="最高相电压 (V)")
    ax.axhline(cases["open"]["UNN_mag"], color="C0", ls=":", lw=0.8)
    ax.axhline(cases["open"]["Vmax"], color="C1", ls=":", lw=0.8)
    ax.set_xlabel("中性线电阻 R_N (Ω)")
    ax.set_ylabel("V")
    ax2 = ax.twinx()
    ax2.plot(rn, inn, "^-", ms=3, color="C2", label="|I_N| (A)")
    ax2.set_ylabel("|I_N| (A)", color="C2")
    ax.set_title("中性线电阻越大，偏移越大（点线为断开极限）", fontsize=10)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7, frameon=False)
    ax.grid(alpha=0.3)

    ax = axs[1, 2]
    alpha = [p[0] for p in unb_sweep]
    ax.plot(alpha, [p[1] for p in unb_sweep], "o-", label="断开中性线 |U_N'N|")
    ax.plot(alpha, [p[2] for p in unb_sweep], "s-", label="R_N = 5 Ω 时 |U_N'N|")
    ax.plot(alpha, [p[3] for p in unb_sweep], "^-", label="断开时最高相电压")
    ax.set_xlabel("不对称度 α（R_A = R_B = 22 Ω，R_C = 22/α）")
    ax.set_ylabel("V")
    ax.set_title("负载越不对称，中性点偏移越大", fontsize=10)
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.3)

    fig.suptitle("三相不对称负载星形连接：中性线通断与中性点偏移", fontsize=13)
    fig.tight_layout()
    out = Path(__file__).resolve().parent.parent / "img" / "three_phase_unbalanced_load_curves.png"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=120)
    print(f"saved {out}")


def run_checks(cases, td_map):
    problems = []
    if cases["solid"]["UNN_mag"] > 1e-9:
        problems.append("solid neutral UNN not zero")
    if cases["balanced_open"]["UNN_mag"] > 1e-9:
        problems.append("balanced open neutral UNN not zero")
    if cases["open"]["IN_mag"] > 1e-9:
        problems.append("open neutral IN not zero")
    if abs(cases["short_open"]["UB_mag"] - UN) > 1e-6:
        problems.append("open-neutral A short UB not line voltage")
    if abs(cases["short_open"]["UC_mag"] - UN) > 1e-6:
        problems.append("open-neutral A short UC not line voltage")
    for name, ph in cases.items():
        if name == "short_solid":
            continue
        mag_err, ang_err = compare_td_phasor(td_map[name], ph)
        if mag_err > 2e-4:
            problems.append(f"{name} td mag err {mag_err}")
        if ang_err > 0.05:
            problems.append(f"{name} td ang err {ang_err}")
        if abs(ph["kcl"]) > 1e-9:
            problems.append(f"{name} kcl {abs(ph['kcl'])}")
    return problems


def main():
    print("Three-phase unbalanced star load, neutral shift (Python)")
    print("[parameters]")
    print(line("E_phase_V", E))
    print(line("Lc_mH", LC * 1e3))
    print(line("Xc_ohm", XC))
    print(line("Zc_mag_ohm", abs(ZC)))
    print(line("Zc_ang_deg", math.degrees(np.angle(ZC))))
    print(line("IA_balanced_A", E / RA))

    cases = {
        "solid": solve_phasor(zn=0.0),
        "rn5": solve_phasor(zn=RN_FINITE),
        "open": solve_phasor(n_open=True),
        "aopen_open": solve_phasor(n_open=True, a_open=True),
        "short_open": solve_phasor(n_open=True, a_short=True),
        "balanced_open": solve_phasor(za=22.0, zb=22.0, zc=22.0, n_open=True),
    }
    print_case("phasor, solid neutral RN = 0", cases["solid"])
    print_case("phasor, RN = 5 ohm", cases["rn5"])
    print_case("phasor, neutral open", cases["open"])
    print_case("phasor, neutral open and A open", cases["aopen_open"])
    print_case("phasor, neutral open and A short", cases["short_open"])
    print_case("phasor, balanced 22 ohm, neutral open", cases["balanced_open"])

    print("[RN sweep, main unbalanced load, phasor]")
    print("    RN_ohm    UNN_V    UNN_deg     Vmax_V      IN_A")
    rn_sweep = []
    for rn in (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0):
        d = solve_phasor(zn=rn)
        rn_sweep.append((rn, d["UNN_mag"], d["Vmax"], d["IN_mag"], d["UNN_ang"]))
        print(
            f"  {rn:8.1f}  {d['UNN_mag']:8.3f}  {d['UNN_ang']:8.3f}  {d['Vmax']:8.3f}  {d['IN_mag']:8.3f}"
        )
    d = cases["open"]
    print(
        f"  {'open':>8s}  {d['UNN_mag']:8.3f}  {d['UNN_ang']:8.3f}  {d['Vmax']:8.3f}  {d['IN_mag']:8.3f}"
    )

    print("[unbalance sweep, RA = RB = 22 ohm, RC = 22/alpha]")
    print("   alpha    RC_ohm   UNN_open   Vmax_open   UNN_RN5   Vmax_RN5    IN_solid")
    unb_sweep = []
    for alpha in (1.0, 1.25, 1.5, 2.0, 3.0, 4.0):
        rc = 22.0 / alpha
        d0 = solve_phasor(za=22.0, zb=22.0, zc=rc, n_open=True)
        d5 = solve_phasor(za=22.0, zb=22.0, zc=rc, zn=5.0)
        ds = solve_phasor(za=22.0, zb=22.0, zc=rc, zn=0.0)
        unb_sweep.append((alpha, d0["UNN_mag"], d5["UNN_mag"], d0["Vmax"]))
        print(
            f"  {alpha:6.2f}  {rc:8.4f}  {d0['UNN_mag']:9.3f}  {d0['Vmax']:10.3f}  "
            f"{d5['UNN_mag']:8.3f}  {d5['Vmax']:9.3f}  {ds['IN_mag']:10.3f}"
        )

    print("[time domain RK4, dt = 20 us, last cycle vs phasor]")
    waves = {
        "solid": simulate(rn=0.0),
        "rn5": simulate(rn=RN_FINITE),
        "open": simulate(n_open=True),
        "aopen_open": simulate(n_open=True, a_open=True),
        "short_open": simulate(n_open=True, a_short=True),
        "balanced_open": simulate(n_open=True, ra=22.0, rb=22.0),
    }
    # 对称负载时 C 相应为纯电阻 22 Ω，上面 simulate 仍串了 LC。对称对照改用电阻模型：
    waves["balanced_open"] = simulate_resistive_balanced()

    td_map = {}
    for name, ph in cases.items():
        td = last_cycle_metrics(waves[name])
        td_map[name] = td
        mag_err, ang_err = compare_td_phasor(td, ph)
        print(line(f"td_{name}_UNN_mag", td["UNN_mag"]))
        print(line(f"td_{name}_IN_mag", td["IN_mag"]))
        print(line(f"td_{name}_Vmax", td["Vmax"]))
        print(line(f"td_{name}_mag_rel_err", mag_err))
        print(line(f"td_{name}_ang_err_deg", ang_err))

    problems = run_checks(cases, td_map)
    if problems:
        print("[checks] FAIL")
        for p in problems:
            print("  " + p)
        plot(cases, rn_sweep, unb_sweep, waves)
        raise SystemExit(1)
    print("[checks] all passed")
    plot(cases, rn_sweep, unb_sweep, waves)


def simulate_resistive_balanced(t_end=T_END):
    """三相对称纯电阻 22 Ω、中性线断开：瞬时中性点电压恒为 0。"""
    n = int(round(t_end / DT))
    t = DT * np.arange(n + 1)
    ua, ub, uc = source_abc(t)
    un = np.zeros_like(t)
    ia = ua / 22.0
    ib = ub / 22.0
    ic = uc / 22.0
    return {
        "t": t,
        "ua": ua,
        "ub": ub,
        "uc": uc,
        "unn": un,
        "ia": ia,
        "ib": ib,
        "ic": ic,
        "in": np.zeros_like(t),
        "ea": ua,
        "eb": ub,
        "ec": uc,
    }


if __name__ == "__main__":
    main()
