#!/usr/bin/env python3
"""单相并网逆变器准 PR 电流环（grid-tie-inverter-pr）

单相全桥 + 单 L 滤波（含等效串联电阻），电流参考相位用已经锁定的电网角
θ̂ = ω_g t（锁相过程见 pll-grid-sync；本卡不重复锁相暂态）。
对比：
  1) PI 与准 PR 在 50 Hz 的稳态跟踪（有电网电压前馈）；
  2) 有 / 无电网电压前馈时的启动与 5 A → 10 A 参考阶跃；
  3) 畸变电网下准 PR 与准 PR + 3/5/7 次谐波谐振的电流 THD；
  4) 电网频率 49.5 / 50.5 Hz 时，阻尼带宽 ωc（含理想 PR，ωc = 0）的增益与稳态误差；
  5) 平均模型与单极性倍频 SPWM（fsw = 10 kHz）的纹波和低次谐波。
频域相量与定步长 RK4 互相核对，偏差超限返回非零。
参数是课堂教学示例，不是某台逆变器的实测数据。依赖 numpy、scipy、matplotlib。
"""
import math
import os
import sys
import warnings

import numpy as np
import scipy.signal as sg

# ---------------- 参数（课堂示例） ----------------
VRMS = 220.0
F0 = 50.0
W0 = 2.0 * math.pi * F0
VM = VRMS * math.sqrt(2.0)
VDC = 400.0
L = 4.0e-3
RL = 0.2
IREF = 10.0          # 额定并网电流有效值
IM = IREF * math.sqrt(2.0)
FSW = 10.0e3
KP = 4.0
KR = 200.0
WC = 10.0            # 准 PR 阻尼带宽，rad/s
KI = KP * RL / L     # PI 零点对消电感支路极点 rL/L
KR_H = 200.0         # 3/5/7 次谐波谐振增益
HS = (3, 5, 7)
HARM_FRAC = {3: 0.03, 5: 0.02, 7: 0.015}
T_STEP = 0.6         # 参考电流 5 A → 10 A
T_END = 1.2
NPER = 1000          # 50 Hz 工况每个基波周期的步数
DT = 1.0 / (F0 * NPER)
TD = 1.0 / FSW       # 前馈一拍延时（一个开关周期）
WC_LIST = (0.0, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0)  # 0 = 理想 PR


def kv(key, val, fmt=".6f"):
    if isinstance(val, float):
        if fmt == ".6e":
            fmt = ".3e"
        print(f"  {key:<42} = {format(val, fmt)}")
    else:
        print(f"  {key:<42} = {val}")


def plant_z(w):
    return RL + 1j * w * L


def resonator(w, kr, wc, wh, ideal):
    """准 PR：2·kr·wc·s / (s² + 2·wc·s + wh²)。ideal 时 wc 不进入，变为理想 PR。"""
    s = 1j * w
    if ideal:
        den = s * s + wh * wh
        if abs(den) < 1e-6:
            return complex(math.inf, 0.0)
        return (2.0 * kr * s) / den
    return (2.0 * kr * wc * s) / (s * s + 2.0 * wc * s + wh * wh)


def controller_gc(w, wc, kr, hs, krh, ideal):
    if ideal:
        return KP + resonator(w, kr, 0.0, W0, True)
    g = KP + resonator(w, kr, wc, W0, False)
    for h in hs:
        g += resonator(w, krh, wc, h * W0, False)
    return g


def pi_gc(w):
    return KP + KI / (1j * w)


def track(gc, w, im, vg, vff):
    """峰值相量。电流正方向：逆变器 → 电网。im、vg、vff 都是 cos 基准的峰值相量。"""
    if not np.isfinite(gc):
        return complex(im)
    return (gc * im + (vff - vg)) / (plant_z(w) + gc)


def vff_phasor(h, f, ff_mode, vg):
    if h != 1:
        return vg if ff_mode == "full" else 0.0j
    if ff_mode == "full" or ff_mode == "fund":
        return vg
    if ff_mode == "delay":
        return VM * np.exp(-1j * (2.0 * math.pi * f) * TD)
    return 0.0j


def phasor_set(f, iref, ff_mode, wc, kr, hs, krh, ideal, distort):
    """各次谐波的电流峰值相量、误差相量。"""
    tones = [1] + (list(HS) if distort else [])
    i_ph, e_ph, v_ph = {}, {}, {}
    for h in tones:
        w = 2.0 * math.pi * f * h
        if h == 1:
            im = complex(math.sqrt(2.0) * iref)
            vg = complex(VM)
        else:
            im = 0.0j
            vg = complex(HARM_FRAC[h] * VM)
        if ideal:
            gc = controller_gc(w, wc, kr, (), 0.0, True)
        else:
            gc = pi_gc(w) if kr is None else controller_gc(w, wc, kr, hs, krh, False)
        vff = vff_phasor(h, f, ff_mode, vg)
        ih = track(gc, w, im, vg, vff)
        i_ph[h] = ih
        e_ph[h] = im - ih
        v_ph[h] = vg
    return i_ph, e_ph, v_ph


def qpr_phasor(f, iref, ff_mode, wc=WC, kr=KR, hs=(), krh=KR_H, ideal=False, distort=False):
    return phasor_set(f, iref, ff_mode, wc, kr, hs, krh, ideal, distort)


def pi_phasor(f, iref, ff_mode):
    return phasor_set(f, iref, ff_mode, WC, None, (), 0.0, False, False)


def amp_phase(ih, im):
    ratio = abs(ih) / abs(im)
    phase = math.degrees(math.atan2(ih.imag, ih.real) - math.atan2(im.imag, im.real))
    return ratio, phase


def signals(t, f, iref_mode, ff_mode, distort):
    w = 2.0 * math.pi * f
    th = w * t
    vg = VM * math.cos(th)
    if distort:
        for h, frac in HARM_FRAC.items():
            vg += frac * VM * math.cos(h * th)
    if iref_mode == "step":
        iref = 5.0 if t < T_STEP else IREF
    else:
        iref = float(iref_mode)
    istar = math.sqrt(2.0) * iref * math.cos(th)
    if ff_mode == "full":
        vff = vg
    elif ff_mode == "fund":
        vff = VM * math.cos(th)
    elif ff_mode == "delay":
        vff = VM * math.cos(w * (t - TD))
    else:
        vff = 0.0
    return istar, vg, vff


def deriv(tt, xx, f, iref_mode, ff_mode, distort, kind, wc, kr, hs, krh, ideal, use_pwm,
          vap_force=None):
    istar, vg, vff = signals(tt, f, iref_mode, ff_mode, distort)
    i = xx[0]
    e = istar - i
    u = KP * e
    dx = np.empty_like(xx)
    if kind == "pi":
        u = u + KI * xx[1]
        vcmd = u + vff
        if vap_force is not None:
            vap = vap_force
        else:
            vap = pwm(tt, vcmd / VDC) if use_pwm else min(max(vcmd, -VDC), VDC)
        dx[0] = (vap - RL * i - vg) / L
        dx[1] = 0.0 if abs(vcmd) > VDC + 1e-9 else e
        return dx, vcmd, vap
    reson = [(W0, kr, ideal)] + [(h * W0, krh, False) for h in hs]
    for j, (wh, krj, ide) in enumerate(reson):
        x1 = xx[1 + 2 * j]
        x2 = xx[2 + 2 * j]
        if ide:
            u = u + 2.0 * krj * x2
            dx[1 + 2 * j] = x2
            dx[2 + 2 * j] = -wh * wh * x1 + e
        else:
            u = u + 2.0 * krj * wc * x2
            dx[1 + 2 * j] = x2
            dx[2 + 2 * j] = -wh * wh * x1 - 2.0 * wc * x2 + e
    vcmd = u + vff
    if vap_force is not None:
        vap = vap_force
    elif use_pwm:
        vap = pwm(tt, vcmd / VDC)
    else:
        vap = min(max(vcmd, -VDC), VDC)
    dx[0] = (vap - RL * i - vg) / L
    return dx, vcmd, vap


def pwm(t, m):
    """单极性倍频 SPWM。三角载波 −1..1，频率 fsw；v_ab = (Sa − Sb)·Vdc，平均值为 m·Vdc。"""
    tau = (t * FSW) % 1.0
    carr = -1.0 + 4.0 * tau if tau < 0.5 else 3.0 - 4.0 * tau
    sa = 1.0 if m >= carr else 0.0
    sb = 1.0 if -m >= carr else 0.0
    return (sa - sb) * VDC


def ripple_pp_formula(m):
    m = min(abs(m), 1.0)
    return m * (1.0 - m) * VDC / (2.0 * FSW * L)


def _carrier(t):
    """三角载波 −1..1 及其斜率。tau = 0 在谷底，tau = 0.5 在峰顶。"""
    tau = math.fmod(t * FSW, 1.0)
    if tau < 0.0:
        tau += 1.0
    if tau < 0.5:
        return -1.0 + 4.0 * tau, 4.0 * FSW
    return 3.0 - 4.0 * tau, -4.0 * FSW


def _pwm_level(m, carr):
    sa = 1.0 if m >= carr else 0.0
    sb = 1.0 if -m >= carr else 0.0
    return (sa - sb) * VDC


def _pwm_edges(t0, t1, m):
    """载波顶点，以及载波穿过 m、−m 的时刻。m 在这一微步内视为常数。"""
    times = [t0, t1]
    inv = 2.0 * FSW
    n = math.floor(t0 * inv) + 1.0
    n_end = t1 * inv
    while n < n_end - 1e-12:
        times.append(n / inv)
        n += 1.0
    base = sorted(times)
    extra = []
    for a, b in zip(base, base[1:]):
        if b <= a:
            continue
        mid = 0.5 * (a + b)
        ca, slope = _carrier(mid)
        if slope == 0.0:
            continue
        for level in (m, -m):
            tc = mid + (level - ca) / slope
            if a + 1e-15 < tc < b - 1e-15:
                extra.append(tc)
    out = [base[0]]
    for t in sorted(base[1:] + extra):
        if t - out[-1] > 1e-14:
            out.append(t)
    return out


def rk4_pwm_exact(f, iref_mode, ff_mode, t_end, dt, x0):
    """单极性 SPWM：每个 dt 内按载波边沿切开，电压在每一小段上是常数，再做 RK4。
    这样开关时刻不落在步长网格上，低次谐波不会被边沿量化假造出来。"""
    n = int(round(t_end / dt))
    x = np.array(x0, dtype=float).copy()
    i_out = np.empty(n + 1)
    v_out = np.empty(n + 1)
    i_out[0] = x[0]
    args = (f, iref_mode, ff_mode, False, "qpr", WC, KR, (), 0.0, False, False)
    _, v_out[0], _ = deriv(0.0, x, *args)
    sat = 0
    for k in range(n):
        t = k * dt
        _, vc, _ = deriv(t, x, *args)
        v_out[k] = vc
        if abs(vc) > VDC + 1e-9:
            sat += 1
        m = vc / VDC
        edges = _pwm_edges(t, t + dt, m)
        for ta, tb in zip(edges, edges[1:]):
            h = tb - ta
            if h <= 0.0:
                continue
            vap = _pwm_level(m, _carrier(0.5 * (ta + tb))[0])
            k1 = deriv(ta, x, *args, vap_force=vap)[0]
            k2 = deriv(ta + 0.5 * h, x + 0.5 * h * k1, *args, vap_force=vap)[0]
            k3 = deriv(ta + 0.5 * h, x + 0.5 * h * k2, *args, vap_force=vap)[0]
            k4 = deriv(ta + h, x + h * k3, *args, vap_force=vap)[0]
            x = x + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        i_out[k + 1] = x[0]
    v_out[n] = deriv(t_end, x, *args)[1]
    return np.arange(n + 1) * dt, i_out, v_out, sat


def rk4(f, iref_mode, ff_mode, distort, kind, wc, kr, hs, krh, ideal, t_end, dt,
         use_pwm=False, x0=None):
    n = int(round(t_end / dt))
    nres = 0 if kind == "pi" else 1 + len(hs)
    nx = 2 if kind == "pi" else 1 + 2 * nres
    x = np.zeros(nx) if x0 is None else np.array(x0, dtype=float).copy()
    i_out = np.empty(n + 1)
    v_out = np.empty(n + 1)
    i_out[0] = x[0]
    sat = 0
    args = (f, iref_mode, ff_mode, distort, kind, wc, kr, hs, krh, ideal, use_pwm)
    _, v_out[0], _ = deriv(0.0, x, *args)
    for k in range(n):
        t = k * dt
        k1, vc, _ = deriv(t, x, *args)
        k2 = deriv(t + 0.5 * dt, x + 0.5 * dt * k1, *args)[0]
        k3 = deriv(t + 0.5 * dt, x + 0.5 * dt * k2, *args)[0]
        k4 = deriv(t + dt, x + dt * k3, *args)[0]
        x = x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        i_out[k + 1] = x[0]
        v_out[k + 1] = vc
        if abs(vc) > VDC + 1e-9:
            sat += 1
    t = np.arange(n + 1) * dt
    return t, i_out, v_out, sat, x


def fit_cos(t, y, f):
    w = 2.0 * math.pi * f
    a, b = np.linalg.lstsq(np.column_stack((np.cos(w * t), np.sin(w * t))), y, rcond=None)[0]
    peak = math.hypot(float(a), float(b))
    phase = math.degrees(math.atan2(-float(b), float(a)))
    return peak, phase


def expected_wave(t, i_ph, f):
    y = np.zeros_like(t)
    for h, ih in i_ph.items():
        w = 2.0 * math.pi * f * h
        y += ih.real * np.cos(w * t) - ih.imag * np.sin(w * t)
    return y


def steady_ic(f, iref, ff_mode, wc, kr, hs, krh, ideal, distort):
    i_ph, e_ph, v_ph = qpr_phasor(f, iref, ff_mode, wc, kr, hs, krh, ideal, distort)
    wbase = 2.0 * math.pi * f
    i0 = 0.0
    for ih in i_ph.values():
        i0 += ih.real
    reson = [(W0, kr, ideal)] + [(h * W0, krh, False) for h in hs]
    x = [i0]
    for wh, krj, ide in reson:
        x1 = 0.0j
        x2 = 0.0j
        for h, eh in e_ph.items():
            s = 1j * h * wbase
            if ide:
                den = s * s + wh * wh
                if abs(den) < 1e-6:
                    # 理想 PR 在调谐频率上误差必须为零，谐振器靠齐次解维持输出
                    u = i_ph[h] * (RL + s * L) + v_ph[h] - vff_phasor(h, f, ff_mode, v_ph[h]) - KP * eh
                    x2_h = u / (2.0 * krj)
                    x1_h = x2_h / s
                else:
                    x1_h = eh / den
                    x2_h = s * x1_h
            else:
                den = s * s + 2.0 * wc * s + wh * wh
                x1_h = eh / den
                x2_h = s * x1_h
            x1 += x1_h
            x2 += x2_h
        x.append(x1.real)
        x.append(x2.real)
    return np.array(x), i_ph, e_ph


def thd_from_phasors(i_ph):
    i1 = abs(i_ph[1])
    acc = 0.0
    for h, ih in i_ph.items():
        if h > 1:
            acc += abs(ih) ** 2
    return math.sqrt(acc) / i1 * 100.0


def fft_rms(y):
    n = len(y)
    spec = np.fft.rfft(y) / n
    peak = np.abs(spec) * 2.0
    peak[0] = np.abs(spec[0])
    rms = peak / math.sqrt(2.0)
    rms[0] = peak[0]
    return rms


def thd_rms(rms, hmax):
    return math.sqrt(float(np.sum(rms[2:hmax + 1] ** 2))) / float(rms[1]) * 100.0


def window_minmax(t, i, t0, t1):
    m = (t >= t0) & (t < t1)
    seg = i[m]
    ts = t[m]
    k = int(np.argmin(seg))
    return float(seg.min()), float(seg.max()), float(ts[k])


def phase_margin(wc, hs, krh, ideal=False):
    ws = np.logspace(1.0, 4.5, 20001)
    mag = np.empty(ws.size)
    ang = np.empty(ws.size)
    for i, w in enumerate(ws):
        if ideal:
            gc = controller_gc(w, 0.0, KR, (), 0.0, True)
        else:
            gc = controller_gc(w, wc, KR, hs, krh, False)
        tgain = gc / plant_z(w)
        mag[i] = abs(tgain)
        ang[i] = math.degrees(math.atan2(tgain.imag, tgain.real))
    cross = np.where((mag[:-1] >= 1.0) & (mag[1:] < 1.0))[0]
    out = []
    for k in cross:
        a = math.log(mag[k])
        b = math.log(mag[k + 1])
        frac = 0.0 if b == a else (0.0 - a) / (b - a)
        w = math.exp(math.log(ws[k]) * (1.0 - frac) + math.log(ws[k + 1]) * frac)
        ph = ang[k] * (1.0 - frac) + ang[k + 1] * frac
        out.append((w / (2.0 * math.pi), 180.0 + ph))
    return out


def closed_loop_poles(wc, hs, krh, ideal=False):
    reson = [(W0, KR, ideal)] + [(h * W0, krh, False) for h in hs]
    n = 1 + 2 * len(reson)
    a = np.zeros((n, n))
    a[0, 0] = -(RL + KP) / L
    for j, (wh, krj, ide) in enumerate(reson):
        i1 = 1 + 2 * j
        i2 = i1 + 1
        if ide:
            a[0, i2] = (2.0 * krj) / L
            a[i1, i2] = 1.0
            a[i2, 0] = -1.0
            a[i2, i1] = -(wh * wh)
        else:
            a[0, i2] = (2.0 * krj * wc) / L
            a[i1, i2] = 1.0
            a[i2, 0] = -1.0
            a[i2, i1] = -(wh * wh)
            a[i2, i2] = -2.0 * wc
    # 极点只由 A 决定。用特征值，避开高阶传递函数多项式的病态系数。
    return np.linalg.eigvals(a)


def settling_time(t, i, f, ratio_ss, im, tol=5e-4):
    """逐周拟合幅值比，返回此后一直停在稳态 ±tol 以内的时刻（该周结束）。到不了就返回 nan。"""
    nper = int(round(1.0 / (f * (t[1] - t[0]))))
    n_cyc = int(len(t) // nper)
    ratios = []
    for c in range(n_cyc):
        sl = slice(c * nper, (c + 1) * nper)
        peak, _ = fit_cos(t[sl], i[sl], f)
        ratios.append(peak / im)
    for c in range(n_cyc):
        if all(abs(r - ratio_ss) < tol for r in ratios[c:]):
            return (c + 1) / f
    return math.nan


def last_cycle_fit(t, i, f, t0):
    dt = t[1] - t[0]
    k0 = int(round(t0 / dt))
    nper = int(round(1.0 / (f * dt)))
    return fit_cos(t[k0:k0 + nper], i[k0:k0 + nper], f)


def enable_cjk():
    from matplotlib import font_manager
    import matplotlib.pyplot as plt
    for path in (
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/truetype/wqy/wqy-microhei.ttc",
        "/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf",
    ):
        if os.path.isfile(path):
            font_manager.fontManager.addfont(path)
            name = font_manager.FontProperties(fname=path).get_name()
            plt.rcParams["font.family"] = ["DejaVu Sans", name]
            plt.rcParams["axes.unicode_minus"] = False
            return
    plt.rcParams["axes.unicode_minus"] = False


def plot_all(pack):
    import matplotlib
    if not os.environ.get("DISPLAY"):
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    enable_cjk()

    fig, ax = plt.subplots(2, 3, figsize=(16.0, 9.6), constrained_layout=True)
    fig.suptitle("单相并网逆变器 PR 电流环（教学示例，220 V / 50 Hz，Vdc = 400 V）", fontsize=13)

    # 1) PI vs QPR，最后一个周期
    t = pack["t_pi"]
    dt = t[1] - t[0]
    k0 = int(round((T_END - 1.0 / F0) / dt))
    tc = (t[k0:k0 + NPER] - t[k0]) * 1e3
    istar = IM * np.cos(W0 * t[k0:k0 + NPER])
    ax[0, 0].plot(tc, istar, color="0.45", ls="--", lw=1.1, label="i*  10 A")
    ax[0, 0].plot(tc, pack["i_pi"][k0:k0 + NPER], color="C3", lw=1.2, label="PI")
    ax[0, 0].plot(tc, pack["i_qpr"][k0:k0 + NPER], color="C0", lw=1.3, label="准 PR")
    ax[0, 0].set_title(
        f"有前馈，50 Hz 稳态跟踪\nPI 幅值比 {pack['pi_ratio']:.3f}、相位 {pack['pi_phase']:.2f}°"
        f"；QPR {pack['qpr_ratio']:.3f}、{pack['qpr_phase']:.2f}°",
        fontsize=9,
    )
    ax[0, 0].set_xlabel("周期内时间 / ms")
    ax[0, 0].set_ylabel("电流 / A")
    ax[0, 0].legend(fontsize=7.5, frameon=False, loc="lower left")

    # 2) 前馈
    m = pack["t_ff"] <= 1.0
    ax[0, 1].plot(pack["t_ff"][m], pack["i_ff"][m], color="C0", lw=0.9, label="有前馈")
    ax[0, 1].plot(pack["t_ff"][m], pack["i_no"][m], color="C1", lw=0.8, label="无前馈")
    iref_t = np.where(pack["t_ff"][m] < T_STEP, 5.0, IREF) * math.sqrt(2.0)
    ax[0, 1].plot(pack["t_ff"][m], iref_t * np.cos(W0 * pack["t_ff"][m]), color="0.45",
                  ls="--", lw=0.7, label="i*")
    ax[0, 1].axvline(T_STEP, color="0.3", ls=":", lw=0.7)
    ax[0, 1].set_title(
        f"QPR 启动与 5→10 A 阶跃（{T_STEP:.1f} s）\n"
        f"无前馈最低 {pack['no_min']:.2f} A，有前馈最高 {pack['ff_max0']:.2f} A",
        fontsize=9,
    )
    ax[0, 1].set_xlabel("t / s")
    ax[0, 1].set_ylabel("电流 / A")
    ax[0, 1].legend(fontsize=7.5, frameon=False, loc="lower right")

    # 3) 畸变电流
    th = pack["t_h"]
    dh = th[1] - th[0]
    kh = int(round((th[-1] - 1.0 / F0) / dh))
    tch = (th[kh:kh + NPER] - th[kh]) * 1e3
    ax[0, 2].plot(tch, pack["i_h0"][kh:kh + NPER], color="C3", lw=1.1, label="仅基波 QPR")
    ax[0, 2].plot(tch, pack["i_hc"][kh:kh + NPER], color="C2", lw=1.2, label="QPR + HC(3,5,7)")
    ax[0, 2].plot(tch, IM * np.cos(W0 * th[kh:kh + NPER]), color="0.45", ls="--", lw=0.8, label="i*")
    ax[0, 2].set_title(
        f"畸变电网（3/5/7 次电压 3% / 2% / 1.5%）\n"
        f"电流 THD {pack['thd0']:.2f}% → {pack['thdc']:.2f}%",
        fontsize=9,
    )
    ax[0, 2].set_xlabel("周期内时间 / ms")
    ax[0, 2].set_ylabel("电流 / A")
    ax[0, 2].legend(fontsize=7.5, frameon=False, loc="lower left")

    # 4) 谐波柱
    xs = np.array(HS, dtype=float)
    bw = 0.34
    b0 = [pack["ih0"][h] for h in HS]
    b1 = [pack["ihc"][h] for h in HS]
    ax[1, 0].bar(xs - bw / 2, b0, bw, color="C3", label="仅基波 QPR")
    ax[1, 0].bar(xs + bw / 2, b1, bw, color="C2", label="QPR + HC")
    for x, a, b in zip(xs, b0, b1):
        ax[1, 0].text(x - bw / 2, a + 0.03, f"{a:.3f}", ha="center", va="bottom", fontsize=7, color="C3")
        ax[1, 0].text(x + bw / 2, max(b, 0.02) + 0.12, f"{b:.3f}", ha="center", va="bottom", fontsize=7, color="C2")
    ax[1, 0].set_xticks(xs)
    ax[1, 0].set_ylim(0, max(b0) * 1.28)
    ax[1, 0].set_title("3 / 5 / 7 次电流（有效值）", fontsize=9)
    ax[1, 0].set_xlabel("谐波次数")
    ax[1, 0].set_ylabel("A rms")
    ax[1, 0].legend(fontsize=7.5, frameon=False, loc="upper right")

    # 5) ωc 扫描
    wcs = pack["wc_grid"]
    ax[1, 1].plot(wcs, pack["e50"], color="C0", lw=1.3, label="50 Hz")
    ax[1, 1].plot(wcs, pack["e495"], color="C1", lw=1.3, label="49.5 Hz")
    ax[1, 1].plot(wcs, pack["e505"], color="C2", lw=1.3, label="50.5 Hz")
    ax[1, 1].axvline(WC, color="0.3", ls="--", lw=0.7)
    ax[1, 1].set_xscale("log")
    ax[1, 1].set_xlabel("ωc / (rad/s)")
    ax[1, 1].set_ylabel("幅值误差 (%)")
    ax2 = ax[1, 1].twinx()
    ax2.plot(wcs, pack["pm_grid"], color="0.35", ls=":", lw=1.1, label="相位裕度")
    ax2.set_ylabel("相位裕度 / °")
    h1, l1 = ax[1, 1].get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax[1, 1].legend(h1 + h2, l1 + l2, fontsize=7, frameon=False, loc="center right")
    ax[1, 1].set_title(
        f"ωc 取舍（理想 PR：49.5 Hz 误差 {pack['ideal_e495']:+.2f}%）\n"
        f"本卡 ωc = {WC:.0f}，相位裕度 {pack['pm_nom']:.1f}°",
        fontsize=9,
    )

    # 6) 开关纹波
    ts, isw, iav = pack["t_sw"], pack["i_sw"], pack["i_av"]
    k = pack["k_rip"]
    nshow = int(round(1.5e-3 / (ts[1] - ts[0])))
    k = max(0, min(k, len(ts) - nshow - 1))
    sl = slice(k, k + nshow)
    tt = (ts[sl] - ts[sl][0]) * 1e6
    ax[1, 2].plot(tt, iav[sl], color="C0", lw=1.2, label="平均模型")
    ax[1, 2].plot(tt, isw[sl], color="C4", lw=0.9, label="单极性倍频 SPWM")
    ax[1, 2].set_title(
        f"开关纹波（fsw = 10 kHz，纹波最大处放大 1.5 ms）\n"
        f"峰峰 {pack['rip_pp']:.3f} A（m = 0.5 时公式 1.250 A）；"
        f"THD40 {pack['thd40_sw']:.3f}% / 平均 {pack['thd40_av']:.3f}%",
        fontsize=9,
    )
    ax[1, 2].set_xlabel("μs")
    ax[1, 2].set_ylabel("电流 / A")
    ax[1, 2].legend(fontsize=7.5, frameon=False, loc="best")

    for a in ax.flat:
        a.grid(True, alpha=0.3)
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.normpath(os.path.join(here, "..", "img", "grid_tie_inverter_pr_curves.png"))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=130)
    print(f"  {'figure':<42} = {out}")
    plt.close(fig)


def main():
    fails = []

    def expect(cond, msg):
        if not cond:
            fails.append(msg)

    z50 = plant_z(W0)
    vinv_perfect = abs((VM + RL * IM) + 1j * (W0 * L * IM))
    print("Single-phase grid-tie inverter QPR current loop (Python)")
    print("[parameters]")
    kv("Vm_V", VM)
    kv("Im_A", IM)
    kv("Z50_mag_ohm", abs(z50))
    kv("Z50_angle_deg", math.degrees(math.atan2(z50.imag, z50.real)))
    kv("Vinv_peak_perfect_V", vinv_perfect)
    kv("m_peak_perfect", vinv_perfect / VDC)
    kv("Ki_V_per_As", KI)
    kv("fc_Kp_only_Hz", (KP / L) / (2.0 * math.pi))
    kv("P_ref_W", VRMS * IREF)
    kv("P_cu_rated_W", IREF ** 2 * RL)
    kv("Pdc_rated_W", VRMS * IREF + IREF ** 2 * RL)
    kv("Idc_avg_rated_A", (VRMS * IREF + IREF ** 2 * RL) / VDC)
    kv("ripple_pp_max_formula_A", VDC / (8.0 * FSW * L))
    kv("Td_us", TD * 1e6)

    # ---------- 1. PI vs QPR，有前馈，相量 ----------
    i_pi, _, _ = pi_phasor(F0, IREF, "full")
    i_q, e_q, _ = qpr_phasor(F0, IREF, "full", hs=())
    pi_ratio, pi_phase = amp_phase(i_pi[1], IM)
    qpr_ratio, qpr_phase = amp_phase(i_q[1], IM)
    gcl_pi = 1.0 / (1.0 + 1j * W0 * L / KP)
    gr50 = resonator(W0, KR, WC, W0, False)
    print("[PI vs QPR, full feedforward, phasor, Iref = 10 A]")
    kv("PI_ratio", pi_ratio)
    kv("PI_phase_deg", pi_phase)
    kv("PI_Ipeak_A", abs(i_pi[1]))
    kv("PI_err_peak_A", abs(IM - i_pi[1]))
    kv("PI_closed_form_ratio", abs(gcl_pi))
    kv("PI_closed_form_phase_deg", math.degrees(math.atan2(gcl_pi.imag, gcl_pi.real)))
    kv("QPR_Gr_at_w0", gr50.real)
    kv("QPR_ratio", qpr_ratio)
    kv("QPR_phase_deg", qpr_phase)
    kv("QPR_Ipeak_A", abs(i_q[1]))
    kv("QPR_Irms_A", abs(i_q[1]) / math.sqrt(2.0))
    kv("QPR_err_peak_A", abs(IM - i_q[1]))
    p_grid = 0.5 * VM * abs(i_q[1]) * math.cos(math.radians(qpr_phase))
    p_cu = (abs(i_q[1]) / math.sqrt(2.0)) ** 2 * RL
    kv("QPR_Pgrid_W", p_grid)
    kv("QPR_Pcu_W", p_cu)
    vinv = i_q[1] * z50 + VM
    kv("QPR_Vinv_peak_V", abs(vinv))
    kv("QPR_m_peak", abs(vinv) / VDC)
    # 功率闭合：逆变器输出平均功率 = 0.5 Re(Vinv conj(I))
    p_inv = 0.5 * (vinv * np.conj(i_q[1])).real
    kv("QPR_Pinv_W", float(p_inv))
    expect(abs(pi_ratio - abs(gcl_pi)) < 1e-12, "PI ratio != pole-cancel closed form")
    expect(abs(pi_phase - math.degrees(math.atan2(gcl_pi.imag, gcl_pi.real))) < 1e-9,
           "PI phase != closed form")
    expect(abs(gr50 - KR) < 1e-9, "quasi-PR gain at w0 is not Kr")
    expect(pi_ratio < 0.97 and abs(pi_phase) > 15.0, "PI tracking error is not obvious")
    expect(abs(qpr_ratio - 1.0) < 0.002 and abs(qpr_phase) < 1.0, "QPR is not near-perfect at 50 Hz")
    expect(abs(p_inv - (p_grid + p_cu)) / p_inv < 1e-9, "power balance")
    expect(abs(vinv) < VDC - 5.0, "steady modulation saturates")

    # scipy 状态空间频响核对谐振器
    a_r = np.array([[0.0, 1.0], [-(W0 ** 2), -2.0 * WC]])
    b_r = np.array([[0.0], [1.0]])
    c_r = np.array([[0.0, 2.0 * KR * WC]])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, h_r = sg.freqresp(sg.StateSpace(a_r, b_r, c_r, 0.0), [W0])
    kv("ss_Gr_at_w0", float(h_r[0].real))
    expect(abs(h_r[0] - KR) < 1e-8, "scipy freqresp of QPR at w0")

    # ---------- 时域：PI、QPR 有前馈、QPR 无前馈 ----------
    print("[time domain, RK4 dt = 20 us, Iref 5 A then 10 A at 0.6 s]")
    t_pi, i_pi_t, _, sat_pi, _ = rk4(F0, "step", "full", False, "pi", WC, KR, (), KR_H, False, T_END, DT)
    t_ff, i_ff, v_ff, sat_ff, _ = rk4(F0, "step", "full", False, "qpr", WC, KR, (), KR_H, False, T_END, DT)
    _, i_no, v_no, sat_no, _ = rk4(F0, "step", "none", False, "qpr", WC, KR, (), KR_H, False, T_END, DT)
    pi_pk, pi_ph = last_cycle_fit(t_pi, i_pi_t, F0, T_END - 1.0 / F0)
    q_pk, q_ph = last_cycle_fit(t_ff, i_ff, F0, T_END - 1.0 / F0)
    n_pk, n_ph = last_cycle_fit(t_ff, i_no, F0, T_END - 1.0 / F0)
    # 阶跃前最后一个完整周期（5 A）
    q5_pk, q5_ph = last_cycle_fit(t_ff, i_ff, F0, T_STEP - 1.0 / F0)
    n5_pk, n5_ph = last_cycle_fit(t_ff, i_no, F0, T_STEP - 1.0 / F0)
    i_pi5, _, _ = pi_phasor(F0, 5.0, "full")
    i_q5, _, _ = qpr_phasor(F0, 5.0, "full")
    i_n10, _, _ = qpr_phasor(F0, IREF, "none")
    i_n5, _, _ = qpr_phasor(F0, 5.0, "none")
    kv("td_PI_Ipeak_A", pi_pk)
    kv("td_PI_phase_deg", pi_ph)
    kv("td_PI_vs_phasor_rel", abs(pi_pk - abs(i_pi[1])) / abs(i_pi[1]), ".6e")
    kv("td_PI_phase_err_deg", pi_ph - pi_phase)
    kv("td_QPR_FF_Ipeak_A", q_pk)
    kv("td_QPR_FF_phase_deg", q_ph)
    kv("td_QPR_FF_vs_phasor_rel", abs(q_pk - abs(i_q[1])) / abs(i_q[1]), ".6e")
    kv("td_QPR_FF_phase_err_deg", q_ph - qpr_phase)
    kv("td_QPR_noFF_Ipeak_A", n_pk)
    kv("td_QPR_noFF_phase_deg", n_ph)
    kv("td_QPR_noFF_ratio", n_pk / IM)
    kv("phasor_noFF_Ipeak_A", abs(i_n10[1]))
    kv("phasor_noFF_ratio", abs(i_n10[1]) / IM)
    kv("phasor_noFF_phase_deg", amp_phase(i_n10[1], IM)[1])
    kv("td_QPR_noFF_vs_phasor_rel", abs(n_pk - abs(i_n10[1])) / abs(i_n10[1]), ".6e")
    kv("td_QPR_FF_5A_Ipeak_A", q5_pk)
    kv("td_QPR_noFF_5A_Ipeak_A", n5_pk)
    kv("phasor_FF_5A_Ipeak_A", abs(i_q5[1]))
    kv("phasor_noFF_5A_Ipeak_A", abs(i_n5[1]))
    ff_min, ff_max0, _ = window_minmax(t_ff, i_ff, 0.0, T_STEP)
    no_min, no_max0, t_nomin = window_minmax(t_ff, i_no, 0.0, T_STEP)
    ff_min1, ff_max1, _ = window_minmax(t_ff, i_ff, T_STEP, T_STEP + 0.04)
    no_min1, no_max1, _ = window_minmax(t_ff, i_no, T_STEP, T_STEP + 0.04)
    kv("FF_startup_imin_A", ff_min)
    kv("FF_startup_imax_A", ff_max0)
    kv("noFF_startup_imin_A", no_min)
    kv("noFF_startup_imax_A", no_max0)
    kv("noFF_startup_tmin_s", t_nomin)
    kv("FF_step40ms_imin_A", ff_min1)
    kv("FF_step40ms_imax_A", ff_max1)
    kv("noFF_step40ms_imin_A", no_min1)
    kv("noFF_step40ms_imax_A", no_max1)
    kv("sat_steps_PI", float(sat_pi), ".0f")
    kv("sat_steps_FF", float(sat_ff), ".0f")
    kv("sat_steps_noFF", float(sat_no), ".0f")
    # 只有比例项、无前馈的相量（解释启动冲击的上限）
    gc_p = complex(KP)
    i_ponly = track(gc_p, W0, IM, VM, 0.0)
    kv("Ponly_noFF_Ipeak_A", abs(i_ponly))
    kv("Ponly_noFF_phase_deg", amp_phase(i_ponly, IM)[1])
    for got, ref, name in (
        (pi_pk, abs(i_pi[1]), "PI"),
        (q_pk, abs(i_q[1]), "QPR-FF"),
        (n_pk, abs(i_n10[1]), "QPR-noFF"),
        (q5_pk, abs(i_q5[1]), "QPR-FF-5A"),
        (n5_pk, abs(i_n5[1]), "QPR-noFF-5A"),
    ):
        expect(abs(got - ref) / ref < 5e-4, f"{name} RK4 amplitude vs phasor {got} vs {ref}")
    expect(abs(pi_ph - pi_phase) < 0.05, "PI phase RK4")
    expect(abs(q_ph - qpr_phase) < 0.05, "QPR phase RK4")
    expect(abs(n_ph - amp_phase(i_n10[1], IM)[1]) < 0.05, "noFF phase RK4")
    expect(no_min < -2.5 * ff_max0, "feedforward does not cut the startup peak")
    expect(abs(n_pk / IM - 1.0) > 0.08, "no-FF steady error too small to teach")
    expect(sat_ff == 0 and sat_pi == 0, "unexpected saturation with feedforward")

    # ---------- 3. 谐波 ----------
    print("[distorted grid, fundamental-only feedforward, Iref = 10 A]")
    i_h0, _, _ = qpr_phasor(F0, IREF, "fund", hs=(), distort=True)
    i_hc, _, _ = qpr_phasor(F0, IREF, "fund", hs=HS, krh=KR_H, distort=True)
    thd0 = thd_from_phasors(i_h0)
    thdc = thd_from_phasors(i_hc)
    kv("THD_QPR_pct", thd0)
    kv("THD_HC_pct", thdc)
    kv("I1_QPR_rms_A", abs(i_h0[1]) / math.sqrt(2.0))
    kv("I1_HC_rms_A", abs(i_hc[1]) / math.sqrt(2.0))
    print("   h    Vh_pct   I_QPR_Arms   I_QPR_pct   I_HC_Arms   I_HC_pct")
    ih0_rms, ihc_rms = {}, {}
    for h in HS:
        a0 = abs(i_h0[h]) / math.sqrt(2.0)
        ac = abs(i_hc[h]) / math.sqrt(2.0)
        ih0_rms[h] = a0
        ihc_rms[h] = ac
        p0 = abs(i_h0[h]) / abs(i_h0[1]) * 100.0
        pc = abs(i_hc[h]) / abs(i_hc[1]) * 100.0
        print(f"  {h:3d}  {HARM_FRAC[h] * 100:8.2f}  {a0:11.6f}  {p0:10.4f}  {ac:10.6f}  {pc:9.4f}")
        kv(f"I{h}_QPR_Arms", a0)
        kv(f"I{h}_HC_Arms", ac)
        kv(f"I{h}_QPR_pct", p0)
        kv(f"I{h}_HC_pct", pc)
    # 增益：基波谐振器在 3/5/7 次的尾巴，以及加上 HC 之后
    for h in HS:
        w = h * W0
        g0 = controller_gc(w, WC, KR, (), 0.0, False)
        gc = controller_gc(w, WC, KR, HS, KR_H, False)
        kv(f"Gc_mag_h{h}_QPR", abs(g0))
        kv(f"Gc_mag_h{h}_HC", abs(gc))
    t_h, i_h0_t, v_h0, sat_h0, _ = rk4(
        F0, IREF, "fund", True, "qpr", WC, KR, (), KR_H, False, 1.0, DT)
    t_c, i_hc_t, v_hc, sat_hc, _ = rk4(
        F0, IREF, "fund", True, "qpr", WC, KR, HS, KR_H, False, 1.0, DT)
    rms0 = fft_rms(i_h0_t[-NPER:])
    rmsc = fft_rms(i_hc_t[-NPER:])
    kv("td_THD40_QPR_pct", thd_rms(rms0, 40))
    kv("td_THD40_HC_pct", thd_rms(rmsc, 40))
    for h in (1,) + HS:
        rel0 = abs(rms0[h] - abs(i_h0[h]) / math.sqrt(2.0)) / (abs(i_h0[h]) / math.sqrt(2.0))
        relc = abs(rmsc[h] - abs(i_hc[h]) / math.sqrt(2.0)) / max(abs(i_hc[h]) / math.sqrt(2.0), 1e-6)
        kv(f"td_I{h}_QPR_rel", rel0, ".6e")
        kv(f"td_I{h}_HC_rel", relc, ".6e")
        tol = 5e-4 if h == 1 or abs(i_h0[h]) > 0.05 * IM else 2e-3
        expect(rel0 < tol, f"harmonic QPR h={h} FFT vs phasor")
        expect(relc < 5e-3 or abs(rmsc[h] - abs(i_hc[h]) / math.sqrt(2.0)) < 2e-4,
               f"harmonic HC h={h} FFT vs phasor")
    kv("sat_steps_QPR_harm", float(sat_h0), ".0f")
    kv("sat_steps_HC", float(sat_hc), ".0f")
    kv("HC_vcmd_peak_V", float(np.max(np.abs(v_hc))))
    kv("QPR_harm_vcmd_peak_V", float(np.max(np.abs(v_h0))))
    tail = t_c >= 0.2
    kv("HC_vcmd_peak_after_0.2s_V", float(np.max(np.abs(v_hc[tail]))))
    expect(thd0 > 5.0 and thdc < 5.0 and thdc < thd0 / 10.0, "THD comparison")
    expect(sat_h0 == 0, "fundamental QPR saturated on the distorted grid")
    expect(float(np.max(np.abs(v_hc[tail]))) < VDC - 1.0, "HC still saturated after 0.2 s")

    # ---------- 4. ωc 与频率偏移 ----------
    print("[wc sweep, full feedforward, phasor; wc = 0 is ideal PR]")
    print("   wc    |Gc|50     e50%      ph50    |Gc|49.5   e49.5%    ph49.5   |Gc|50.5   e50.5%    ph50.5    PM_deg")
    rows = []
    for wc in WC_LIST:
        ideal = wc == 0.0
        cells = [wc]
        for f in (50.0, 49.5, 50.5):
            gc = controller_gc(2.0 * math.pi * f, wc if not ideal else 0.0, KR, (), 0.0, ideal)
            ih, _, _ = qpr_phasor(f, IREF, "full", wc=wc if not ideal else 0.0, ideal=ideal)
            ratio, phase = amp_phase(ih[1], IM)
            gmag = abs(gc) if np.isfinite(gc) else math.inf
            cells.extend((gmag, (ratio - 1.0) * 100.0, phase))
        pm = phase_margin(wc if not ideal else 0.0, (), 0.0, ideal=ideal)
        pm_min = min(p for _, p in pm)
        fc = pm[0][0]
        cells.extend((fc, pm_min))
        rows.append(cells)
        gtxt = "      Inf" if math.isinf(cells[1]) else f"{cells[1]:9.3f}"
        print("  %5.1f  %s  %+8.4f  %+8.4f  %9.3f  %+8.4f  %+8.4f  %9.3f  %+8.4f  %+8.4f  %7.3f" % (
            wc, gtxt, cells[2], cells[3], cells[4], cells[5], cells[6], cells[7], cells[8], cells[9], pm_min))
        kv(f"wc{wc:g}_e50_pct", cells[2])
        kv(f"wc{wc:g}_e495_pct", cells[5])
        kv(f"wc{wc:g}_e505_pct", cells[8])
        kv(f"wc{wc:g}_PM_deg", pm_min)
        kv(f"wc{wc:g}_fc_Hz", fc)
    # 50 Hz 上所有 ωc>0 的误差相同（增益都是 Kp+Kr）
    e50s = [r[2] for r in rows if r[0] > 0]
    expect(max(e50s) - min(e50s) < 1e-9, "50 Hz error depends on wc")
    # 49.5 Hz：ωc 越小误差越大；理想 PR 比 ωc=10 差
    def e495(wc):
        return next(r[5] for r in rows if r[0] == wc)
    expect(abs(e495(1.0)) > abs(e495(10.0)) > abs(e495(100.0)), "wc tradeoff at 49.5 Hz")
    expect(abs(e495(0.0)) > abs(e495(10.0)), "ideal PR worse than wc=10 at 49.5 Hz")
    expect(abs(next(r[2] for r in rows if r[0] == 0.0)) < 1e-9, "ideal PR not perfect at 50 Hz")
    pm_nom = next(r[11] for r in rows if r[0] == WC)
    pm_wide = next(r[11] for r in rows if r[0] == 100.0)
    expect(45.0 < pm_nom < 70.0, f"nominal PM {pm_nom}")
    expect(pm_wide < 30.0, "large wc should cost phase margin")

    # 带 HC 的相位裕度与极点
    pm_hc = phase_margin(WC, HS, KR_H, False)
    pm_hc_min = min(p for _, p in pm_hc)
    print("[phase margin with HC 3/5/7, downward gain crossings]")
    for fc, pmv in pm_hc:
        print(f"  fc_Hz = {fc:9.3f}    PM_deg = {pmv:8.3f}")
    kv("PM_HC_min_deg", pm_hc_min)
    poles = closed_loop_poles(WC, (), 0.0, False)
    poles_hc = closed_loop_poles(WC, HS, KR_H, False)
    poles_id = closed_loop_poles(0.0, (), 0.0, True)
    kv("pole_QPR_slowest_real", float(np.max(poles.real)))
    kv("pole_HC_slowest_real", float(np.max(poles_hc.real)))
    kv("pole_ideal_slowest_real", float(np.max(poles_id.real)))
    expect(float(np.max(poles.real)) < -1.0, "QPR unstable")
    expect(float(np.max(poles_hc.real)) < -1.0, "QPR+HC unstable")
    expect(pm_hc_min > 15.0, "HC phase margin too small")

    # 频率偏移的时域核对：从解析初值走两个周期，以及从零状态看收敛
    print("[frequency offset time domain]")
    for wc, ideal, dur in ((10.0, False, 1.2), (1.0, False, None), (0.0, True, 1.2)):
        f = 49.5
        if dur is None:
            p = closed_loop_poles(wc, (), 0.0, False)
            sigma = max(1.0, -float(np.max(p.real)))
            dur = min(12.0, max(2.0, 8.0 / sigma))
        nper = 1000
        dt = 1.0 / (f * nper)
        x0, i_ref_ph, _ = steady_ic(f, IREF, "full", wc, KR, (), 0.0, ideal, False)
        t_hold, i_hold, _, _, _ = rk4(
            f, IREF, "full", False, "qpr", wc, KR, (), 0.0, ideal, 2.0 / f, dt, x0=x0)
        wave = expected_wave(t_hold, i_ref_ph, f)
        hold_err = float(np.max(np.abs(i_hold - wave)))
        t_tr, i_tr, _, _, _ = rk4(
            f, IREF, "full", False, "qpr", wc, KR, (), 0.0, ideal, dur, dt)
        pk, ph = last_cycle_fit(t_tr, i_tr, f, dur - 1.0 / f)
        ratio_ss = abs(i_ref_ph[1]) / IM
        phase_ss = amp_phase(i_ref_ph[1], IM)[1]
        t_set = settling_time(t_tr, i_tr, f, ratio_ss, IM)
        tag = "ideal" if ideal else f"wc{wc:g}"
        kv(f"{tag}_49.5_hold_max_err_A", hold_err, ".6e")
        kv(f"{tag}_49.5_td_ratio", pk / IM)
        kv(f"{tag}_49.5_td_phase_deg", ph)
        kv(f"{tag}_49.5_phasor_ratio", ratio_ss)
        kv(f"{tag}_49.5_settle_s", t_set)
        expect(hold_err < 1e-3, f"{tag} steady IC is not an equilibrium ({hold_err})")
        expect(abs(pk / IM - ratio_ss) < 5e-4, f"{tag} transient did not reach phasor")
        expect(abs(ph - phase_ss) < 0.05, f"{tag} phase")
        expect(t_set == t_set and t_set < dur, f"{tag} did not settle")  # nan check

    # 其余 ωc：只核对平衡点（两个周期）
    for wc in (2.0, 5.0, 30.0, 100.0):
        f = 49.5
        dt = 1.0 / (f * 1000)
        x0, i_ref_ph, _ = steady_ic(f, IREF, "full", wc, KR, (), 0.0, False, False)
        t_hold, i_hold, _, _, _ = rk4(
            f, IREF, "full", False, "qpr", wc, KR, (), 0.0, False, 2.0 / f, dt, x0=x0)
        hold_err = float(np.max(np.abs(i_hold - expected_wave(t_hold, i_ref_ph, f))))
        kv(f"wc{wc:g}_49.5_hold_max_err_A", hold_err, ".6e")
        expect(hold_err < 1e-3, f"wc={wc} IC equilibrium")

    # 50 Hz 理想 PR 平衡点
    x0, i_ref_ph, _ = steady_ic(F0, IREF, "full", 0.0, KR, (), 0.0, True, False)
    t_hold, i_hold, _, _, _ = rk4(
        F0, IREF, "full", False, "qpr", 0.0, KR, (), 0.0, True, 2.0 / F0, DT, x0=x0)
    hold_err = float(np.max(np.abs(i_hold - expected_wave(t_hold, i_ref_ph, F0))))
    kv("ideal_50_hold_max_err_A", hold_err, ".6e")
    expect(hold_err < 1e-3, "ideal PR at 50 Hz IC")
    expect(abs(abs(i_ref_ph[1]) - IM) / IM < 1e-9, "ideal 50 Hz current")

    # ---------- 前馈延时一个开关周期 ----------
    print("[feedforward delayed by 1/fsw, phasor + RK4]")
    i_d, _, _ = qpr_phasor(F0, IREF, "delay")
    d_ratio, d_phase = amp_phase(i_d[1], IM)
    kv("delayFF_ratio", d_ratio)
    kv("delayFF_phase_deg", d_phase)
    kv("delayFF_Ipeak_A", abs(i_d[1]))
    kv("delayFF_err_peak_A", abs(IM - i_d[1]))
    t_d, i_d_t, _, _, _ = rk4(F0, IREF, "delay", False, "qpr", WC, KR, (), 0.0, False, 1.0, DT)
    d_pk, d_ph = last_cycle_fit(t_d, i_d_t, F0, 1.0 - 1.0 / F0)
    kv("td_delayFF_Ipeak_A", d_pk)
    kv("td_delayFF_phase_deg", d_ph)
    kv("td_delayFF_vs_phasor_rel", abs(d_pk - abs(i_d[1])) / abs(i_d[1]), ".6e")
    expect(abs(d_pk - abs(i_d[1])) / abs(i_d[1]) < 5e-4, "delayed FF RK4")
    expect(abs(d_ph - d_phase) < 0.05, "delayed FF phase")

    # ---------- 5. 开关模型 ----------
    print("[unipolar double-frequency SPWM vs average model, steady QPR + full FF]")
    x0, i_ref_ph, _ = steady_ic(F0, IREF, "full", WC, KR, (), 0.0, False, False)
    dt_sw = 1.0e-6
    t_sw_end = 4.0 / F0
    t_sw, i_sw, v_sw, sat_sw = rk4_pwm_exact(F0, IREF, "full", t_sw_end, dt_sw, x0)
    t_av, i_av, v_av, sat_av, _ = rk4(
        F0, IREF, "full", False, "qpr", WC, KR, (), 0.0, False, t_sw_end, dt_sw,
        use_pwm=False, x0=x0)
    # 最后两个周期
    n2 = int(round(2.0 / (F0 * dt_sw)))
    sw_pk, sw_ph = fit_cos(t_sw[-n2:], i_sw[-n2:], F0)
    av_pk, av_ph = fit_cos(t_av[-n2:], i_av[-n2:], F0)
    i_fund = sw_pk * np.cos(W0 * t_sw[-n2:] + math.radians(sw_ph))
    rip = i_sw[-n2:] - i_fund
    rip_pp = float(rip.max() - rip.min())
    # 按载波周期去掉基波斜率后的峰峰，对照公式
    ns = int(round(1.0 / (FSW * dt_sw)))
    pps, hats, mids = [], [], []
    seg_i = i_sw[-n2:]
    seg_v = v_sw[-n2:]
    for k in range(0, n2 - ns, ns):
        raw = seg_i[k:k + ns]
        coef = np.polyfit(np.arange(ns), raw, 1)
        detr = raw - np.polyval(coef, np.arange(ns))
        m = seg_v[k + ns // 2] / VDC
        hat = ripple_pp_formula(m)
        if hat > 0.4:
            pps.append(float(detr.max() - detr.min()))
            hats.append(hat)
            mids.append(abs(m))
    pps = np.array(pps)
    hats = np.array(hats)
    rel = np.abs(pps - hats) / hats
    kv("sw_Ipeak_A", sw_pk)
    kv("av_Ipeak_A", av_pk)
    kv("sw_phase_deg", sw_ph)
    kv("av_phase_deg", av_ph)
    kv("sw_vs_av_Ipeak_rel", abs(sw_pk - av_pk) / av_pk, ".6e")
    kv("sw_vs_phasor_rel", abs(sw_pk - abs(i_q[1])) / abs(i_q[1]), ".6e")
    kv("ripple_pp_global_A", rip_pp)
    kv("ripple_pp_local_max_A", float(pps.max()))
    kv("ripple_pp_formula_at_samples_max_A", float(hats.max()))
    kv("ripple_local_vs_formula_med_rel", float(np.median(rel)), ".6e")
    kv("ripple_local_vs_formula_max_rel", float(rel.max()), ".6e")
    # 低次与含开关次的 THD（两个周期，50 Hz 的 h 次在 2h 号仓）
    def thd_2cyc(y, hmax):
        n = len(y)
        spec = np.fft.rfft(y) / n
        df = 1.0 / (n * dt_sw)
        def rms_h(h):
            k = int(round((h * F0) / df))
            return float(abs(spec[k]) * 2.0 / math.sqrt(2.0))
        i1 = rms_h(1)
        acc = sum(rms_h(h) ** 2 for h in range(2, hmax + 1))
        return math.sqrt(acc) / i1 * 100.0, i1, spec, df
    thd40_sw, i1rms_sw, spec_sw, df_sw = thd_2cyc(i_sw[-n2:], 40)
    thd50_sw, _, _, _ = thd_2cyc(i_sw[-n2:], 50)
    thd400_sw, _, _, _ = thd_2cyc(i_sw[-n2:], 450)
    thd40_av, _, _, _ = thd_2cyc(i_av[-n2:], 40)
    thd50_av, _, _, _ = thd_2cyc(i_av[-n2:], 50)
    # 最大高频谱线
    mag = np.abs(spec_sw) * 2.0 / math.sqrt(2.0)
    kmin = int(round(1000.0 / df_sw))
    kmax = int(np.argmax(mag[kmin:])) + kmin
    kv("THD40_sw_pct", thd40_sw)
    kv("THD50_sw_pct", thd50_sw)
    kv("THD40_av_pct", thd40_av)
    kv("THD50_av_pct", thd50_av)
    kv("THD_to_450_sw_pct", thd400_sw)
    kv("sw_largest_hf_Hz", kmax * df_sw)
    kv("sw_largest_hf_Arms", float(mag[kmax]))
    kv("sat_steps_sw", float(sat_sw), ".0f")
    kv("sat_steps_av_fast", float(sat_av), ".0f")
    # 纹波最大的载波周期，供作图定位（落在最后两个周期里）
    k_local = int(np.argmax(pps))
    k_rip = (len(t_sw) - n2) + k_local * ns
    expect(abs(sw_pk - av_pk) / av_pk < 2e-3, "switching fundamental vs average")
    expect(abs(sw_ph - av_ph) < 0.2, "switching phase vs average")
    expect(thd40_av < 0.02 and thd40_sw < 0.15, "low-order THD not small")
    expect(abs(thd40_sw - thd40_av) < 0.15, "low-order THD average vs switching")
    expect(thd50_sw < 0.2 and abs(thd50_sw - thd50_av) < 0.2, "THD to 50th")
    expect(thd400_sw > 1.0, "switching THD should include the 20 kHz group")
    expect(abs(kmax * df_sw - 2.0 * FSW) < 150.0, "ripple spectrum not at 2*fsw")
    # 载波周期上的线性去趋势会吃掉一部分三角纹波，逐周期相对误差大约 7%；
    # 全局峰峰（减去基波）应接近公式在 m = 0.5 时的 1.25 A。
    expect(float(np.median(rel)) < 0.10, "local ripple vs formula")
    expect(float(rel.max()) < 0.20, "local ripple outlier")
    expect(abs(rip_pp - VDC / (8.0 * FSW * L)) / (VDC / (8.0 * FSW * L)) < 0.05, "global ripple pp")
    expect(sat_sw == 0, "switching run saturated")

    # 作图用的 ωc 密网格（解析）
    wc_grid = np.logspace(math.log10(0.8), 2.0, 80)
    e50, e495, e505, pm_grid = [], [], [], []
    for wc in wc_grid:
        for f, bucket in ((50.0, e50), (49.5, e495), (50.5, e505)):
            ih, _, _ = qpr_phasor(f, IREF, "full", wc=float(wc))
            bucket.append((abs(ih[1]) / IM - 1.0) * 100.0)
        pm_grid.append(min(p for _, p in phase_margin(float(wc), (), 0.0)))
    ideal_e495 = e495_val = next(r[5] for r in rows if r[0] == 0.0)

    if fails:
        print("[checks] FAIL")
        for msg in fails:
            print(" ", msg)
        return 1

    print("[checks] all passed")
    plot_all({
        "t_pi": t_pi, "i_pi": i_pi_t, "i_qpr": i_ff,
        "pi_ratio": pi_ratio, "pi_phase": pi_phase,
        "qpr_ratio": qpr_ratio, "qpr_phase": qpr_phase,
        "t_ff": t_ff, "i_ff": i_ff, "i_no": i_no,
        "no_min": no_min, "ff_max0": ff_max0,
        "t_h": t_h, "i_h0": i_h0_t, "i_hc": i_hc_t,
        "thd0": thd0, "thdc": thdc, "ih0": ih0_rms, "ihc": ihc_rms,
        "wc_grid": wc_grid, "e50": e50, "e495": e495, "e505": e505, "pm_grid": pm_grid,
        "ideal_e495": ideal_e495, "pm_nom": pm_nom,
        "t_sw": t_sw, "i_sw": i_sw, "i_av": i_av, "k_rip": k_rip,
        "rip_pp": rip_pp, "thd40_sw": thd40_sw, "thd40_av": thd40_av,
    })
    return 0


if __name__ == "__main__":
    sys.exit(main())
