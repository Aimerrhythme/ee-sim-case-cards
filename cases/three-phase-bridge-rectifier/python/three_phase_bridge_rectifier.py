#!/usr/bin/env python3
"""三相桥式全控整流（教学演示）。

六只理想晶闸管，三相电源相电压有效值 U2，直流侧串联 R、L 和反电势 E
（电动机惯例：E > 0 表示反电势与整流电流相反）。电源电感取 0，没有换相重叠。

相电压::

    ua = √2 U2 sin(ωt)
    ub = √2 U2 sin(ωt − 120°)
    uc = √2 U2 sin(ωt + 120°)

α = 0 的起点是自然换相点（相电压过零之后 30°）。触发顺序 VT1→VT2→…→VT6，
间隔 60°。电流连续时，直流平均电压是

    Ud = (3√6 / π) U2 cos α ≈ 2.34 U2 cos α

纯电阻、α > 60° 电流断续::

    Ud = (3√6 / π) U2 [1 + cos(60° + α)]

宽脉冲 120°（或双脉冲）才能从零电流启动。脚本按段用 RL 电路的精确解，
不把教材公式写进积分器；公式只用来对照。

用法（仓库根目录）::

    python cases/three-phase-bridge-rectifier/python/three_phase_bridge_rectifier.py

无图形界面时只保存图片、不弹窗。依赖见 requirements.txt。
"""

from __future__ import annotations

import math
import os
import sys
from dataclasses import dataclass
from pathlib import Path

if not os.environ.get("DISPLAY") and not os.environ.get("WAYLAND_DISPLAY"):
    import matplotlib

    matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager

U2 = 220.0  # V，相电压有效值。课堂取值，不是某条馈线的实测
F_AC = 50.0  # Hz
R_LOAD = 10.0  # Ω
L_MAIN = 0.1  # H，大电感，α ≤ 60° 电流连续且几乎平直
L_SMALL = 0.005  # H，同一触发角下把电流打成断续
E_MOTOR = 400.0  # V，电动机反电势（连续 / 断续对照）
E_HOLD90 = -50.0  # V，α = 90° 时用来维持正向连续电流
E_INV = -300.0  # V，α = 120° 有源逆变，|E| > |Ud|
ALPHAS_MAIN = (0.0, 30.0, 60.0, 90.0)  # °
ALPHAS_R = (0.0, 30.0, 60.0, 90.0, 120.0)
PULSE_NARROW_DEG = 10.0
DT_START = 1e-5  # s，启动校核的步长
T_START = 0.4  # s
N_TRAP = 720  # 每个导通片段上梯形积分的分段数（有效值）
I_EPS = 1e-9  # A，低于此视为电流已经到 0

OMEGA = 2.0 * math.pi * F_AC
SQRT2 = math.sqrt(2.0)
SQRT3 = math.sqrt(3.0)
SQRT6 = math.sqrt(6.0)
K_EXACT = 3.0 * SQRT6 / math.pi  # 2.339090…，教材里的 2.34
K_CLASS = 2.34
UM_LL = SQRT6 * U2  # 线电压峰值
PERIOD = 1.0 / F_AC
SEG_ANGLE = math.pi / 3.0
SEG_DT = SEG_ANGLE / OMEGA  # 60°，1/300 s

# 段号 k = 0..5 的导通对（上管相、下管相）。相号 0=A，1=B，2=C。
# k=0 VT1+VT6（A 上、B 下），之后每次换一只，顺序 VT1…VT6。
PAIRS = ((0, 1), (0, 2), (1, 2), (1, 0), (2, 0), (2, 1))
PHASE_ANG = (0.0, -2.0 * math.pi / 3.0, 2.0 * math.pi / 3.0)


@dataclass
class Piece:
    t0: float
    t1: float
    on: bool
    up: int
    lo: int
    S: float
    C: float
    As: float
    Ac: float
    Ad: float
    ih: float
    tref: float
    tau: float
    u_off: float
    L: float
    resistive: bool


def ud_theory(alpha_deg: float, resistive: bool) -> float:
    """教材公式。2.34 的精确值是 3√6/π。

    电阻负载在 60°<α<120° 用断续式；α≥120° 触发时线电压已经不为正，平均电压是 0。
    """
    a = math.radians(alpha_deg)
    if resistive and a >= 2.0 * math.pi / 3.0 - 1e-15:
        return 0.0
    if resistive and a > math.pi / 3.0 + 1e-15:
        return K_EXACT * U2 * (1.0 + math.cos(math.pi / 3.0 + a))
    return K_EXACT * U2 * math.cos(a)


def ud_class(alpha_deg: float, resistive: bool) -> float:
    a = math.radians(alpha_deg)
    if resistive and a >= 2.0 * math.pi / 3.0 - 1e-15:
        return 0.0
    if resistive and a > math.pi / 3.0 + 1e-15:
        return K_CLASS * U2 * (1.0 + math.cos(math.pi / 3.0 + a))
    return K_CLASS * U2 * math.cos(a)


def pair_sc(up: int, lo: int) -> tuple[float, float]:
    """ud = S sin(ωt) + C cos(ωt)，来自两相电压之差。"""
    phu = PHASE_ANG[up]
    phl = PHASE_ANG[lo]
    s = SQRT2 * U2 * (math.cos(phu) - math.cos(phl))
    c = SQRT2 * U2 * (math.sin(phu) - math.sin(phl))
    return s, c


def ud_line(sc: tuple[float, float], t: float) -> float:
    s, c = sc
    return s * math.sin(OMEGA * t) + c * math.cos(OMEGA * t)


def particular(s: float, c: float, e_back: float, inductance: float) -> tuple[float, float, float]:
    w_l = OMEGA * inductance
    den = R_LOAD * R_LOAD + w_l * w_l
    a_s = (R_LOAD * s + w_l * c) / den
    a_c = (R_LOAD * c - w_l * s) / den
    a_d = -e_back / R_LOAD
    return a_s, a_c, a_d


def i_of(piece: Piece, t: float) -> float:
    if not piece.on:
        return 0.0
    if piece.resistive:
        return max(ud_line((piece.S, piece.C), t) - piece.u_off, 0.0) / R_LOAD
    dt = t - piece.tref
    # 欠阻尼以外的指数在段尾会下溢成 0，这正是暂态已经结束。
    decay = math.exp(-dt / piece.tau) if piece.tau > 0.0 else 0.0
    return (
        piece.ih * decay
        + piece.As * math.sin(OMEGA * t)
        + piece.Ac * math.cos(OMEGA * t)
        + piece.Ad
    )


def ud_of(piece: Piece, t: float) -> float:
    if not piece.on:
        return piece.u_off
    return ud_line((piece.S, piece.C), t)


def sin_extent(t0: float, t1: float, s: float, c: float) -> tuple[float, float]:
    """线段电压在 [t0, t1] 上的最大、最小。ud = A sin(ωt+φ)。"""
    amp = math.hypot(s, c)
    if amp < 1e-15 or t1 <= t0:
        return 0.0, 0.0
    phi = math.atan2(c, s)
    a0 = OMEGA * t0 + phi
    a1 = OMEGA * t1 + phi
    mx = max(math.sin(a0), math.sin(a1))
    mn = min(math.sin(a0), math.sin(a1))
    two_pi = 2.0 * math.pi
    for base in (0.5 * math.pi, 1.5 * math.pi):
        n = math.ceil((a0 - base) / two_pi - 1e-14)
        ang = base + two_pi * n
        if ang <= a1 + 1e-12:
            val = math.sin(ang)
            mx = max(mx, val)
            mn = min(mn, val)
    return amp * mx, amp * mn


def upward_crossings(t0: float, t1: float, s: float, c: float, level: float) -> list[float]:
    """ud = level 且由下向上的根，开区间 (t0, t1]。"""
    amp = math.hypot(s, c)
    if amp < 1e-15 or t1 <= t0:
        return []
    if level >= amp - 1e-12:
        return []
    if level <= -amp + 1e-12:
        return []
    phi = math.atan2(c, s)
    delta = math.asin(level / amp)
    roots = []
    two_pi = 2.0 * math.pi
    # sin(ωt+φ) = level/amp 的两族解。向上穿过：余弦为正，即角度在第四、第一象限，
    # 对应 δ（asin 的主值在 -π/2..π/2），而不是 π−δ。
    base = delta - phi
    n = math.ceil((OMEGA * t0 - base) / two_pi - 1e-14)
    for _ in range(4):
        ang = base + two_pi * n
        t = ang / OMEGA
        n += 1
        if t <= t0 + 1e-14:
            continue
        if t > t1 + 1e-12:
            break
        # 确认是向上：d/dt sin(ωt+φ) = ω cos > 0
        if math.cos(OMEGA * t + phi) > 0.0:
            roots.append(min(t, t1))
    return roots


def make_on_piece(
    t0: float,
    t1: float,
    i0: float,
    up: int,
    lo: int,
    s: float,
    c: float,
    e_back: float,
    inductance: float,
) -> Piece:
    if inductance <= 0.0:
        return Piece(
            t0, t1, True, up, lo, s, c, 0.0, 0.0, 0.0, 0.0, t0, 0.0, e_back, 0.0, True
        )
    a_s, a_c, a_d = particular(s, c, e_back, inductance)
    tau = inductance / R_LOAD
    ih = i0 - a_s * math.sin(OMEGA * t0) - a_c * math.cos(OMEGA * t0) - a_d
    return Piece(
        t0, t1, True, up, lo, s, c, a_s, a_c, a_d, ih, t0, tau, e_back, inductance, False
    )


def make_off_piece(
    t0: float, t1: float, up: int, lo: int, e_back: float, inductance: float
) -> Piece:
    return Piece(
        t0,
        t1,
        False,
        up,
        lo,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        t0,
        0.0,
        e_back,
        inductance,
        inductance <= 0.0,
    )


def first_current_zero(piece: Piece, t1: float) -> float | None:
    """电流第一次落到 0 的时刻。到不了就返回 None。"""
    if t1 <= piece.t0 + 1e-15:
        return None
    n = 80
    step = (t1 - piece.t0) / n
    prev_t = piece.t0
    prev_i = i_of(piece, piece.t0)
    if prev_i < -I_EPS:
        return piece.t0
    hit = None
    for j in range(1, n + 1):
        t = piece.t0 + j * step
        cur = i_of(piece, t)
        if cur < -I_EPS:
            hit = (prev_t, t)
            break
        prev_t, prev_i = t, cur
    if hit is None:
        return None
    lo, hi = hit
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if i_of(piece, mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def evolve_resistive(
    t0: float,
    t1: float,
    up: int,
    lo: int,
    e_back: float,
) -> tuple[list[Piece], float]:
    """L = 0：线电压高于 E 的区间导通，i = (ud − E) / R，关断时负载电压等于 E。"""
    s, c = pair_sc(up, lo)
    amp = math.hypot(s, c)
    phi = math.atan2(c, s) if amp > 0.0 else 0.0
    marks = [t0, t1]
    if amp > 1e-12 and abs(e_back) < amp - 1e-12:
        delta = math.asin(max(-1.0, min(1.0, e_back / amp)))
        two_pi = 2.0 * math.pi
        for base in (delta - phi, math.pi - delta - phi):
            n0 = math.floor((OMEGA * t0 - base) / two_pi) - 1
            for n in range(n0, n0 + 6):
                tt = (base + two_pi * n) / OMEGA
                if t0 + 1e-12 < tt < t1 - 1e-12:
                    marks.append(tt)
    marks.sort()
    pieces: list[Piece] = []
    uniq = [marks[0]]
    for tt in marks[1:]:
        if tt - uniq[-1] > 1e-12:
            uniq.append(tt)
    for a, b in zip(uniq, uniq[1:]):
        if ud_line((s, c), 0.5 * (a + b)) > e_back:
            pieces.append(make_on_piece(a, b, 0.0, up, lo, s, c, e_back, 0.0))
        else:
            pieces.append(make_off_piece(a, b, up, lo, e_back, 0.0))
    return pieces, 0.0


def evolve_segment(
    t0: float,
    t1: float,
    i0: float,
    up: int,
    lo: int,
    e_back: float,
    inductance: float,
) -> tuple[list[Piece], float]:
    """一段 60° 里，门极按宽脉冲一直有效。电流到 0 就关断，线电压再次高于 E 才重开。"""
    if inductance <= 0.0:
        return evolve_resistive(t0, t1, up, lo, e_back)
    s, c = pair_sc(up, lo)
    pieces: list[Piece] = []
    t = t0
    cur = i0 if i0 > I_EPS else 0.0
    guard = 0
    while t < t1 - 1e-12:
        guard += 1
        if guard > 8:
            raise RuntimeError("一段 60° 里通断次数异常，模型没有前进。")
        u_now = ud_line((s, c), t)
        if cur > I_EPS or u_now > e_back + 1e-9:
            probe = make_on_piece(t, t1, cur, up, lo, s, c, e_back, inductance)
            tz = first_current_zero(probe, t1)
            if tz is None or tz >= t1 - 1e-12:
                pieces.append(probe)
                return pieces, max(i_of(probe, t1), 0.0)
            on = make_on_piece(t, tz, cur, up, lo, s, c, e_back, inductance)
            pieces.append(on)
            t = tz
            cur = 0.0
            continue
        crosses = upward_crossings(t, t1, s, c, e_back)
        if not crosses:
            pieces.append(make_off_piece(t, t1, up, lo, e_back, inductance))
            return pieces, 0.0
        t_on = crosses[0]
        if t_on <= t + 1e-12:
            # 起点就在交点上，直接导通，避免零长度片段。
            cur = 0.0
            t = t + 1e-12
            continue
        pieces.append(make_off_piece(t, t_on, up, lo, e_back, inductance))
        t = t_on
        cur = 0.0
    return pieces, cur


def run_bridge(alpha_deg: float, inductance: float, e_back: float) -> dict[str, float | list[Piece]]:
    """从零电流积到稳态，返回最后两个工频周期的片段和读数。"""
    alpha = math.radians(alpha_deg)
    if inductance > 0.0:
        n_pre = max(12, int(math.ceil(12.0 * (inductance / R_LOAD) / PERIOD)) + 2)
    else:
        n_pre = 2
    n_rec = 2
    i_state = 0.0
    recorded: list[Piece] = []
    for cycle in range(n_pre + n_rec):
        for k in range(6):
            ang0 = math.pi / 6.0 + alpha + k * SEG_ANGLE + 2.0 * math.pi * cycle
            t0 = ang0 / OMEGA
            t1 = t0 + SEG_DT
            up, lo = PAIRS[k]
            pieces, i_state = evolve_segment(t0, t1, i_state, up, lo, e_back, inductance)
            if cycle >= n_pre:
                recorded.extend(pieces)
    if not recorded:
        raise RuntimeError("没有记录到稳态片段。")
    t_win0 = recorded[0].t0
    t_win1 = recorded[-1].t1
    span = t_win1 - t_win0
    if abs(span - n_rec * PERIOD) > 1e-9:
        raise RuntimeError(f"记录窗口不是整数个周期：{span}")

    int_u = 0.0
    int_i = 0.0
    int_i2_vt = 0.0
    int_i2_a = 0.0
    on_vt = 0.0
    on_a_pos = 0.0
    on_a_neg = 0.0
    off_time = 0.0
    i_min = 1e300
    i_max = -1e300
    u_min = 1e300
    u_max = -1e300
    n_on_pieces = 0
    for piece in recorded:
        dur = piece.t1 - piece.t0
        if not piece.on:
            int_u += piece.u_off * dur
            off_time += dur
            u_min = min(u_min, piece.u_off)
            u_max = max(u_max, piece.u_off)
            i_min = min(i_min, 0.0)
            i_max = max(i_max, 0.0)
            continue
        n_on_pieces += 1
        int_u += integ_ud(piece)
        int_i += integ_i(piece)
        umx, umn = sin_extent(piece.t0, piece.t1, piece.S, piece.C)
        u_min = min(u_min, umn)
        u_max = max(u_max, umx)
        imn, imx = current_extent(piece)
        i_min = min(i_min, imn)
        i_max = max(i_max, imx)
        # VT1：共阴极 A 相，上管相号 0。
        if piece.up == 0:
            int_i2_vt += integ_i2(piece)
            on_vt += dur
            int_i2_a += integ_i2(piece)
            on_a_pos += dur
        elif piece.lo == 0:
            int_i2_a += integ_i2(piece)
            on_a_neg += dur
    ud = int_u / span
    idc = int_i / span
    return {
        "pieces": recorded,
        "Ud": ud,
        "Id": idc,
        "i_min": i_min if i_min < 1e299 else 0.0,
        "i_max": i_max if i_max > -1e299 else 0.0,
        "u_min": u_min if u_min < 1e299 else 0.0,
        "u_max": u_max if u_max > -1e299 else 0.0,
        "u_pp": (u_max - u_min) if u_max > -1e299 else 0.0,
        "off_frac": off_time / span,
        # 电压波形没有缺口就算连续。电流只在端点碰到 0（α = 60° 的电阻负载）仍算连续。
        "continuous": off_time <= 1e-9 * span and i_min > -1e-6,
        "Ivt_rms": math.sqrt(int_i2_vt / span),
        "Ia_rms": math.sqrt(int_i2_a / span),
        "vt_deg": on_vt / span * 360.0,
        "a_pos_deg": on_a_pos / span * 360.0,
        "a_neg_deg": on_a_neg / span * 360.0,
        "pulses_per_cycle": n_on_pieces / n_rec,
        "balance": ud - R_LOAD * idc - e_back,
    }


def integ_ud(piece: Piece) -> float:
    w = OMEGA
    s_int = piece.S * (-math.cos(w * piece.t1) + math.cos(w * piece.t0)) / w
    c_int = piece.C * (math.sin(w * piece.t1) - math.sin(w * piece.t0)) / w
    return s_int + c_int


def integ_i(piece: Piece) -> float:
    if piece.resistive:
        # i = (ud − E) / R，E 存在 u_off 里。
        return (integ_ud(piece) - piece.u_off * (piece.t1 - piece.t0)) / R_LOAD
    w = OMEGA
    tau = piece.tau
    e0 = math.exp(-(piece.t0 - piece.tref) / tau)
    e1 = math.exp(-(piece.t1 - piece.tref) / tau)
    int_exp = piece.ih * (-tau) * (e1 - e0)
    int_sin = piece.As * (-math.cos(w * piece.t1) + math.cos(w * piece.t0)) / w
    int_cos = piece.Ac * (math.sin(w * piece.t1) - math.sin(w * piece.t0)) / w
    int_dc = piece.Ad * (piece.t1 - piece.t0)
    return int_exp + int_sin + int_cos + int_dc


def integ_i2(piece: Piece, n: int = N_TRAP) -> float:
    if not piece.on or piece.t1 <= piece.t0:
        return 0.0
    h = (piece.t1 - piece.t0) / n
    acc = 0.0
    prev = i_of(piece, piece.t0)
    for j in range(1, n + 1):
        cur = i_of(piece, piece.t0 + j * h)
        acc += 0.5 * (prev * prev + cur * cur) * h
        prev = cur
    return acc


def current_extent(piece: Piece, n: int = 360) -> tuple[float, float]:
    if not piece.on:
        return 0.0, 0.0
    lo = 1e300
    hi = -1e300
    for j in range(n + 1):
        cur = i_of(piece, piece.t0 + (piece.t1 - piece.t0) * j / n)
        lo = min(lo, cur)
        hi = max(hi, cur)
    return lo, hi


def sample_window(pieces: list[Piece], n_per_cycle: int = 720) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """最后两个周期的 ud、id、ia、i_VT1。段与段之间断开，避免把电压跳变画成斜线。"""
    t0 = pieces[0].t0
    t1 = pieces[-1].t1
    n = int(round((t1 - t0) / PERIOD * n_per_cycle))
    ts = t0 + (np.arange(n) + 0.5) * (t1 - t0) / n
    ud = np.empty(n)
    idc = np.empty(n)
    ia = np.empty(n)
    ivt = np.empty(n)
    # 片段按时间排好，用指针扫。
    p = 0
    for j, t in enumerate(ts):
        while p + 1 < len(pieces) and pieces[p].t1 < t:
            p += 1
        piece = pieces[p]
        ud[j] = ud_of(piece, float(t))
        cur = i_of(piece, float(t))
        idc[j] = cur
        if piece.on and piece.up == 0:
            ia[j] = cur
            ivt[j] = cur
        elif piece.on and piece.lo == 0:
            ia[j] = -cur
            ivt[j] = 0.0
        else:
            ia[j] = 0.0
            ivt[j] = 0.0
    return ts, ud, idc, ia, ivt


def startup_peak(alpha_deg: float, pulse_deg: float, double: bool) -> float:
    """定步长门极模型。窄单脉冲两只管子的门极不重叠，电流保持为 0。"""
    alpha = math.radians(alpha_deg)
    width = math.radians(pulse_deg)
    n = int(round(T_START / DT_START))
    cur = 0.0
    up = -1
    lo = -1
    i_max = 0.0
    fires = [math.pi / 6.0 + alpha + d * SEG_ANGLE for d in range(6)]
    up_dev = (0, 2, 4)  # VT1、VT3、VT5 → 相 A、B、C
    lo_dev = (3, 5, 1)  # VT4、VT6、VT2 → 相 A、B、C
    phase_of_up = (0, 1, 2)
    phase_of_lo = (0, 1, 2)

    def gated(dev: int, theta: float) -> bool:
        lag = (theta - fires[dev]) % (2.0 * math.pi)
        if lag < width:
            return True
        if double:
            # 后一只管子触发时，再给前一只补一个脉冲。
            lag2 = (theta - fires[dev] - SEG_ANGLE) % (2.0 * math.pi)
            if lag2 < width:
                return True
        return False

    for k in range(n):
        t = (k + 1) * DT_START
        theta = OMEGA * t
        v = [
            SQRT2 * U2 * math.sin(theta),
            SQRT2 * U2 * math.sin(theta - 2.0 * math.pi / 3.0),
            SQRT2 * U2 * math.sin(theta + 2.0 * math.pi / 3.0),
        ]
        g_up = [phase_of_up[i] for i, dev in enumerate(up_dev) if gated(dev, theta)]
        g_lo = [phase_of_lo[i] for i, dev in enumerate(lo_dev) if gated(dev, theta)]
        if cur > I_EPS and up >= 0 and lo >= 0:
            if g_up:
                cand = g_up[0]
                if cand != up and v[cand] >= v[up] - 1e-8:
                    up = cand
            if g_lo:
                cand = g_lo[0]
                if cand != lo and v[cand] <= v[lo] + 1e-8:
                    lo = cand
            u = v[up] - v[lo]
            # 定步长精确解：这一小步里把线电压冻结在步末，误差只用于启动校核。
            cur = cur * math.exp(-DT_START * R_LOAD / L_MAIN) + (u / R_LOAD) * (
                1.0 - math.exp(-DT_START * R_LOAD / L_MAIN)
            )
            if cur < 0.0:
                cur = 0.0
                up, lo = -1, -1
        else:
            cur = 0.0
            up, lo = -1, -1
            if g_up and g_lo:
                cand_u, cand_l = g_up[0], g_lo[0]
                if v[cand_u] - v[cand_l] > 0.0:
                    up, lo = cand_u, cand_l
                    u = v[up] - v[lo]
                    cur = (u / R_LOAD) * (1.0 - math.exp(-DT_START * R_LOAD / L_MAIN))
        i_max = max(i_max, cur)
    return i_max


def startup_mean(alpha_deg: float, pulse_deg: float, double: bool) -> float:
    """末两个工频周期的平均电流，用来看双脉冲能不能拉到稳态。"""
    alpha = math.radians(alpha_deg)
    width = math.radians(pulse_deg)
    n = int(round(T_START / DT_START))
    cur = 0.0
    up = -1
    lo = -1
    fires = [math.pi / 6.0 + alpha + d * SEG_ANGLE for d in range(6)]
    up_dev = (0, 2, 4)
    lo_dev = (3, 5, 1)
    acc = 0.0
    count = 0
    t_stat = T_START - 2.0 * PERIOD

    def gated(dev: int, theta: float) -> bool:
        lag = (theta - fires[dev]) % (2.0 * math.pi)
        if lag < width:
            return True
        if double and (theta - fires[dev] - SEG_ANGLE) % (2.0 * math.pi) < width:
            return True
        return False

    for k in range(n):
        t = (k + 1) * DT_START
        theta = OMEGA * t
        v = [
            SQRT2 * U2 * math.sin(theta - 2.0 * math.pi / 3.0 * p) for p in range(3)
        ]
        # sin(theta) for p=0, sin(theta-120) for p=1, sin(theta-240)=sin(theta+120) for p=2.
        # The line above uses -120*p: p=2 → -240° = +120°. Correct.
        g_up = [i for i, dev in enumerate(up_dev) if gated(dev, theta)]
        g_lo = [i for i, dev in enumerate(lo_dev) if gated(dev, theta)]
        if cur > I_EPS and up >= 0 and lo >= 0:
            if g_up and g_up[0] != up and v[g_up[0]] >= v[up] - 1e-8:
                up = g_up[0]
            if g_lo and g_lo[0] != lo and v[g_lo[0]] <= v[lo] + 1e-8:
                lo = g_lo[0]
            u = v[up] - v[lo]
            cur = cur * math.exp(-DT_START / (L_MAIN / R_LOAD)) + (u / R_LOAD) * (
                1.0 - math.exp(-DT_START / (L_MAIN / R_LOAD))
            )
            if cur < 0.0:
                cur = 0.0
                up, lo = -1, -1
        else:
            cur = 0.0
            up, lo = -1, -1
            if g_up and g_lo and v[g_up[0]] - v[g_lo[0]] > 0.0:
                up, lo = g_up[0], g_lo[0]
                u = v[up] - v[lo]
                cur = (u / R_LOAD) * (1.0 - math.exp(-DT_START / (L_MAIN / R_LOAD)))
        if t > t_stat:
            acc += cur
            count += 1
    return acc / count if count else 0.0


def _enable_cjk() -> None:
    for path in (
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/truetype/wqy/wqy-microhei.ttc",
        "/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf",
    ):
        if Path(path).is_file():
            font_manager.fontManager.addfont(path)
            name = font_manager.FontProperties(fname=path).get_name()
            plt.rcParams["font.family"] = name
            plt.rcParams["axes.unicode_minus"] = False
            return


def _rel_time_ms(t: np.ndarray) -> np.ndarray:
    """把窗口时间折成从 0 起的毫秒，方便和工频周期对齐。"""
    return (t - t[0]) * 1e3


def plot_case(bundle: dict, out: Path) -> None:
    _enable_cjk()
    fig, axes = plt.subplots(3, 2, figsize=(9.6, 9.4))
    colors = {0.0: "#1f4e79", 30.0: "#e07a3d", 60.0: "#5b8a72", 90.0: "#c0392b"}

    ax = axes[0, 0]
    for a in (0.0, 30.0, 60.0):
        t, ud, _, _, _ = bundle["wave"][("rl", a, L_MAIN, 0.0)]
        ax.plot(_rel_time_ms(t), ud, color=colors[a], lw=1.15, label=f"α = {a:.0f}°")
        ax.axhline(ud_theory(a, False), color=colors[a], lw=0.6, ls="--")
    ax.set_xlim(0.0, 20.0)
    ax.set_ylabel("ud / V")
    ax.set_title("阻感负载    ud 每周期 6 个波头")
    ax.grid(True, alpha=0.35)
    ax.legend(loc="lower left", frameon=False, fontsize=8)

    ax = axes[0, 1]
    for a in (0.0, 30.0, 60.0):
        t, _, idc, _, _ = bundle["wave"][("rl", a, L_MAIN, 0.0)]
        ax.plot(_rel_time_ms(t), idc, color=colors[a], lw=1.15, label=f"α = {a:.0f}°")
    ax.set_xlim(0.0, 20.0)
    ax.set_ylabel("id / A")
    ax.set_title("同一组电流    L = 100 mH，几乎是平的")
    ax.grid(True, alpha=0.35)
    ax.legend(loc="center right", frameon=False, fontsize=8)

    ax = axes[1, 0]
    grid = np.linspace(0.0, 150.0, 301)
    ax.plot(grid, [ud_theory(a, False) for a in grid], color="#1f4e79", lw=1.3, label="连续：2.34 的精确式")
    ax.plot(
        grid,
        [ud_theory(a, True) for a in grid],
        color="#e07a3d",
        lw=1.2,
        ls="--",
        label="纯电阻",
    )
    for a in ALPHAS_MAIN:
        res = bundle["rl"][a]
        ax.plot(a, res["Ud"], "o", color=colors[a], ms=5)
    ax.plot(120.0, bundle["inv0"]["Ud"], "o", color="#6b7280", ms=5, label="α=120°，E=0")
    ax.plot(120.0, bundle["inv"]["Ud"], "s", color="#1f4e79", ms=5, label="α=120°，E=−300 V")
    ax.axhline(0.0, color="#9ca3af", lw=0.6)
    ax.set_xlim(0.0, 150.0)
    ax.set_xlabel("触发角 α / °")
    ax.set_ylabel("Ud / V")
    ax.set_title("平均电压    圆点是仿真")
    ax.grid(True, alpha=0.35)
    ax.legend(loc="upper right", frameon=False, fontsize=7)

    ax = axes[1, 1]
    t, _, _, ia, ivt = bundle["wave"][("rl", 30.0, L_MAIN, 0.0)]
    ax.plot(_rel_time_ms(t), ia, color="#1f4e79", lw=1.2, label="ia 线电流")
    ax.plot(_rel_time_ms(t), ivt, color="#e07a3d", lw=1.15, label="VT1 电流")
    ax.set_xlim(0.0, 40.0)
    ax.set_xlabel("时间 / ms")
    ax.set_ylabel("电流 / A")
    ax.set_title("α = 30°    晶闸管 120°，线电流两段 120°")
    ax.grid(True, alpha=0.35)
    ax.legend(loc="upper right", frameon=False, fontsize=8)

    ax = axes[2, 0]
    t, ud, idc, _, _ = bundle["wave"][("inv", 120.0, L_MAIN, E_INV)]
    h_u, = ax.plot(_rel_time_ms(t), ud, color="#1f4e79", lw=1.15)
    h_m = ax.axhline(ud_theory(120.0, False), color="#1f4e79", lw=0.7, ls="--")
    ax.axhline(0.0, color="#9ca3af", lw=0.6)
    ax.set_xlim(0.0, 20.0)
    ax.set_xlabel("时间 / ms")
    ax.set_ylabel("ud / V")
    ax.set_title("α = 120°    有反电势才是负的平均电压")
    ax.grid(True, alpha=0.35)
    ax2 = ax.twinx()
    h_i, = ax2.plot(_rel_time_ms(t), idc, color="#c0392b", lw=1.0)
    ax2.set_ylabel("id / A", color="#c0392b")
    ax2.tick_params(axis="y", labelcolor="#c0392b")
    ax.legend(
        [h_u, h_m, h_i],
        ["ud（左轴）", "连续公式", "id（右轴）"],
        loc="center left",
        frameon=False,
        fontsize=8,
    )

    ax = axes[2, 1]
    t, ud, _, _, _ = bundle["wave"][("motor", 30.0, L_MAIN, E_MOTOR)]
    ax.plot(_rel_time_ms(t), ud, color="#1f4e79", lw=1.15, label="L = 100 mH，连续")
    t2, ud2, _, _, _ = bundle["wave"][("motor", 30.0, L_SMALL, E_MOTOR)]
    ax.plot(_rel_time_ms(t2), ud2, color="#c0392b", lw=1.05, label="L = 5 mH，断续")
    ax.axhline(E_MOTOR, color="#5b8a72", lw=0.8, ls=":", label="反电势 400 V")
    ax.set_xlim(0.0, 20.0)
    ax.set_xlabel("时间 / ms")
    ax.set_ylabel("ud / V")
    ax.set_title("α = 30°、E = 400 V    电感太小就断续")
    ax.grid(True, alpha=0.35)
    ax.legend(loc="lower left", frameon=False, fontsize=7)

    fig.suptitle(
        rf"三相桥式全控整流    $U_2={U2:.0f}\,\mathrm{{V}}$    $f={F_AC:.0f}\,\mathrm{{Hz}}$    $R={R_LOAD:.0f}\,\Omega$",
        fontsize=13,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=140)
    plt.close(fig)


def _line(key: str, value: float) -> str:
    text = f"{value:.6f}"
    if abs(value) < 5e-7:
        text = "0.000000"
    return f"  {key:<28} = {text}"


def _fmt_block(rows: list[tuple[str, float]]) -> str:
    return "\n".join(_line(k, v) for k, v in rows)


def main() -> int:
    problems: list[str] = []

    # 六段线电压幅值都必须是 √6 U2。写错导通对时这里先失败。
    for k, (up, lo) in enumerate(PAIRS):
        s, c = pair_sc(up, lo)
        amp = math.hypot(s, c)
        if abs(amp - UM_LL) > 1e-8:
            problems.append(f"第 {k} 段线电压幅值不是 √6 U2")

    rl: dict[float, dict] = {}
    waves: dict[tuple, tuple] = {}
    for a in ALPHAS_MAIN:
        res = run_bridge(a, L_MAIN, 0.0)
        rl[a] = res
        waves[("rl", a, L_MAIN, 0.0)] = sample_window(res["pieces"])  # type: ignore[arg-type]

    resist = {a: run_bridge(a, 0.0, 0.0) for a in ALPHAS_R}
    hold90 = run_bridge(90.0, L_MAIN, E_HOLD90)
    inv = run_bridge(120.0, L_MAIN, E_INV)
    inv0 = run_bridge(120.0, L_MAIN, 0.0)
    waves[("inv", 120.0, L_MAIN, E_INV)] = sample_window(inv["pieces"])  # type: ignore[arg-type]
    motor = run_bridge(30.0, L_MAIN, E_MOTOR)
    motor_small = run_bridge(30.0, L_SMALL, E_MOTOR)
    waves[("motor", 30.0, L_MAIN, E_MOTOR)] = sample_window(motor["pieces"])  # type: ignore[arg-type]
    waves[("motor", 30.0, L_SMALL, E_MOTOR)] = sample_window(motor_small["pieces"])  # type: ignore[arg-type]
    light90 = run_bridge(90.0, L_SMALL, 0.0)
    delay_100us = run_bridge(60.0 + 1.8, L_MAIN, 0.0)
    delay_10us = run_bridge(60.0 + 0.18, L_MAIN, 0.0)

    narrow_max = startup_peak(30.0, PULSE_NARROW_DEG, False)
    double_mean = startup_mean(30.0, PULSE_NARROW_DEG, True)
    wide_mean = startup_mean(30.0, 120.0, False)

    rows: list[tuple[str, float]] = [
        ("U2_V", U2),
        ("f_Hz", F_AC),
        ("R_ohm", R_LOAD),
        ("L_H", L_MAIN),
        ("omega", OMEGA),
        ("Up_peak_V", SQRT2 * U2),
        ("Ull_rms_V", SQRT3 * U2),
        ("Ull_peak_V", UM_LL),
        ("K_exact", K_EXACT),
        ("K_class_2p34", K_CLASS),
        ("Ud0_exact_V", ud_theory(0.0, False)),
        ("Ud0_2p34_V", ud_class(0.0, False)),
        ("ripple_Hz", 6.0 * F_AC),
        ("pulse_gap_ms", PERIOD / 6.0 * 1e3),
    ]

    def add_case(tag: str, res: dict, theory: float, class_u: float) -> None:
        rows.append((f"{tag}_Ud_sim_V", float(res["Ud"])))
        rows.append((f"{tag}_Ud_theory_V", theory))
        rows.append((f"{tag}_Ud_2p34_V", class_u))
        rows.append((f"{tag}_Ud_err_V", float(res["Ud"]) - theory))
        rows.append((f"{tag}_Id_A", float(res["Id"])))
        rows.append((f"{tag}_Imin_A", float(res["i_min"])))
        rows.append((f"{tag}_Imax_A", float(res["i_max"])))
        rows.append((f"{tag}_Ipp_A", float(res["i_max"]) - float(res["i_min"])))
        rows.append((f"{tag}_Upp_V", float(res["u_pp"])))
        rows.append((f"{tag}_Umax_V", float(res["u_max"])))
        rows.append((f"{tag}_Umin_V", float(res["u_min"])))
        rows.append((f"{tag}_Ivt_rms_A", float(res["Ivt_rms"])))
        rows.append((f"{tag}_Ivt_flat_A", float(res["Id"]) / SQRT3))
        rows.append((f"{tag}_Ia_rms_A", float(res["Ia_rms"])))
        rows.append((f"{tag}_Ia_flat_A", float(res["Id"]) * math.sqrt(2.0 / 3.0)))
        rows.append((f"{tag}_vt_deg", float(res["vt_deg"])))
        rows.append((f"{tag}_a_pos_deg", float(res["a_pos_deg"])))
        rows.append((f"{tag}_a_neg_deg", float(res["a_neg_deg"])))
        rows.append((f"{tag}_continuous", 1.0 if res["continuous"] else 0.0))
        rows.append((f"{tag}_pulses", float(res["pulses_per_cycle"])))

    for a in ALPHAS_MAIN:
        add_case(f"a{a:.0f}", rl[a], ud_theory(a, False), ud_class(a, False))
    for a in ALPHAS_R:
        add_case(f"R{a:.0f}", resist[a], ud_theory(a, True), ud_class(a, True))
    add_case("hold90", hold90, ud_theory(90.0, False), ud_class(90.0, False))
    add_case("inv120", inv, ud_theory(120.0, False), ud_class(120.0, False))
    add_case("inv120_E0", inv0, ud_theory(120.0, False), ud_class(120.0, False))
    add_case("motor", motor, ud_theory(30.0, False), ud_class(30.0, False))
    add_case("motor_small", motor_small, ud_theory(30.0, False), ud_class(30.0, False))
    add_case("a90_Lsmall", light90, ud_theory(90.0, False), ud_class(90.0, False))
    add_case("delay100us", delay_100us, ud_theory(60.0, False), ud_class(60.0, False))
    add_case("delay10us", delay_10us, ud_theory(60.0, False), ud_class(60.0, False))
    rows.append(("narrow_Imax_A", narrow_max))
    rows.append(("double_Id_A", double_mean))
    rows.append(("wide_Id_A", wide_mean))
    rows.append(("Ron_0p1_drop_V", 2.0 * 0.1 * float(rl[0.0]["Id"])))
    rows.append(("Ls_1mH_drop_V", 6.0 * F_AC * 1e-3 * float(rl[0.0]["Id"])))
    rows.append(("E_motor_V", E_MOTOR))
    rows.append(("E_hold90_V", E_HOLD90))
    rows.append(("E_inv_V", E_INV))
    rows.append(("L_small_H", L_SMALL))

    print("Three-phase fully-controlled bridge rectifier")
    print(_fmt_block(rows))

    out = Path(__file__).resolve().parent.parent / "img" / "three_phase_bridge_rectifier_curves.png"
    plot_case(
        {
            "rl": rl,
            "wave": waves,
            "inv": inv,
            "inv0": inv0,
        },
        out,
    )
    print(f"  {'figure':<28} = {out}")

    # ---------- 校验 ----------
    def need(cond: bool, text: str) -> None:
        if not cond:
            problems.append(text)

    for a in (0.0, 30.0, 60.0):
        res = rl[a]
        need(bool(res["continuous"]), f"α={a:.0f}° 应为电流连续")
        need(abs(float(res["Ud"]) - ud_theory(a, False)) < 1e-6, f"α={a:.0f}° Ud 偏离连续公式")
        need(abs(float(res["balance"])) < 1e-6, f"α={a:.0f}° 不满足 Ud = R Id + E")
        need(abs(float(res["pulses_per_cycle"]) - 6.0) < 1e-9, f"α={a:.0f}° 不是 6 脉波")
        need(abs(float(res["vt_deg"]) - 120.0) < 1e-6, f"α={a:.0f}° 晶闸管不是 120°")
        need(abs(float(res["a_pos_deg"]) - 120.0) < 1e-6, f"α={a:.0f}° 线电流正半周不是 120°")
        need(abs(float(res["a_neg_deg"]) - 120.0) < 1e-6, f"α={a:.0f}° 线电流负半周不是 120°")
        need(float(res["i_min"]) > 0.2 * float(res["Id"]), f"α={a:.0f}° 电流谷值太低，不像连续")

    need(not bool(rl[90.0]["continuous"]), "α=90°、E=0 不应再保持连续")
    need(float(rl[90.0]["Ud"]) > 1.0, "α=90°、E=0 的断续电压应明显高于 0")
    need(float(rl[90.0]["Ud"]) < ud_theory(90.0, True), "α=90° 大电感的断续电压应低于纯电阻")

    for a in ALPHAS_R:
        res = resist[a]
        need(abs(float(res["Ud"]) - ud_theory(a, True)) < 1e-6, f"电阻负载 α={a:.0f}° Ud 偏离公式")
        need(abs(float(res["balance"])) < 1e-6, f"电阻负载 α={a:.0f}° 功率不平衡")

    need(bool(resist[0.0]["continuous"]) or float(resist[0.0]["off_frac"]) < 1e-9, "电阻 α=0 不应断续")
    need(float(resist[90.0]["vt_deg"]) < 119.0, "电阻 α=90° 晶闸管应短于 120°")
    need(abs(float(resist[120.0]["Ud"])) < 1e-8, "电阻 α=120° 平均电压应为 0")

    need(bool(hold90["continuous"]), "α=90°、E=−50 V 应连续")
    need(abs(float(hold90["Ud"]) - 0.0) < 1e-6, "α=90° 连续时 Ud 应为 0")
    need(abs(float(hold90["Id"]) - (-E_HOLD90) / R_LOAD) < 1e-5, "α=90° 维持电流应为 −E/R")

    need(bool(inv["continuous"]), "α=120°、E=−300 V 应连续")
    need(float(inv["Ud"]) < -200.0, "逆变平均电压应为负")
    need(abs(float(inv["Ud"]) - ud_theory(120.0, False)) < 1e-6, "逆变 Ud 偏离 cos 公式")
    need(float(inv["Id"]) > 0.0, "逆变电流应仍为正")
    need(abs(float(inv0["Ud"])) < 1e-8 and abs(float(inv0["Id"])) < 1e-8, "α=120°、E=0 应没有电流也没有电压")

    need(bool(motor["continuous"]), "反电势 400 V、L=100 mH 应连续")
    need(abs(float(motor["Ud"]) - ud_theory(30.0, False)) < 1e-6, "连续时反电势不应改变 Ud")
    need(not bool(motor_small["continuous"]), "L=5 mH、E=400 V 应为断续")
    need(float(motor_small["Ud"]) > float(motor["Ud"]) + 5.0, "断续后平均电压应明显高于连续公式")

    need(float(light90["Ud"]) > float(rl[90.0]["Ud"]) + 5.0, "α=90° 电感越小，断续电压越高")
    need(float(delay_100us["Ud"]) < float(rl[60.0]["Ud"]) - 10.0, "晚 100 μs 应把 α=60° 的 Ud 拉低 10 V 以上")
    need(narrow_max < 1e-6, "10° 单脉冲应从零起不动")
    need(abs(double_mean - float(rl[30.0]["Id"])) < 0.05, "双脉冲稳态电流应接近主工况")
    need(abs(wide_mean - float(rl[30.0]["Id"])) < 0.05, "宽脉冲稳态电流应接近主工况")

    # α=0 的峰峰值：√6 U2 (1 − √3/2)
    upp0 = UM_LL * (1.0 - SQRT3 / 2.0)
    need(abs(float(rl[0.0]["u_pp"]) - upp0) < 1e-6, "α=0 电压峰峰值不是 √6 U2 (1−√3/2)")
    need(abs(float(rl[30.0]["u_max"]) - UM_LL) < 1e-6, "α=30° 电压峰值应仍是线电压峰值")
    need(abs(float(rl[60.0]["u_min"])) < 1e-6, "α=60° 电压应落到 0")

    if problems:
        print("校验未通过：", file=sys.stderr)
        for item in problems:
            print(f"  - {item}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
