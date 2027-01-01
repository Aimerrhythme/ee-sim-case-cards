"""三相不对称星形负载案例的数值核对。"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import three_phase_unbalanced_load as m


def test_phase_voltage_from_line_voltage():
    assert m.E == pytest.approx(380.0 / math.sqrt(3.0))
    assert abs(m.EA + m.EB + m.EC) < 1e-12
    assert math.degrees(np.angle(m.EB)) == pytest.approx(-120.0)
    assert math.degrees(np.angle(m.EC)) == pytest.approx(120.0)


def test_solid_neutral_holds_phase_voltage():
    d = m.solve_phasor(zn=0.0)
    assert d["UNN_mag"] == pytest.approx(0.0, abs=1e-12)
    assert d["UA_mag"] == pytest.approx(m.E)
    assert d["UB_mag"] == pytest.approx(m.E)
    assert d["UC_mag"] == pytest.approx(m.E)
    assert d["IN_mag"] == pytest.approx(9.632612, abs=5e-7)
    assert d["IN_ang"] == pytest.approx(15.0, abs=5e-6)
    assert abs(d["kcl"]) < 1e-12


def test_finite_neutral_matches_nodal_formula():
    ya, yb, yc, yn = 1 / m.ZA, 1 / m.ZB, 1 / m.ZC, 1 / 5.0
    unn = (m.EA * ya + m.EB * yb + m.EC * yc) / (ya + yb + yc + yn)
    d = m.solve_phasor(zn=5.0)
    assert d["UNN"] == pytest.approx(unn)
    assert d["UNN_mag"] == pytest.approx(33.011514, abs=5e-7)
    assert d["UNN_ang"] == pytest.approx(19.467159, abs=5e-6)
    assert d["UB_mag"] == pytest.approx(245.422447, abs=5e-7)
    assert d["IN_mag"] == pytest.approx(6.602303, abs=5e-7)
    assert d["Vmax"] == pytest.approx(245.422447, abs=5e-7)


def test_open_neutral_shift_and_zero_neutral_current():
    ya, yb, yc = 1 / m.ZA, 1 / m.ZB, 1 / m.ZC
    unn = (m.EA * ya + m.EB * yb + m.EC * yc) / (ya + yb + yc)
    d = m.solve_phasor(n_open=True)
    assert d["UNN"] == pytest.approx(unn)
    assert d["IN_mag"] == pytest.approx(0.0, abs=1e-12)
    assert d["UNN_mag"] == pytest.approx(102.795069, abs=5e-7)
    assert d["UNN_ang"] == pytest.approx(29.036243, abs=5e-6)
    assert d["UA_mag"] == pytest.approx(138.795631, abs=5e-7)
    assert d["UB_mag"] == pytest.approx(312.053566, abs=5e-7)
    assert d["UC_mag"] == pytest.approx(243.841800, abs=5e-7)
    assert abs(d["IA"] + d["IB"] + d["IC"]) < 1e-12


def test_balanced_load_open_neutral_has_no_shift():
    d = m.solve_phasor(za=22.0, zb=22.0, zc=22.0, n_open=True)
    assert d["UNN_mag"] == pytest.approx(0.0, abs=1e-12)
    assert d["IN_mag"] == pytest.approx(0.0, abs=1e-12)
    assert d["IA_mag"] == pytest.approx(m.E / 22.0)


def test_open_neutral_a_open_raises_remaining_b_voltage():
    d = m.solve_phasor(n_open=True, a_open=True)
    assert d["IA_mag"] == pytest.approx(0.0, abs=1e-12)
    assert d["IN_mag"] == pytest.approx(0.0, abs=1e-12)
    assert d["IB"] == pytest.approx(-d["IC"])
    assert d["UB_mag"] == pytest.approx(240.333102, abs=5e-7)
    assert d["UB_mag"] > m.E
    assert d["UC_mag"] == pytest.approx(169.941166, abs=5e-7)
    # 断开相的端电压是 A 对 N'，不是负载电压
    assert d["UA_mag"] == pytest.approx(255.926499, abs=5e-7)


def test_open_neutral_a_short_puts_line_voltage_on_b_and_c():
    d = m.solve_phasor(n_open=True, a_short=True)
    assert d["UNN"] == pytest.approx(m.EA)
    assert d["UA_mag"] == pytest.approx(0.0, abs=1e-12)
    assert d["UB_mag"] == pytest.approx(380.0, abs=1e-9)
    assert d["UC_mag"] == pytest.approx(380.0, abs=1e-9)
    assert d["UB_ang"] == pytest.approx(-150.0, abs=1e-9)
    assert d["UC_ang"] == pytest.approx(150.0, abs=1e-9)
    assert d["IN_mag"] == pytest.approx(0.0, abs=1e-12)
    assert abs(d["IA"] + d["IB"] + d["IC"]) < 1e-12


def test_neutral_resistance_increases_shift():
    prev = -1.0
    for rn in (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0):
        mag = m.solve_phasor(zn=rn)["UNN_mag"]
        assert mag > prev
        prev = mag
    assert m.solve_phasor(n_open=True)["UNN_mag"] > prev


@pytest.mark.parametrize(
    "kwargs",
    [
        {"rn": 0.0},
        {"rn": 5.0},
        {"n_open": True},
        {"n_open": True, "a_open": True},
        {"n_open": True, "a_short": True},
    ],
)
def test_time_domain_matches_phasor(kwargs):
    ph_kw = {}
    if kwargs.get("n_open"):
        ph_kw["n_open"] = True
    else:
        ph_kw["zn"] = kwargs.get("rn", 0.0)
    if kwargs.get("a_open"):
        ph_kw["a_open"] = True
    if kwargs.get("a_short"):
        ph_kw["a_short"] = True
    ph = m.solve_phasor(**ph_kw)
    td = m.last_cycle_metrics(m.simulate(**kwargs))
    mag_err, ang_err = m.compare_td_phasor(td, ph)
    assert mag_err < 2e-4
    assert ang_err < 0.05


def test_wrong_b_phase_angle_changes_shift():
    """把 B 相当成 +120° 会得到另一组偏移，用来抓住相序约定错误。"""
    eb_wrong = m.E * np.exp(1j * m.A120)
    ec_wrong = m.E * np.exp(-1j * m.A120)
    d_wrong = m.solve_phasor(n_open=True, eb=eb_wrong, ec=ec_wrong)
    d = m.solve_phasor(n_open=True)
    assert abs(d_wrong["UNN"] - d["UNN"]) > 1.0
