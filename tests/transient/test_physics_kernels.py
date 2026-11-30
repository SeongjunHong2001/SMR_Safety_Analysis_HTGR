"""과도 물리 커널 시험 — 해석해·원문 표와 독립 비교 (점동특성, 붕괴열, 반응도 계수, 신호, 파단 유량).

입력 자료가 아니라 식 자체를 검증한다 (code verification). 원문 비교는 PSID Table 4.2-15만 자료 비교다.
"""
import math

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from models.boundary import ideal_gas_mass_flux
from physics import neutronics as nk
from system.signals import Constant, Ramp, SignalError, Step, Table, make_signal

KEEPIN = nk.KEEPIN_U235_THERMAL


def data(beta=0.0065, Lam=5e-4):
    return nk.DelayedNeutronData(beta, KEEPIN["relative_abundance"], KEEPIN["decay_constants_per_s"], Lam)


# --------------------------------------------------------------------- 점동특성
def _integrate_pk(rho, d, t_end):
    def rhs(t, z):
        dn, dc = nk.kinetics_rates(z[0], z[1:], rho, d)
        return np.concatenate(([dn], dc))
    return solve_ivp(rhs, (0, t_end), np.ones(1 + d.groups), method="Radau", rtol=1e-10, atol=1e-12,
                     dense_output=True)


def test_prompt_jump_and_stable_period_match_analytic():
    rho = 0.001
    fast = data(Lam=1e-5)                       # 즉발 시간상수 Λ/(β − ρ) ≈ 2 ms
    jump = _integrate_pk(rho, fast, 0.05)
    # 즉발 도약: 수 Λ/(β − ρ) 뒤 출력비 ≈ β/(β − ρ) (지발 성장 ω t ≈ 0.1 %)
    assert jump.sol(0.05)[0] == pytest.approx(nk.prompt_jump_ratio(rho, fast), rel=5e-3)
    d = data()
    sol = _integrate_pk(rho, d, 200.0)
    # 안정 주기: 긴 시간 뒤 d ln n/dt = ω (역시간 방정식 근)
    omega = nk.stable_inverse_period(rho, d)
    t1, t2 = 150.0, 200.0
    slope = (math.log(sol.sol(t2)[0]) - math.log(sol.sol(t1)[0])) / (t2 - t1)
    assert slope == pytest.approx(omega, rel=1e-3)
    assert nk.inhour_reactivity(omega, d) == pytest.approx(rho, rel=1e-10)


def test_negative_step_reactivity_decays_to_longest_group():
    d = data()
    sol = _integrate_pk(-0.01, d, 1000.0)
    slope = (math.log(sol.sol(1000.0)[0]) - math.log(sol.sol(800.0)[0])) / 200.0
    assert slope == pytest.approx(nk.stable_inverse_period(-0.01, d), rel=2e-3)
    assert -d.lam.min() < slope < 0


def test_kinetics_input_ranges():
    with pytest.raises(nk.KineticsInputError):
        data(beta=0.05)
    with pytest.raises(nk.KineticsInputError):
        data(Lam=1.0)
    with pytest.raises(nk.KineticsInputError):
        nk.DelayedNeutronData(0.0065, (0.5, 0.6), (0.1, 1.0), 5e-4)


# --------------------------------------------------------------------- 붕괴열
def test_decay_fit_reproduces_psid_table_within_3_percent():
    g = nk.psid_decay_groups()
    tab = nk.PSID_TABLE_4_2_15
    F = g.afterheat_fraction(np.array(tab["t_s"])) * 100.0
    assert np.allclose(F, tab["percent_of_operating_power"], rtol=0.03)
    assert g.fit_max_relative_error < 0.03
    assert 0.06 < g.afterheat_fraction(0.0) < 0.09           # 10 s 미만 외삽 (문서화)


def test_decay_history_factors_superposition():
    g = nk.psid_decay_groups()
    # 일정 출력 T 운전 = 무한 운전 곡선의 차 F∞(t) − F∞(t + T) (중첩)
    T = 3600.0 * 24
    for t in (100.0, 1e4):
        finite = g.a @ (np.exp(-g.lam * t) * g.history_factors({"type": "constant", "duration_s": T}))
        assert finite == pytest.approx(g.afterheat_fraction(t) - g.afterheat_fraction(t + T), rel=1e-10)
    pw = g.history_factors({"type": "piecewise", "duration_s": [1e9, 3600.0], "power_fraction": [1.0, 0.0]})
    assert np.allclose(pw, np.exp(-g.lam * 3600.0))            # 1 h 전 정지 = 1 h 붕괴
    assert np.allclose(nk.psid_decay_groups(1.3).a, 1.3 * g.a)  # D7 ±30 % 민감도


# --------------------------------------------------------------------- 반응도 계수
def test_reactivity_coefficient_integral():
    c = nk.ReactivityCoefficient(value=-3e-5)
    assert c.integral(900.0, 950.0) == pytest.approx(-1.5e-3)
    tab = nk.ReactivityCoefficient(T_K=(600.0, 900.0, 1200.0), alpha=(-2e-5, -4e-5, -6e-5))
    T = np.linspace(500.0, 1300.0, 20001)
    ref = np.trapezoid(np.interp(T, tab.T_K, tab.alpha), T)
    assert tab.integral(500.0, 1300.0) == pytest.approx(ref, rel=1e-6)
    fb = nk.TemperatureFeedback({"fuel": c})
    assert fb.reactivity({"fuel": 900.0}, {"fuel": 900.0}) == 0.0
    with pytest.raises(nk.KineticsInputError):
        nk.ReactivityCoefficient(value=0.1)


# --------------------------------------------------------------------- 신호
def test_signal_forms_and_breakpoints():
    assert make_signal(3.0)(10.0) == 3.0
    r = make_signal({"type": "ramp", "start_s": 0, "end_s": 30, "from": 157.1, "to": 0.0})
    assert isinstance(r, Ramp) and r(15.0) == pytest.approx(78.55) and r(40.0) == 0.0
    assert r.breakpoints == (0.0, 30.0)
    s = make_signal({"type": "step", "at_s": 5, "before": 1, "after": 0})
    assert isinstance(s, Step) and s(4.999) == 1 and s(5.0) == 0
    t = make_signal({"type": "table", "t_s": [0, 10, 20], "values": [0, 1, 1]})
    assert isinstance(t, Table) and t(5) == 0.5 and t.breakpoints == (0.0, 10.0, 20.0)
    shifted = make_signal({"type": "step", "at_s": 1, "before": 0, "after": 1}, time_shift=10.0)
    assert shifted(10.5) == 0 and shifted(11.0) == 1
    with pytest.raises(SignalError):
        make_signal(None)
    with pytest.raises(SignalError):
        make_signal({"type": "table", "t_s": [1, 0], "values": [0, 1]})
    assert isinstance(make_signal(Constant(2.0)), Constant)


# --------------------------------------------------------------------- 파단 유량
def test_ideal_gas_nozzle_flux_choked_subsonic_continuity():
    g, R, T0, p0 = 5.0 / 3.0, 2077.46, 900.0, 6.0e6
    rc = (2 / (g + 1)) ** (g / (g - 1))
    G_choked, ch = ideal_gas_mass_flux(p0, T0, 0.1e6, g, R)
    assert ch
    # 임계 해석해
    assert G_choked == pytest.approx(p0 * math.sqrt(g / (R * T0)) * (2 / (g + 1)) ** ((g + 1) / (2 * (g - 1))))
    G_just_sub, ch2 = ideal_gas_mass_flux(p0, T0, p0 * rc * (1 + 1e-9), g, R)
    assert not ch2 and G_just_sub == pytest.approx(G_choked, rel=1e-6)    # r_c에서 연속
    G_mid, _ = ideal_gas_mass_flux(p0, T0, 0.8 * p0, g, R)
    assert 0 < G_mid < G_choked
    assert ideal_gas_mass_flux(p0, T0, 1.2 * p0, g, R)[0] == 0.0         # 역류 없음 (문서화)
    assert ideal_gas_mass_flux(p0, T0, p0 * (1 - 1e-4), g, R)[0] < ideal_gas_mass_flux(p0, T0, p0 * 0.99, g, R)[0]
