"""새 과도 장치 단위 시험 — 해석해·보존 확인 (code verification, 합성 입력은 이 파일 안에서만).

밸브(개도–Δp, 누설, 체크 역방향, 닫히는 동안 질량·에너지 보존), 열구조체(다층 정상 전도 해석해, 축열),
SCHE(대향류 ε-NTU 해석해, 양쪽 열수지), SG-R(He 제거열 = 외부 경계 열, 2차측 없이 조립), RCCS-1(부력 = 손실,
공기 에너지), 혼합 기체 물성(도함수), PI 제어기(출력·변화율 한계), 정체 공간(등온 숨쉬기 질량).
"""
import math

import numpy as np
import pytest
from scipy.optimize import brentq

from interfaces.contracts import SimulationContext
from interfaces.ports import FluidStreamPort
from interfaces.state_registry import StateRegistry
from models.boundary import FlowBoundary, PressureBoundary, ReliefValve
from models.heat_exchanger import HeatExchanger
from models.heat_exchanger.reduced import (ReducedSGCoupling, RetainedSecondary, SpecifiedWall, StoredWall,
                                           WallTemperatureBoundary)
from models.heat_exchanger.water_cooler import WaterCooledHX, counterflow_lmtd
from models.heat_structure import HeatStructure
from models.plenum.stagnant import StagnantVolume
from models.rccs.rccs import RCCS, AirProperties
from models.valve import Valve
from physics.heat_transfer.solid_properties import R1SolidProperties
from physics.properties import make_helium_properties
from solvers import DASSL
from system.assembly import SystemAssembly
from system.boundaries import FixedSystemPressure
from system.composition import HeliumMixtureProperties
from system.control import PIController
from system.signals import Constant, Ramp, Step

HE = make_helium_properties()
SP = R1SolidProperties()
P0, T0 = 6.0e6, 600.0
VALVE = dict(type="isolation", flow_area_m2=0.5, K_open=1.0, K_throttle=2.0, leakage_area_fraction=1e-3,
             opening_time_s=2.0, closing_time_s=4.0)


class Ctx:
    """레지스트리 없는 단순 문맥 (dict 상태)."""

    def __init__(self, values, rates=None):
        self.values, self.heat_rates = values, rates or {}

    def get(self, y, key):
        return y[key]


def _valve_system(demand, dp, *, steady=False, vtype="isolation", **extra):
    cfg = dict(VALVE, type=vtype, **extra)
    v = Valve(cfg, HE, name="v", demand=demand, initial=dict(m_dot=10.0, T=T0, p=P0), m_nominal=10.0, steady=steady)
    h0 = float(HE.enthalpy(P0, T0))
    bcs = [PressureBoundary("bc_in", v.ports()["helium_inlet"], p=P0 + dp, h_in=h0),
           PressureBoundary("bc_out", v.ports()["helium_outlet"], p=P0, h_in=h0)]
    return SystemAssembly([FixedSystemPressure(P0), *bcs, v]), v


def _steady(system):
    from solvers import solve_steady_state
    y, _ = solve_steady_state(system.residual, 0.0, system.registry.initial_state(),
                              residual_scale=system.residual_scales())
    return y


def test_valve_open_loss_and_leakage_flow():
    dp = 2.0e3
    system, v = _valve_system(Constant(1.0), dp, steady=True)
    y = _steady(system)
    reg = system.registry
    m = float(reg.get(y, "v.helium_inlet.m_dot"))
    rho = float(HE.density(P0, HE.enthalpy(P0, T0)))
    assert m == pytest.approx(0.5 * math.sqrt(2 * rho * dp / VALVE["K_open"]), rel=1e-3)   # 열림: Δp = K ṁ²/(2ρA²)
    assert float(reg.get(y, "v.helium_outlet.m_dot")) == pytest.approx(-m)                 # 질량 보존
    system, v = _valve_system(Constant(0.0), dp, steady=True)
    y = _steady(system)
    m_leak = float(system.registry.get(y, "v.helium_inlet.m_dot"))
    xe = VALVE["leakage_area_fraction"]
    K_closed = VALVE["K_open"] * xe ** 2 + VALVE["K_throttle"] * (1 - xe ** 2)
    assert m_leak == pytest.approx(xe * 0.5 * math.sqrt(2 * rho * dp / K_closed), rel=2e-2)  # 누설 유량


def test_valve_closing_conserves_mass_and_energy_and_respects_stroke_time():
    dp = 2.0e3
    system, v = _valve_system(Step(1.0, 1.0, 0.0), dp)
    reg = system.registry
    y0 = _steady(_valve_system(Constant(1.0), dp, steady=True)[0])
    res = DASSL(dt=0.01, rtol=1e-6, atol=1e-6, max_step=0.2, residual_scale=system.residual_scales()).solve(
        system.residual, t_span=(0.0, 1.0), y0=y0, differential_mask=reg.differential_mask())
    y1 = res.y[-1]
    res2 = DASSL(dt=0.01, rtol=1e-6, atol=1e-6, max_step=0.2, residual_scale=system.residual_scales()).solve(
        system.residual, t_span=(1.0, 8.0), y0=y1, differential_mask=reg.differential_mask())
    x = np.array([float(reg.get(yy, "v.x")) for yy in res2.y])
    t = res2.t
    assert x[0] == pytest.approx(1.0, abs=1e-4) and x[-1] < 0.01
    # 행정 시간: 닫힘 4 s 동안 거의 일정 속도 (목표 근처 지수 접근)
    assert float(np.interp(3.0, t, x)) == pytest.approx(1.0 - 2.0 / 4.0, abs=0.05)
    for yy in res2.y:
        m_in, m_out = float(reg.get(yy, "v.helium_inlet.m_dot")), float(reg.get(yy, "v.helium_outlet.m_dot"))
        assert m_in + m_out == pytest.approx(0.0, abs=1e-9)
        assert float(reg.get(yy, "v.helium_outlet.h_outflow")) == pytest.approx(
            float(reg.get(yy, "v.helium_inlet.h_instream")), rel=1e-12)       # 등엔탈피 (에너지 보존)


def test_valve_command_history_preserves_both_sides_of_each_event():
    system, v = _valve_system(Constant(0.0), 2.0e3)
    actions = v.event_actions()
    assert actions["open"](5.0) == (7.0,)
    assert actions["close"](10.0) == (14.0,)
    y = system.registry.initial_state()
    assert [v.target(t, y, system.context) for t in
            (np.nextafter(5.0, -np.inf), 5.0, np.nextafter(10.0, -np.inf), 10.0)] == [0.0, 1.0, 1.0, 0.0]


def test_check_valve_closes_on_reverse_pressure():
    extra = dict(cracking_dp_Pa=50.0, full_open_dp_Pa=500.0)
    fwd, _ = _valve_system(None, 3.0e3, steady=True, vtype="check", **extra)
    rev, _ = _valve_system(None, -3.0e3, steady=True, vtype="check", **extra)
    y_f, y_r = _steady(fwd), _steady(rev)
    m_f = float(fwd.registry.get(y_f, "v.helium_inlet.m_dot"))
    m_r = float(rev.registry.get(y_r, "v.helium_inlet.m_dot"))
    assert float(fwd.registry.get(y_f, "v.x")) > 0.9 and m_f > 0
    assert float(rev.registry.get(y_r, "v.x")) < 0.01 and abs(m_r) < 0.02 * m_f      # 역방향은 누설만


# --------------------------------------------------------------------- 열구조체
def _hs(layers, *, geometry="slab", **kw):
    cfg = dict(geometry=geometry, layers=layers, length_m=1.0, **kw)
    return HeatStructure(cfg, SP, name="hs", initial=dict(T=500.0), inner_links=[("a", "to_a")],
                         outer_links=[("b", "to_a")])


def test_heat_structure_two_layer_slab_steady_conduction_matches_series_resistance():
    hs = _hs([{"material": "thermal_insulation", "thickness_m": 0.076, "nodes": 6},
              {"material": "alloy_800H", "thickness_m": 0.013, "nodes": 2}], area_m2=2.0)
    T_in, T_out = 900.0, 500.0
    T = hs.conduction_profile(T_in, T_out)
    k_i, k_m = SP.conductivity("thermal_insulation"), SP.conductivity("alloy_800H")
    q = (T_in - T_out) / (0.076 / (k_i * 2.0) + 0.013 / (k_m * 2.0))
    # 정상 분포에서 내부 전도는 노드마다 0이고 표면 열류는 직렬 저항 해석해
    net = hs.conduction_net(T)
    assert np.allclose(net[0, 1:-1], 0.0, atol=1e-9 * q)
    G_in = 1.0 / hs._half_resistance(np.array([k_i]), 0, 0)
    assert G_in[0] * (T_in - T[0, 0]) == pytest.approx(q, rel=1e-9)


def test_heat_structure_cylinder_storage_energy():
    hs = _hs([{"material": "pressure_vessel", "thickness_m": 0.133, "nodes": 4}], geometry="cylinder",
             r_inner_m=3.275)
    reg = StateRegistry()
    hs.register(reg)
    reg.freeze()
    y = reg.initial_state()
    ydot = np.full_like(y, 0.01)
    ctx = SimulationContext(reg, heat_rates={"a.to_a": np.array([1000.0]), "b.to_a": np.array([-400.0])})
    r = hs.residual(0.0, y, ydot, ctx)
    C = hs.heat_capacity(reg.get(y, hs.T_key))
    assert r.sum() == pytest.approx(C.sum() * 0.01 - 600.0, rel=1e-12)     # Σ C Ṫ = 순 표면 열
    assert C.sum() == pytest.approx(7500 * 580 * math.pi * (3.408 ** 2 - 3.275 ** 2), rel=1e-12)


# --------------------------------------------------------------------- SCHE
class _Pipe:
    def __init__(self, T, m, n=40):
        self.n, self.T, self.m = n, np.asarray(T, dtype=float), m

    def coupling_state(self, t, y, context):
        return {"T_bulk": self.T, "m_dot": np.full(self.n, self.m)}


def test_sche_counterflow_matches_eps_ntu_and_balances_both_sides():
    n, UA, m_he, cp_he = 200, 8.78e4, 11.6, 5195.0
    T_he_in, T_w_in, m_w, cp_w = 892.15, 316.15, 29.2, 4180.0
    # 대향류 ε-NTU 해석해
    C_h, C_c = m_he * cp_he, m_w * cp_w
    Cmin, Cr = min(C_h, C_c), min(C_h, C_c) / max(C_h, C_c)
    NTU = UA / Cmin
    eps = (1 - math.exp(-NTU * (1 - Cr))) / (1 - Cr * math.exp(-NTU * (1 - Cr)))
    Q_exact = eps * Cmin * (T_he_in - T_w_in)
    # He 셀 온도는 해석해의 지수 분포로 주고 물 측 대향류 셀 식을 푼다 → Q 합이 해석해와 일치해야 함
    from scipy.optimize import fsolve
    x = (np.arange(n) + 1.0) / n
    a = (1 / C_h - 1 / C_c) * UA
    T_he_out = T_he_in - Q_exact / C_h
    T_he = T_he_in - (T_he_in - T_he_out) * (1 - np.exp(-a * x)) / (1 - np.exp(-a))
    pipe = _Pipe(T_he, m_he, n)
    hx = WaterCooledHX(pipe, UA_design=UA, m_he_design=m_he, flow_exponent=0.0, water_flow=Constant(m_w),
                       water_inlet_T=Constant(T_w_in), cp_water=cp_w)
    sol = fsolve(lambda T: hx.residual(0.0, {hx.T_key: T}, None, Ctx(None)), np.full(n, 400.0), xtol=1e-12)
    y = {hx.T_key: sol}
    Q = hx.heat_removed(0.0, y, Ctx(None))
    assert Q == pytest.approx(Q_exact, rel=5e-3)
    assert m_w * cp_w * (sol[0] - T_w_in) == pytest.approx(Q, rel=1e-9)            # 물이 받은 열 = He가 잃은 열
    to_a, to_b = hx.transfer(0.0, y, Ctx(None))
    assert to_a.sum() == pytest.approx(-to_b.sum())
    assert counterflow_lmtd(892.15, 497.15, 316.15, 505.15) == pytest.approx(271.0, rel=2e-3)


# --------------------------------------------------------------------- SG-R
class _HeSide:
    def __init__(self, T, m):
        self.T, self.m = np.asarray(T, dtype=float), m
        self.n = self.T.size
        self.area_heat = np.full(self.n, 400.0)

    def coupling_state(self, t, y, context):
        return {"T_bulk": self.T, "m_dot": np.full(self.n, self.m)}


def test_sg_reduced_heat_from_helium_equals_external_and_scales_with_flow():
    he_side = _HeSide(np.linspace(950.0, 530.0, 9), 157.1)
    wall = WallTemperatureBoundary({"z_m": [-12.0, -1.5], "T_K": [466.0, 814.0]}, np.linspace(-2, -11, 9))
    c = ReducedSGCoupling(he_side, wall_mode="specified", wall_T=wall, h_ref=1000.0, flow_exponent=0.6, m_ref=157.1)
    q_he, q_wh, q_wx, q_x = c.evaluate(0.0, {}, None)
    assert q_he.sum() == pytest.approx(-q_x.sum()) and np.allclose(q_wh + q_wx, 0.0)   # 축열 없는 관벽
    assert -q_he.sum() == pytest.approx(np.sum(1000.0 * 400.0 * (he_side.T - wall(0.0))))
    he_side.m = 157.1 / 2
    q_half = -c.evaluate(0.0, {}, None)[0].sum()
    assert q_half == pytest.approx(0.5 ** 0.6 * -q_he.sum(), rel=1e-6)
    hx = HeatExchanger(helium_side=object(), wall=SpecifiedWall(n_cells=9), secondary_side=None, coupling=c,
                       name="sg", external_boundary=True)
    assert hx.secondary_side is None and len(hx._parts()) == 2                  # 2차측 객체 없이 조립


def test_sg_reduced_isolation_keeps_helium_to_wall_heat_and_left_limit():
    he_side = _HeSide([850.0, 600.0], 157.1)
    wall = StoredWall([4.0e6, 5.0e6], initial_T=[650.0, 530.0])
    coupling = ReducedSGCoupling(he_side, wall_mode="computed", wall=wall, external_T=Constant(460.0),
                                 external_G_W_m2K=900.0, h_ref=1000.0, flow_exponent=0.63, m_ref=157.1)
    state = {wall.T_key: wall.T0}
    ctx = Ctx(None)
    before = coupling.evaluate(2.0, state, ctx)
    assert np.all(before[3] > 0.0)

    coupling.isolate(3.0)
    np.testing.assert_array_equal(coupling.evaluate(np.nextafter(3.0, -np.inf), state, ctx), before)
    to_he, to_wall, from_external, to_external = coupling.evaluate(3.0, state, ctx)
    np.testing.assert_array_equal(to_wall, before[1])
    np.testing.assert_array_equal(to_he, -to_wall)
    np.testing.assert_array_equal(from_external, np.zeros(2))
    np.testing.assert_array_equal(to_external, np.zeros(2))
    assert coupling.outputs(3.0, state, ctx)["sg.reduced.Q_removed"] == 0.0


def test_sg_isolated_inventory_stores_wall_heat():
    he_side = _HeSide([850.0, 600.0], 157.1)
    wall = StoredWall([4.0e6, 5.0e6], initial_T=[650.0, 530.0])
    water = RetainedSecondary([100.0, 200.0], [2500.0, 3000.0], initial_T=np.array([620.0, 450.0]))
    coupling = ReducedSGCoupling(he_side, wall_mode="computed", wall=wall, external_T=Constant(460.0),
                                 external_G_W_m2K=900.0, h_ref=1000.0, flow_exponent=0.63, m_ref=157.1,
                                 retained_secondary=water)
    ctx = Ctx(None)
    y = {wall.T_key: wall.T0, water.T_key: water.T0}
    zero = {water.T_key: np.zeros(2)}
    before = coupling.evaluate(0.0, y, ctx)[3]
    np.testing.assert_array_equal(water.residual(0.0, y, zero, ctx, heat_rate=before), [0.0, 0.0])

    coupling.isolate(1.0)
    _, _, from_water, into_water = coupling.evaluate(1.0, y, ctx)
    np.testing.assert_array_equal(into_water, 900.0 * he_side.area_heat * (wall.T0 - water.T0))
    np.testing.assert_array_equal(into_water, -from_water)
    np.testing.assert_array_equal(water.residual(1.0, y, zero, ctx, heat_rate=into_water), -into_water)
    assert coupling.heat_to_external(1.0, y, ctx).sum() == 0.0


def test_relief_switch_history_and_discharge_balance():
    port = FluidStreamPort("p", "m", "h", "h_in", medium="helium")
    valve = ReliefValve("prs", port, HE, flow_area=0.002, discharge_coefficient=0.8,
                        back_pressure=101325.0, setpoint=7.18e6, reseat=6.10e6)
    state = {port.p: 7.18e6, port.h_outflow: HE.enthalpy(7.18e6, 528.15), valve.x_key: 1.0}
    ctx = Ctx(None)
    valve.switch(20.0)
    valve.switch(50.0)
    valve.switch(80.0)
    assert valve.mass_flow(19.999, state, ctx) == (0.0, False)
    flow, choked = valve.mass_flow(20.0, state, ctx)
    assert flow > 0.0 and choked
    state[port.m_dot] = -flow
    assert valve.mass_rate(20.0, state, ctx) == -flow
    assert valve.enthalpy_rate(20.0, state, ctx) == -flow * state[port.h_outflow]
    assert valve.mass_flow(50.0, state, ctx) == (0.0, False)
    assert valve.mass_flow(80.0, state, ctx) == (flow, True)


# --------------------------------------------------------------------- RCCS-1
def test_rccs1_air_loop_buoyancy_balances_losses_and_energy():
    air = AirProperties()
    geo = {"boundary": {"radius_m": 4.633, "emissivity": 0.8},
           "rccs1": dict(chimney_height_m=26.0, air_flow_area_m2=2.291, hydraulic_diameter_m=0.0707,
                         heated_length_m=19.2, loss_coefficient_K=9.83, panel_air_side_area_m2=2491.0,
                         panel_heat_capacity_J_K=4.67e7, duct_shape="circular")}
    from models.vessel import Vessel
    rpv = Vessel({"inner_diameter_m": 6.55, "outer_diameter_m": 6.81}, SP, z_faces=np.linspace(0, 17, 6),
                 initial=dict(T=500.0))
    rc = RCCS(geo, air, vessel=rpv, solid_properties=SP, ambient_T=Constant(294.15))
    T_p, Q_in = 360.0, 6.0e5

    def eqs(m, T_out):
        y = {rc.key("T_panel"): T_p, rc.key("m_air"): m, rc.key("T_air_out"): T_out}
        yd = {rc.key("T_panel"): 0.0}
        return rc.residual(0.0, y, yd, Ctx(None, {"rpv_rccs.to_b": np.array([Q_in])}))
    # 부력 = 손실 식에서 T_out을 m의 함수로 풀고, 에너지 식으로 m을 맞춘다
    def T_out_of(m):
        return brentq(lambda T: eqs(m, T)[2], 294.2, 600.0)
    m = brentq(lambda mm: eqs(mm, T_out_of(mm))[1], 0.5, 7.0)   # 부력 상한(600 K 공기)에서 m < 10 kg/s
    T_out = T_out_of(m)
    r = eqs(m, T_out)
    assert abs(r[1]) < 1e-6 * Q_in and abs(r[2]) < 1e-6
    Q_pa, _ = rc.panel_to_air(0.0, {rc.key("T_panel"): T_p, rc.key("m_air"): m, rc.key("T_air_out"): T_out},
                              Ctx(None))
    assert m * air.cp(0.5 * (T_out + 294.15)) * (T_out - 294.15) == pytest.approx(Q_pa, rel=1e-9)
    assert r[0] == pytest.approx(-(Q_in - Q_pa))                                   # 패널 저장 = 받은 열 − 공기로


# --------------------------------------------------------------------- 혼합 물성·정체 공간
def test_mixture_properties_derivatives_and_pure_helium_limit():
    mix = HeliumMixtureProperties(HE)
    p, h = 6.0e6, float(HE.enthalpy(6.0e6, 800.0))
    assert float(mix.density(p, h)) == pytest.approx(float(HE.density(p, h)), rel=1e-12)
    mix.w = np.array([0.03, 0.005, 0.0005])
    eps = 1e-7
    for k in range(3):
        w0 = mix.w.copy()
        mix.w = w0.copy(); mix.w[k] += eps
        up = float(mix.density(p, h))
        mix.w = w0.copy(); mix.w[k] -= eps
        dn = float(mix.density(p, h))
        mix.w = w0
        assert float(mix.drho_dw(p, h)[k]) == pytest.approx((up - dn) / (2 * eps), rel=1e-5)
    d = 1.0
    assert float(mix.drho_dh(p, h)) == pytest.approx((float(mix.density(p, h + d)) - float(mix.density(p, h - d))) / 2,
                                                     rel=1e-6)
    R_mix = (1 - mix.w.sum()) * HE.R + mix.w @ mix.R_i
    assert float(mix.density(p, h)) == pytest.approx(p / (R_mix * float(mix.temperature(p, h))), rel=1e-12)


def test_stagnant_volume_breathing_mass():
    reg = StateRegistry()
    fx = FixedSystemPressure(P0)
    sv = StagnantVolume("st", HE, volume_m3=20.0, temperature_K=532.15, initial_p=P0)
    fx.register(reg)
    sv.register(reg)
    reg.freeze()
    y, yd = reg.initial_state(), np.zeros(reg.size)
    yd[reg.spec("p_sys").indices] = -1.0e4            # 감압 10 kPa/s
    m_expected = 20.0 * float(HE.drho_dp(P0, HE.enthalpy(P0, 532.15))) * -1.0e4
    y[reg.spec("st.port.m_dot").indices] = m_expected
    y[reg.spec("st.port.h_outflow").indices] = float(HE.enthalpy(P0, 532.15))
    assert np.allclose(sv.residual(0.0, y, yd, reg), 0.0, atol=1e-12)
    assert m_expected < 0                              # 감압 시 정체 공간 He가 플레넘으로 나간다
    # 벽 열 = 등온 팽창 열 −V ṗ (나가는 He는 이미 h_s): U_s = M h_s − pV 수지
    assert sv.wall_heat(0.0, y, reg) == pytest.approx(-20.0 * -1.0e4, rel=1e-9)


# --------------------------------------------------------------------- 제어기
class _Plant:
    """ẋ = (k u − x)/τ (제어 대상 시험용)."""

    name = "plant"

    def __init__(self, u_key):
        self.u_key = u_key

    def register(self, reg):
        reg.register("plant.x", kind="differential", unit="-", initial=0.5, scale=1.0)

    def residual(self, t, y, ydot, ctx):
        return np.array([2.0 * float(ctx.get(ydot, "plant.x")) - (float(ctx.get(y, self.u_key)) - float(ctx.get(y, "plant.x")))])

    def ports(self):
        return {}

    def outputs(self, t, y, ctx):
        return {}

    def residual_ids(self):
        return ("plant.x",)

    def residual_scales(self):
        return np.array([1e-3])


def test_pi_controller_limits_and_rate_limit():
    ctl = PIController("ctl", measured_key="plant.x", setpoint=Step(1.0, 0.5, 0.9), kp=2.0, ki=1.0, bias=0.5,
                       u_min=0.0, u_max=1.0, rate_limit=0.1, tau_s=0.5)
    plant = _Plant(ctl.key("u"))
    from interfaces.component import Component  # noqa: F401
    system = SystemAssembly([plant, ctl])
    reg = system.registry
    res = DASSL(dt=0.01, rtol=1e-6, atol=1e-6, max_step=0.5, residual_scale=system.residual_scales()).solve(
        system.residual, t_span=(0.0, 1.0), y0=reg.initial_state(), differential_mask=reg.differential_mask())
    res2 = DASSL(dt=0.01, rtol=1e-6, atol=1e-6, max_step=0.5, residual_scale=system.residual_scales()).solve(
        system.residual, t_span=(1.0, 60.0), y0=res.y[-1], differential_mask=reg.differential_mask())
    u = np.array([float(reg.get(yy, "ctl.u")) for yy in res2.y])
    du = np.diff(u) / np.diff(res2.t)
    assert u.max() <= 1.0 + 1e-6 and u.min() >= -1e-6                    # 출력 한계
    assert du.max() <= 0.1 * 1.001                                         # 변화율 한계
    assert float(reg.get(res2.y[-1], "plant.x")) == pytest.approx(0.9, abs=2e-3)   # 적분으로 정상 오차 0
