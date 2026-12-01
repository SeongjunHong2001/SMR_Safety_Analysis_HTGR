"""계통 과도 시험: 표준 경로(builder → 정상 → 과도 이전 → 사건 재시작) — 조립·정상 초기화·과도 전환·보존·회귀.

시험 전용 합성 입력(config/assumptions/test_only_transient_inputs.yaml)으로만 돌아가는 사례가 있다 — 코드 검증이다.
긴 사례(순환기 트립 코스트다운 해석해 비교, 파단)는 HTGR_SLOW=1일 때만 돈다 (scripts/run_transient_cases.py에도 있음).
"""
import os

import numpy as np
import pytest

from system.builder import MissingInputsError, build_system, load_inputs, steady_parameters
from system.transient import parse_events, run_transient_scenario

ASSUME = ["config/assumptions/test_only_transient_inputs.yaml", "config/calibration/s0_pressure_loss_K.yaml"]
SLOW = os.environ.get("HTGR_SLOW") == "1"


def test_missing_transient_inputs_are_reported_before_build():
    inputs = load_inputs("transient_cases", "circulator_trip", assumptions=["config/calibration/s0_pressure_loss_K.yaml"])
    with pytest.raises(MissingInputsError) as exc:
        build_system(inputs, mode="steady")
    keys = {m.key for m in exc.value.items}
    assert not any("kinetics" in key for key in keys)
    assert "compressor.rotational_inertia_kg_m2" in keys
    assert any(k.startswith("compressor.performance_curve") for k in keys)
    assert any("mc_inlet_mlsv.valve" in k for k in keys)


def test_calibration_fingerprint_ignores_transient_only_inputs():
    # 과도 전용 합성 입력을 채워도 S0 K 보정 파일은 유효하다 (지문 판 2: 기준 조건이 쓰는 입력만)
    inputs = load_inputs("steady_state", "system_loop", assumptions=ASSUME)
    assert any(a.key.startswith("operation.reactor.kinetics") for a in inputs.assumptions)


@pytest.mark.parametrize(("case", "shutdown_event", "time", "trigger"), [
    ("break_depressurization", "scram", 2.0, None),
    ("natural_circulation", "scram", 1.0, None),
    ("circulator_trip", "scram_low_flow", None, "main_circulator.m_dot"),
])
def test_accident_shutdown_uses_prescribed_total_power(case, shutdown_event, time, trigger):
    inputs = load_inputs("transient_cases", case, assumptions=ASSUME)
    built = build_system(inputs, mode="steady")
    power = built.parts["power"]
    event = next(event for event in parse_events(inputs, built) if event.name == shutdown_event)
    assert event.required and event.action == "core.power.shutdown"
    assert event.time_s == time
    if trigger:
        assert event.trigger == {"output": trigger, "below": 125.0} and event.delay_s == 0.5
    else:
        assert event.trigger is None
    assert not any(key.startswith("core.power.") for key in built.system.registry.names)
    assert power.total(0) == power.total(20) == 350e6

    fired_at = 8.25 if trigger else time
    knots = built.actions[event.action](fired_at)
    assert knots[:2] == (fired_at + 10, fired_at + 100)
    assert built.actions[event.action](fired_at + 3) == knots
    assert power.total(fired_at - 0.1) == power.total(fired_at) == 350e6
    assert power.total(fired_at + 5) == pytest.approx(350e6 * (1 + 0.065) / 2)
    assert power.outputs(fired_at + 10, None, None) == {"core.power.P_total": pytest.approx(350e6 * 0.065)}
    assert power.total(fired_at + 3600) == pytest.approx(350e6 * 0.015)
    assert np.sum(power.evaluate(fired_at + 3600, None, None)) == pytest.approx(350e6 * 0.015)


@pytest.mark.parametrize(("override", "message"), [
    ({"water_ingress": {}}, "water_ingress"),
    ({"air_ingress": {}}, "air_ingress"),
    ({"reactor": {"power_mode": "fission_plus_decay"}}, "specified_total"),
    ({"reactor": {"external_reactivity": 0.0}}, "external_reactivity"),
])
def test_project_runner_rejects_out_of_scope_inputs(override, message, monkeypatch):
    import system.transient as runner

    monkeypatch.setattr(runner, "build_system", lambda *args, **kwargs: pytest.fail("unexpected assembly"))
    with pytest.raises(ValueError, match=message):
        runner.run_transient_scenario("transient_cases", "circulator_trip", condition_override=override, write=False)


def test_fluid_inertia_loop_count():
    inputs = load_inputs("transient_cases", "power_change", assumptions=ASSUME)
    import dataclasses
    inp = dataclasses.replace(inputs, condition=dict(inputs.condition, fluid_inertia=True))
    b = build_system(inp, mode="steady")
    fi = b.active_models["fluid_inertia"]
    assert fi["loops"] == 2                                   # 유량 지정 순환기 → 노심 병렬 3유로의 독립 루프 2개
    circ = dict(inp.condition["circulator"], boundary_type="inertia")
    b2 = build_system(dataclasses.replace(inp, condition=dict(inp.condition, circulator=circ)), mode="steady")
    assert b2.active_models["fluid_inertia"]["loops"] == 3     # 주 루프 + 병렬 2
    assert sum(n.startswith("inertia.q") for n in b2.system.registry.names) == 3


@pytest.fixture(scope="module")
def power_change():
    return run_transient_scenario("transient_cases", "power_change", assumptions=ASSUME, write=False,
                                  settings_override={"t_end_s": 40.0}, log=lambda *a: None)


def test_prescribed_power_change_and_conservation(power_change):
    rep = power_change
    assert rep.verification.residual_norm < 1e-6
    assert "core.power.reference" not in rep.verification.calibrated
    t = rep.result.t
    output = [rep.built.parts["power"].total(t_i) for t_i in t]
    np.testing.assert_allclose(output, 350e6 * np.interp(t, [10.0, 15.0], [1.0, 0.8]))
    bal = rep.result.balance
    assert bal["mass_error_rel_max"] < 1e-6 and bal["energy_error_rel_end"] < 1e-3
    assert rep.judgement["pass"]
    vs = rep.verification_status()
    assert vs["code_complete"] and not vs["data_validated"]           # test_only 입력 사용 → 자료 검증 아님
    md = rep.metadata()
    assert md["active_models"]["core_power"]["mode"] == "specified_total"
    assert "SG 헬륨 관군 cross flow 상관식 (이번 구현 제외)" not in md["exclusions"]   # SG-0 사례


def test_feature_matrix_all_selected_models_hold_steady():
    rep = run_transient_scenario("transient_cases", "feature_matrix", assumptions=ASSUME, write=False,
                                 settings_override={"t_end_s": 5.0}, log=lambda *a: None)
    act = rep.built.active_models
    assert act["sg"]["model_level"] == "SG-R" and act["rccs"]["model_level"] == "RCCS-1"
    assert act["rpv"]["model"] == "multi_radial" and act["bypass"]["model"] == "calibrated_parallel"
    assert {"hs_hs09_floor", "hs_hs09_lower_head", "hs_hs10", "hs_hs11", "hs_hs13"} <= set(act)
    assert "core.fluid.bypass_K_cal" in rep.verification.calibrated and "sg.reduced.h_ref" in rep.verification.calibrated
    s0 = rep.summary_initial
    assert s0["helium_inventory_model_kg"] == pytest.approx(2585.0, rel=1e-6)     # 재고량 기반 정상 초기화
    assert s0["helium_inventory_stagnant_kg"] == 0.0                               # 정체 공간이 보존 재고에 포함
    out0 = rep.built.system.outputs(0.0, rep.result.y[0])
    assert out0["core.fluid.bypass_fraction"] == pytest.approx(0.11, rel=1e-6)    # K_cal로 분율 재현
    y0, y1 = rep.result.y[0], rep.result.y[-1]
    s = rep.built.system.registry.scale_vector()
    assert np.max(np.abs(y1 - y0) / s) < 1e-5                                      # 무외란 유지
    assert rep.result.balance["mass_error_rel_max"] < 1e-9
    assert "SG 헬륨 관군 cross flow 상관식 (이번 구현 제외)" in rep.built.exclusions


@pytest.mark.skipif(not SLOW, reason="HTGR_SLOW=1에서만 (수 분)")
def test_circulator_trip_coastdown_vs_similarity_solution():
    rep = run_transient_scenario("transient_cases", "circulator_trip", assumptions=ASSUME, write=False,
                                 settings_override={"t_end_s": 20.0}, log=lambda *a: None)
    comp = rep.built.parts["main_circulator"]
    w0 = rep.verification.calibrated["main_circulator.omega0"]
    tau = comp.inertia * comp.rated_speed ** 2 / (comp.rated_torque() * w0)
    ctx = rep.built.system.context
    for t, y in zip(rep.result.t, rep.result.y):
        if 1.0 < t < 11.0:
            assert float(ctx.get(y, comp.key("omega"))) == pytest.approx(w0 / (1 + (t - 1.0) / tau), rel=0.03)
    ev = {e.name: e for e in rep.result.events}
    assert ev["scram_low_flow"].fired_at == pytest.approx(ev["scram_low_flow"].detected_at + 0.5)
    assert rep.result.balance["mass_error_rel_max"] < 1e-5


def _with(inputs, **cond):
    import dataclasses
    from system.builder import _deep_merge
    return dataclasses.replace(inputs, condition=_deep_merge(inputs.condition, cond))


CTRL = {"name": "outlet_T_ctl", "actuator": "main_circulator.flow",
        "measured": {"state": "lower_plenum.h_he", "transform": "helium_temperature"},
        "setpoint": {"type": "hold_initial", "offset": {"type": "step", "at_s": 2.0, "before": 0.0, "after": -10.0}},
        "kp": 2.0, "ki": 0.2, "direction": "reverse",            # 출구 온도가 높으면 유량 증가
        "u_min": 100.0, "u_max": 200.0, "rate_limit_per_s": 2.0, "tau_s": 1.0}


def test_controller_conflict_is_rejected():
    inputs = load_inputs("steady_state", "system_loop", assumptions=ASSUME)
    bad = _with(inputs, circulator={"mass_flow_signal": 150.0}, controllers=[CTRL])
    with pytest.raises(ValueError, match="controller conflict"):
        build_system(bad, mode="steady")
    with pytest.raises(ValueError, match="controller conflict"):
        build_system(_with(inputs, controllers=[CTRL, dict(CTRL, name="second")]), mode="steady")


def test_flow_controller_lowers_core_outlet_temperature():
    import dataclasses
    from system.simulation import settings_from_scenario, solve_steady, verify_steady
    from system.transient import TransientSettings, integrate
    inputs = _with(load_inputs("steady_state", "system_loop", assumptions=ASSUME), controllers=[CTRL])
    st = settings_from_scenario(inputs)
    ver = verify_steady(solve_steady(build_system(inputs, mode="steady"), st), st)
    assert "outlet_T_ctl.measured0" in ver.calibrated
    res = integrate(ver.built, ver.y, TransientSettings(30.0, 0.01, 1e-4, 1e-4, 5.0), [], log=lambda *a: None)
    reg = ver.built.system.registry
    u = np.array([float(reg.get(y, "outlet_T_ctl.u")) for y in res.t * 0 + res.y]) if False else \
        np.array([float(reg.get(y, "outlet_T_ctl.u")) for y in res.y])
    assert np.allclose(u[res.t < 2.0], 157.1, atol=1e-6)               # 정상 유지 (설정값 = 정상 측정값)
    assert u[-1] > 157.1 and np.max(np.diff(u) / np.maximum(np.diff(res.t), 1e-12)) <= 2.0 * 1.001  # 변화율 한계
    T_out = [float(ver.built.system.outputs(t, y)["core.fluid.T_outlet_mixed"]) for t, y in zip(res.t, res.y)]
    assert T_out[-1] < T_out[0] - 3.0                                   # 유량 증가로 출구 온도 하강
