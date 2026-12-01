"""builder 단독 시험: 입력 검사·가정 파일·연결부 표 조립·p_sys 소유·정상 조건 설정·포트 연결·출력 평탄화.

풀이는 하지 않는다 (조립만, 각 0.1 s 안팎). 실제 정상해는 test_s0_core_benchmark.py / test_s0_system_loop.py.
"""
import copy
import dataclasses
import shutil
from pathlib import Path

import numpy as np
import pytest
import yaml

from interfaces.state_registry import StateRegistry
from models._inputs import ModelInputMissing
from system.builder import MissingInputsError, build_system, check_inputs, load_inputs
from system.simulation import flatten_names, residual_pattern, settings_from_scenario

ROOT_CONFIG = Path(__file__).resolve().parents[2] / "config"
NODE_110 = "flow_network.nodes.mc_discharge_plenum.volume_m3"


@pytest.fixture(scope="module")
def loop_inputs():
    return load_inputs("steady_state", "system_loop")


def _config_with_null(tmp_path, dotted):
    """config 사본에서 geometry 키 하나를 null로 만든다 (가정 파일 기능 시험용)."""
    cfg = tmp_path / "config"
    (cfg / "scenarios").mkdir(parents=True)
    for name in ("operation.yaml", "scenarios/steady_state.yaml"):
        shutil.copyfile(ROOT_CONFIG / name, cfg / name)
    geo = yaml.safe_load((ROOT_CONFIG / "geometry.yaml").read_text(encoding="utf-8"))
    node = geo
    *path, leaf = dotted.split(".")
    for part in path:
        node = node[part]
    node[leaf] = None
    (cfg / "geometry.yaml").write_text(yaml.safe_dump(geo, allow_unicode=True), encoding="utf-8")
    return cfg


def test_missing_inputs_are_listed_with_file_key_and_condition(tmp_path):
    # S0 두 조건 모두 가정 없이 config만으로 조립된다 (#31·#32에서 M10·M11 등을 R19·R1 치수로 채움)
    assert check_inputs(load_inputs("steady_state", "system_loop")) == []
    assert check_inputs(load_inputs("steady_state", "core_benchmark")) == []
    cfg = _config_with_null(tmp_path, NODE_110)
    with pytest.raises(MissingInputsError) as err:
        build_system(load_inputs("steady_state", "system_loop", config_dir=cfg))
    assert "scenario 'steady_state' condition 'system_loop'" in str(err.value)
    assert [m.key for m in err.value.items] == [NODE_110] and isinstance(err.value, ModelInputMissing)
    assert err.value.items[0].note == "M10"
    # 노심 단독 조건은 영역 밖 노드의 null을 요구하지 않는다
    assert check_inputs(load_inputs("steady_state", "core_benchmark", config_dir=cfg)) == []
    # 메모리 안 사본도 같은 규칙
    inputs = load_inputs("steady_state", "core_benchmark")
    geo = copy.deepcopy(inputs.geometry)
    geo["core"]["channels"]["bypass"]["hydraulic_diameter_m"] = None
    del geo["core"]["channels"]["bypass"]["cell_hydraulic_diameter_m"]
    missing = check_inputs(dataclasses.replace(inputs, geometry=geo))
    assert [(m.file, m.key) for m in missing] == [("config/geometry.yaml", "core.channels.bypass.hydraulic_diameter_m")]


def test_assumptions_fill_only_nulls_and_are_recorded(tmp_path):
    cfg = _config_with_null(tmp_path, NODE_110)
    fill = tmp_path / "fill.yaml"
    fill.write_text(yaml.safe_dump({"meta": {"status": "test"}, "geometry": {"flow_network": {"nodes": {
        "mc_discharge_plenum": {"volume_m3": 46.25}}}}}), encoding="utf-8")
    inputs = load_inputs("steady_state", "system_loop", config_dir=cfg, assumptions=[fill])
    assert check_inputs(inputs) == []
    assert {a.key: a.value for a in inputs.assumptions} == {"geometry." + NODE_110: 46.25}
    assert inputs.files["assumptions[0]"].endswith("fill.yaml")
    built = build_system(inputs)
    assert [a.key for a in built.assumptions_used] == ["geometry." + NODE_110]
    assert built.describe()["assumptions"][0]["value"] == 46.25
    # 노심 단독 조건에서는 영역 밖 가정으로 따로 기록
    bench = build_system(load_inputs("steady_state", "core_benchmark", config_dir=cfg, assumptions=[fill]))
    assert bench.assumptions_used == () and bench.describe()["assumptions_outside_domain"] == ["geometry." + NODE_110]
    bad = tmp_path / "bad.yaml"
    bad.write_text(yaml.safe_dump({"geometry": {"flow_network": {"nodes": {"riser": {"flow_area_m2": 9.9}}}}}),
                   encoding="utf-8")
    with pytest.raises(ValueError, match="would replace the sourced value"):
        load_inputs("steady_state", "system_loop", assumptions=[bad])
    odd = tmp_path / "odd.yaml"
    odd.write_text(yaml.safe_dump({"solver": {"dt": 1.0}}), encoding="utf-8")
    with pytest.raises(ValueError, match="unsupported top-level keys"):
        load_inputs("steady_state", "system_loop", assumptions=[odd])


def test_loop_is_assembled_from_the_junction_table(loop_inputs):
    built = build_system(loop_inputs)
    assert built.flow_order == ("main_circulator", "mc_discharge_plenum", "cold_annulus", "rv_inlet_mcss", "riser",
                                "upper_plenum", "core", "lower_plenum", "hot_duct", "sg_inlet_plenum", "sg",
                                "sg_outlet_plenum", "sg_annulus_riser", "mc_inlet_mlsv")
    names = [c[0] for c in built.connections]
    assert "J06_J08" in names and "J09_J11" in names          # 병렬 노심 유로 → 연결 하나
    assert not any("J15" in c[3] for c in built.connections)  # SG 내부 FSH → EES
    assert not any(j in ("J20", "J21", "J22", "J23") for c in built.connections for j in c[3])   # SCS 닫힘
    # Core·HeatExchanger 상위만 Assembly에 등록, 하위 상태 이중 등록 없음
    comps = [c.name for c in built.system.components]
    assert "core" in comps and "sg" in comps and "core.fluid" not in comps
    assert len({id(c) for c in built.inventory}) == len(built.inventory) == 13
    assert built.parts["fluid"] in built.inventory and built.parts["sg_he"] in built.inventory
    assert built.assumptions_used == () and loop_inputs.assumptions == ()
    assert built.parts["mc_discharge_plenum"].V == 46.25 and built.parts["mc_inlet_mlsv"].V == 2.60   # R19 Fig. 5.3-4
    assert any("HS-09" in s for s in built.model_assumptions) and any("350" in s for s in built.model_assumptions)


@pytest.mark.parametrize(("condition", "rccs_level", "temperature"), [
    (None, "RCCS-1", 294.15),
    ("rccs0_reference", "RCCS-0", 303.15),
])
def test_s2_cooling_models_and_isolation(condition, rccs_level, temperature):
    inputs = load_inputs("06_S2_PCC_input", condition, assumptions=(
        "config/assumptions/mhtgr350_literature_estimates.yaml", "config/calibration/s0_pressure_loss_K.yaml",
    ))
    built = build_system(inputs, mode="transient",
                         calibrated={"sg.reduced.h_ref": 2550.0, "core.fluid.bypass_K_cal": 39.1})
    assert built.active_models["rccs"]["model_level"] == rccs_level
    rccs_temperature = "ambient" if rccs_level == "RCCS-1" else "T_sink"
    assert built.active_models["rccs"][rccs_temperature]["value"] == pytest.approx(temperature)
    assert ("rccs_panel_J" in built.balance.storage) == (rccs_level == "RCCS-1")
    assert built.active_models["sg"]["model_level"] == "SG-R"

    registry = built.system.registry
    wall = built.parts["sg"].wall
    assert registry.spec(wall.T_key).kind == "differential"
    assert registry.spec(wall.T_key).size == built.parts["sg_he"].n
    assert "sg_wall_J" in built.balance.storage
    isolate = built.actions["sg.secondary.isolate"]
    assert isolate.__self__ is built.parts["sg_coupling"]
    assert "sg_retained_secondary_J" in built.balance.storage
    assert built.parts["sg"].secondary_side.mass_kg.sum() == pytest.approx(6108.075, abs=0.001)
    relief = built.parts["relief_valve"]
    from system.transient import parse_events
    events = parse_events(inputs, built)
    assert events[-1].trigger == {"state": relief.port.p, "above": 7.18e6}
    assert relief.p_reseat == 6.10e6


def test_open_domain_boundaries():
    built = build_system(load_inputs("steady_state", "core_benchmark"))
    comps = [c.name for c in built.system.components]
    assert comps[:3] == ["bc_p_sys", "bc_J03", "bc_J12"]
    assert built.p_sys_owner == "bc_p_sys" and built.replaced_residual_id is None
    assert built.system.registry.size == 347


def test_p_sys_single_owner_and_steady_closure(loop_inputs):
    steady = build_system(loop_inputs, mode="steady")
    ids = steady.system.residual_ids()
    spec = steady.system.registry.spec("p_sys")
    assert spec.kind == "differential" and spec.owner == "primary_loop"
    assert steady.p_sys_owner == "lower_plenum" and steady.replaced_residual_id == "lower_plenum.mass"
    assert "lower_plenum.steady_pressure_closure" in ids and "lower_plenum.mass" not in ids
    assert "lower_plenum.pressure_reference" in ids                     # 국부 기준식은 정상 조건 설정과 별개
    with pytest.raises(ValueError, match="U_sg"):
        build_system(loop_inputs, mode="transient")
    transient = build_system(loop_inputs, mode="transient", U_sg=470.0)
    t_ids = transient.system.residual_ids()
    assert "lower_plenum.mass" in t_ids and not any(i.endswith("steady_pressure_closure") for i in t_ids)
    # 과도 시스템 = 정상 시스템 − SG-0 U 보정 미지수
    assert set(steady.system.registry.names) - set(transient.system.registry.names) == {"sg.secondary.U_overall"}
    # 시나리오가 교체 ID를 다르게 적으면 실패
    cond = copy.deepcopy(loop_inputs.condition)
    cond["pressure_closure"]["replaced_residual_id"] = "upper_plenum.mass"
    with pytest.raises(ValueError, match="replaced_residual_id"):
        build_system(dataclasses.replace(loop_inputs, condition=cond))


def test_domain_errors_are_reported(loop_inputs):
    cond = copy.deepcopy(loop_inputs.condition)
    cond["domain"]["nodes"].remove(110)                                 # J01·J02가 영역을 자름 → 경계 아님
    with pytest.raises(ValueError, match="neither closed nor a boundary"):
        build_system(dataclasses.replace(loop_inputs, condition=cond))
    cond = copy.deepcopy(loop_inputs.condition)
    cond["domain"]["nodes"].remove(210)                                 # 노심 유로 일부만
    with pytest.raises(ValueError, match="all core nodes"):
        build_system(dataclasses.replace(loop_inputs, condition=cond))
    cond = copy.deepcopy(loop_inputs.condition)
    cond["sg_heat_sink"]["model_level"] = "SG-1"
    with pytest.raises(NotImplementedError, match="SG-0"):
        build_system(dataclasses.replace(loop_inputs, condition=cond))
    bench = load_inputs("steady_state", "core_benchmark")
    cond = copy.deepcopy(bench.condition)
    cond["default_subcase"] = "2c"
    with pytest.raises(NotImplementedError, match="fluence"):
        build_system(dataclasses.replace(bench, condition=cond))


def test_run_settings_come_from_the_scenario(loop_inputs):
    s = settings_from_scenario(loop_inputs)
    assert s.sparse_jacobian and s.steady_residual_max == 1e-6 and s.hold.t_end_s == 10.0
    scen = copy.deepcopy(loop_inputs.scenario)
    del scen["solution"]["newton"]
    with pytest.raises(ModelInputMissing, match=r"steady_state\.yaml: missing solution\.newton"):
        settings_from_scenario(dataclasses.replace(loop_inputs, scenario=scen))


def test_flatten_names_uses_registry_shape_and_detects_duplicates():
    reg = StateRegistry()
    reg.register("a", kind="algebraic", initial=np.zeros(2), unit="K", shape=(2,))
    reg.register("b", kind="differential", initial=1.0, unit="Pa")
    reg.freeze()
    assert flatten_names(reg) == (["a[0]", "a[1]", "b"], ["K", "K", "Pa"])
    reg = StateRegistry()
    reg.register("a", kind="algebraic", initial=np.zeros(1), unit="K", shape=(1,))
    reg.register("a[0]", kind="algebraic", initial=0.0, unit="K")
    reg.freeze()
    with pytest.raises(ValueError, match="duplicate flattened"):
        flatten_names(reg)


def test_solid_sensible_energy_integrates_temperature_dependent_capacity():
    from validation.conservation import SOLID_T_REF_K, _sensible_energy
    C = lambda T: 2.0 + 0.01 * np.asarray(T)            # noqa: E731  C(T) 선형 → ∫ = 2ΔT + 0.005(T² − T_ref²)
    T = np.array([500.0, 1200.0])
    exact = np.sum(2.0 * (T - SOLID_T_REF_K) + 0.005 * (T ** 2 - SOLID_T_REF_K ** 2))
    assert _sensible_energy(C, T) == pytest.approx(exact, rel=1e-12)


def test_residual_pattern_keeps_cancelling_y_and_ydot_terms():
    # PR #11 검토 사례: F0 = y0 − 0.37 y1 + ẏ1, F1 = y1. y와 ẏ를 0.37 배율로 함께 섭동하면 (0,1)이 상쇄돼 빠졌다
    def F(t, y, ydot):
        return np.array([y[0] - 0.37 * y[1] + ydot[1], y[1]])

    P = residual_pattern(F, 0.0, np.zeros(2), np.zeros(2))
    assert P.tolist() == [[True, True], [False, True]]
    # 척도를 줘도 같다
    assert residual_pattern(F, 0.0, np.zeros(2), np.zeros(2), scale=np.array([1e3, 1e-2])).tolist() == P.tolist()


@pytest.mark.parametrize("key,value", [
    ("reactor.power_mode", "unknown_mode"),          # fission_plus_decay는 과도 모델에서 지원 (tests/transient)
    ("shutdown_cooling_operating", True),
    ("sg_heat_sink.mode", "boiling"),
    ("sg_heat_sink.calibrate", "unknown"),
    ("sg_heat_sink.nodes", [310]),
])
def test_unsupported_scenario_switches_are_not_ignored(loop_inputs, key, value):
    cond = copy.deepcopy(loop_inputs.condition)
    obj = cond
    *parents, leaf = key.split(".")
    for parent in parents:
        obj = obj[parent]
    obj[leaf] = value
    with pytest.raises(NotImplementedError):
        build_system(dataclasses.replace(loop_inputs, condition=cond))


def test_circulator_heat_mismatch_is_rejected(loop_inputs):
    cond = copy.deepcopy(loop_inputs.condition)
    cond["circulator"]["heat_to_helium_W"] *= 2
    with pytest.raises(ValueError, match="circulator.heat_to_helium_W differs"):
        build_system(dataclasses.replace(loop_inputs, condition=cond))


@pytest.mark.parametrize("key,value", [("jacobian", "sparse_typo"), ("fallback", "pseudo_transient")])
def test_unsupported_solver_choices_are_not_ignored(loop_inputs, key, value):
    scen = copy.deepcopy(loop_inputs.scenario)
    scen["solution"][key] = value
    with pytest.raises((ValueError, NotImplementedError), match=key):
        settings_from_scenario(dataclasses.replace(loop_inputs, scenario=scen))


def test_structural_pattern_covers_nonzero_rates_and_changed_temperature(loop_inputs):
    from solvers.jacobian import finite_difference_jacobian
    from system.simulation import jacobian_pattern

    built = build_system(loop_inputs, mode="transient", U_sg=474.0)
    system, reg = built.system, built.system.registry
    y = reg.initial_state()
    pattern = jacobian_pattern(system, 0, y, np.zeros_like(y))
    scales, rscales = reg.scale_vector(), system.residual_scales()
    rng = np.random.default_rng(12)
    trial = y + 0.001 * scales * rng.normal(size=y.size)
    rate = 0.01 * scales * rng.normal(size=y.size)
    z = trial / scales
    fun = lambda x: system.residual(1, x * scales, rate + (x - z) * scales) / rscales
    dense = finite_difference_jacobian(fun, z)
    colored = finite_difference_jacobian(fun, z, sparsity=pattern).toarray()
    assert np.max(np.abs(dense[~pattern])) < 1e-8
    assert np.max(np.abs(dense - colored) / np.maximum(1.0, np.abs(dense))) < 2e-5
    # The aggregate core connection reads the individual channel end flows.
    row = system.residual_ids().index("lower_plenum.energy")
    fluid = built.parts["fluid"]
    for channel in fluid.channels:
        column = reg.spec(fluid._ck(channel, "m_dot_fluid_face")).indices.stop - 1
        assert pattern[row, column]


@pytest.mark.parametrize("plenum_name,side,port_label,edge,flows", [
    ("upper_plenum", "inlet", "outlet", 0, (2., -2., 0.)),
    ("lower_plenum", "outlet", "inlet", -1, (-2., 2., 0.)),
])
def test_core_plenum_energy_transport_with_zero_net_flow(loop_inputs, plenum_name, side, port_label, edge, flows):
    built = build_system(loop_inputs, mode="transient", U_sg=474.0)
    system, core, plenum = built.system, built.parts["fluid"], built.parts[plenum_name]
    registry = system.registry
    base = registry.initial_state()
    trial = base.copy()
    yp = np.zeros_like(base)
    for port in plenum.ports().values():
        base[registry.spec(port.m_dot).indices] = 0.0
        trial[registry.spec(port.m_dot).indices] = 0.0
    connected = plenum.port(port_label)
    core_port = core.ports()[f"helium_{side}"]
    assert registry.get(trial, connected.m_dot) == 0
    for ch, m in zip(core.channels, flows):
        key = core._ck(ch, "m_dot_fluid_face")
        faces = registry.spec(key).indices
        base[faces] = 0.0
        trial[faces] = 0.0
        trial[faces][edge] = m
    trial[registry.spec(core._ck(core.channels[1], "h_he")).indices][edge] += 3e5
    trial[registry.spec(core_port.h_instream).indices] = registry.get(trial, plenum.key("h_he"))
    context = system._trial_context(0.0, trial)
    flux = core.boundary_energy_flux(trial, context, side)
    assert abs(flux) > 1e5
    row = plenum.residual_ids().index(plenum.key("energy"))
    assert plenum.residual(0.0, trial, yp, context)[row] - plenum.residual(0.0, base, yp, context)[row] == pytest.approx(flux)

    ids = core.residual_ids()
    core_residual = core.residual(0.0, trial, yp, context, heat_rate=np.zeros(sum(ch.n for ch in core.channels)))
    conservative = 0.0
    for ch in core.channels:
        h = registry.get(trial, core._ck(ch, "h_he"))
        for i in range(ch.n):
            j_mass = ids.index(core._ck(ch, f"mass[{i}]"))
            j_energy = ids.index(core._ck(ch, f"energy[{i}]"))
            conservative += core_residual[j_energy] + h[i] * core_residual[j_mass]
    assert conservative == pytest.approx(-flux)


@pytest.mark.parametrize("flow_kg_s", [0.0, -0.02, 0.02, -5e-7, 5e-7])
def test_stagnant_connections_conserve_enthalpy_transport(loop_inputs, flow_kg_s):
    inputs = dataclasses.replace(loop_inputs, condition={**loop_inputs.condition, "stagnant_volumes": "state"})
    built = build_system(inputs, mode="transient", U_sg=474.0)
    system, plenum = built.system, built.parts["upper_plenum"]
    registry = system.registry
    base = registry.initial_state()
    ydot = np.zeros_like(base)
    plenum_h = registry.get(base, plenum.key("h_he")) + 3e5
    base[registry.spec(plenum.key("h_he")).indices] = plenum_h
    for port in plenum.ports().values():
        base[registry.spec(port.m_dot).indices] = 0.0
        base[registry.spec(port.h_instream).indices] = plenum_h
        base[registry.spec(port.h_outflow).indices] = plenum_h

    mass_row = plenum.residual_ids().index(plenum.key("mass"))
    energy_row = plenum.residual_ids().index(plenum.key("energy"))
    base_context = system._trial_context(0.0, base)
    base_residual = plenum.residual(0.0, base, ydot, base_context)
    for name in ("stagnant_barrel_rpv_gap", "stagnant_uptps_upper_space"):
        volume = next(part for part in built.inventory if part.name == name)
        stagnant_port = volume.ports()["helium_port"]
        plenum_port = plenum.port(name)
        stagnant_h = registry.get(base, stagnant_port.h_outflow)
        assert abs(plenum_h - stagnant_h) > 1e5
        trial = base.copy()
        trial[registry.spec(plenum_port.m_dot).indices] = -flow_kg_s
        trial[registry.spec(plenum_port.h_instream).indices] = stagnant_h
        trial[registry.spec(stagnant_port.m_dot).indices] = flow_kg_s
        trial[registry.spec(stagnant_port.h_instream).indices] = plenum_h

        context = system._trial_context(0.0, trial)
        delta = plenum.residual(0.0, trial, ydot, context) - base_residual
        # Adding h times the mass residual converts the plenum equation to internal-energy form.
        flux_out_of_plenum = delta[energy_row] + plenum_h * delta[mass_row]
        # At fixed temperature, d(Mh - pV)/dt = h*dM/dt - V*dp/dt.
        pressure = registry.get(trial, volume.p_sys_key)
        p_dot = flow_kg_s / (volume.V * volume.properties.drho_dp(pressure, stagnant_h))
        storage_rate = stagnant_h * flow_kg_s - volume.V * p_dot
        wall_heat = built.balance.energy_sources[f"{name}_wall_W"](0.0, trial)
        assert flux_out_of_plenum == pytest.approx(storage_rate - wall_heat, abs=1e-8)
        if abs(flow_kg_s) >= 0.02 or flow_kg_s == 0.0:
            upstream_h = plenum_h if flow_kg_s > 0 else stagnant_h
            assert flux_out_of_plenum == pytest.approx(flow_kg_s * upstream_h, abs=1e-8)
