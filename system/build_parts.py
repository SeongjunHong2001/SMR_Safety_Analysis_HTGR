"""builder 장치 생성 함수. system/builder.py의 build_system이 부른다.

각 함수는 조건(conditions.<c>)의 모드 선택을 읽어 장치를 만들고, 정상(steady)·과도(transient) 차이를 처리한다.
선택 가능한 모드는 builder.MODE_CHOICES에 모았고, 미확보 입력은 check_inputs가 실행 전에 한꺼번에 보고한다.
여기서는 입력이 있다고 보고 만들며, 빠진 값은 각 모델이 ModelInputMissing으로 멈춘다.

SG-R 조립 주석 (요구 문구)
    이번 구현에서는 헬륨 관군 cross flow 상관식을 제외한다.
    헬륨에서 전열관으로의 열전달은 지정 관벽 온도와 유효 열전달계수를 사용하는 축약 모델로 계산한다.
    SG 2차측 물·증기 유동과 상변화는 계산 범위에 포함하지 않는다.
"""
from __future__ import annotations

import math

import numpy as np

from models._inputs import ModelInputMissing
from models.boundary import BreakFlow, InjectionBoundary, ReliefValve, ideal_gas_mass_flux
from models.compressor import Compressor
from models.compressor.performance import QuadraticPerformance
from models.core.power import FissionDecayCorePower, SpecifiedCorePower
from models.heat_exchanger import HeatExchanger
from models.heat_exchanger.coupling import SG0Coupling
from models.heat_exchanger.reduced import (ReducedSGCoupling, RetainedSecondary, SpecifiedWall, StoredWall,
                                           WallTemperatureBoundary)
from models.heat_exchanger.secondary_side import FixedTemperatureWaterSink
from models.heat_exchanger.wall import NoStorageWall
from models.heat_exchanger.water_cooler import WaterCooledHX, counterflow_lmtd
from models.heat_structure import FluidSurfaceLink, HeatStructure, RadiationToBoundaryLink
from models.plenum.stagnant import StagnantVolume
from models.rccs.rccs import RCCS, AirProperties, RCCS0Sink
from models.thermal_link import ThermalLink
from models.valve import Valve
from physics import neutronics as nk
from system.signals import Constant, Table, make_signal


def _get(mapping, dotted):
    node = mapping
    for part in dotted.split("."):
        if not isinstance(node, dict) or part not in node:
            return None
        node = node[part]
    return node


def signal(ctx, spec, name, default=None):
    """조건 값 → 신호 (없으면 default). 신호 은행에 이름으로 등록한다."""
    if spec is None:
        if default is None:
            return None
        spec = default
    sig = make_signal(spec, f"{ctx.where}.{name}")
    ctx.signals.add(name, sig)
    return sig


# =====================================================================
# 노심 출력
# =====================================================================
def make_power(ctx, solid, power_override=None):
    cond, op = ctx.cond, ctx.op
    reactor = cond.get("reactor") or {}
    P0 = float(reactor["thermal_power_W"])
    mode = reactor.get("power_mode", "specified_total")
    dist = op["reactor"]["power_distribution"]
    counts = {label: int(_get(ctx.geo, f"core.channels.{label}.fuel_columns"))
              for label in ("average", "hot") if _get(ctx.geo, f"core.channels.{label}.fuel_columns") is not None}
    if dist.get("type") == "uniform":
        ctx.model_assumptions.append("노심 출력분포 균일 [가정] (operation.yaml reactor.power_distribution, 첨두계수 "
                                     f"{dist.get('hot_channel_peaking_factor')})")
    if mode == "specified_total":
        hist = reactor.get("power_history")
        if power_override is not None:
            Q = power_override
        else:
            Q = P0 if hist is None else signal(ctx, hist, "reactor.power_fraction").scaled(P0)
        shutdown = None
        has_shutdown = any(event.get("action") == "core.power.shutdown"
                           for event in cond.get("events") or () if isinstance(event, dict))
        if has_shutdown:
            if power_override is not None or hist is not None:
                raise ValueError(f"{ctx.where}: core.power.shutdown conflicts with another power history")
            profile = reactor.get("shutdown_power_history", op["reactor"].get("shutdown_power_history"))
            shutdown = make_signal(profile, f"{ctx.where}.reactor.shutdown_power_history")
            if (not isinstance(shutdown, Table) or len(shutdown.values) < 2
                    or shutdown.t_s[0] != 0 or shutdown.values[0] != 1
                    or min(shutdown.values) < 0 or np.any(np.diff(shutdown.values) > 0)
                    or shutdown.values[-1] >= 1):
                raise ValueError(f"{ctx.where}.reactor.shutdown_power_history: give a decreasing fractional "
                                 "table starting at t=0, fraction=1, with nonnegative values")
        pw = SpecifiedCorePower(solid, dist, Q, column_counts=counts, shutdown_history=shutdown)
        ctx.active["core_power"] = {"mode": mode, "P0_W": P0,
                                    "history": None if not callable(Q) else getattr(Q, "describe", lambda: "callable")()}
        if shutdown is not None:
            ctx.actions["core.power.shutdown"] = pw.start_shutdown
            history = shutdown.describe()
            if isinstance(profile, dict) and "source" in profile:
                history["source"] = profile["source"]
            ctx.active["core_power"]["shutdown_history"] = history
        return pw
    if mode != "fission_plus_decay":
        raise ValueError(f"{ctx.where}.reactor.power_mode must be specified_total or fission_plus_decay")
    fission = reactor.get("fission_source", "point_kinetics")
    decay = reactor.get("decay_source", "groups")
    kin_cfg = op["reactor"].get("kinetics") or {}
    kinetics = feedback = None
    if fission == "point_kinetics":
        state = reactor.get("kinetics_core_state")
        cs = (kin_cfg.get("core_states") or {}).get(state)
        if cs is None:
            raise ModelInputMissing(f"{ctx.where}.reactor.kinetics_core_state must name operation.yaml "
                                    f"reactor.kinetics.core_states ({sorted(kin_cfg.get('core_states') or {})})")
        dn = kin_cfg["delayed_neutron_groups"]
        kinetics = nk.DelayedNeutronData(float(cs["beta"]), tuple(dn["relative_abundance"]),
                                         tuple(dn["decay_constants_per_s"]), float(kin_cfg["generation_time_s"]),
                                         source=f"{dn.get('source')}; β {state}")
        coefs = {k: nk.ReactivityCoefficient(value=float(v), source=kin_cfg["core_states"].get("coefficient_source", ""))
                 for k, v in cs["temperature_coefficients_per_kelvin"].items() if v is not None}
        skip = set(reactor.get("feedback_excluded") or ())
        coefs = {k: v for k, v in coefs.items() if k not in skip}
        if skip:
            ctx.model_assumptions.append(f"반응도 피드백 제외: {sorted(skip)} (시나리오 reactor.feedback_excluded)")
        feedback = nk.TemperatureFeedback(coefs)
    groups = None
    decay_signal = None
    if decay == "groups":
        dh = op["reactor"].get("decay_heat") or {}
        if dh.get("model") != "psid_table_4_2_15_fit":
            raise ModelInputMissing("operation.yaml reactor.decay_heat.model must be psid_table_4_2_15_fit")
        scale = float(reactor.get("decay_heat_scale", dh.get("scale", 1.0)))
        groups = nk.psid_decay_groups(scale)
    else:
        decay_signal = signal(ctx, reactor.get("decay_fraction"), "reactor.decay_fraction")
        if decay_signal is None:
            raise ModelInputMissing(f"{ctx.where}.reactor.decay_fraction (external decay heat history, fraction of P0)")
    history = reactor.get("operating_history", (op["reactor"].get("decay_heat") or {}).get("operating_history"))
    ext_rho = signal(ctx, reactor.get("external_reactivity"), "reactor.external_reactivity")
    fis_sig = signal(ctx, reactor.get("fission_fraction"), "reactor.fission_fraction") if fission == "specified" else None
    reference = None
    if not ctx.steady and fission == "point_kinetics":
        reference = ctx.calibrated.get("core.power.reference")
        if reference is None:
            raise ValueError("transient point kinetics needs calibrated['core.power.reference'] from the steady state")
    pw = FissionDecayCorePower(solid, dist, P_total0=P0, fission=fission, decay=decay, kinetics=kinetics,
                               feedback=feedback, decay_groups=groups, decay_fraction_signal=decay_signal,
                               history=history, external_reactivity=ext_rho, fission_signal=fis_sig,
                               scram=kin_cfg.get("scram"), steady=ctx.steady, reference=reference,
                               column_counts=counts)
    ctx.actions["core.power.scram"] = pw.trigger_scram
    ctx.active["core_power"] = pw.describe()
    if groups is not None and groups.fit_max_relative_error is not None:
        ctx.model_assumptions.append(f"붕괴열 PSID Table 4.2-15 맞춤 (최대 상대오차 {groups.fit_max_relative_error:.1%}, "
                                     "10 s 미만 외삽)")
    return pw


# =====================================================================
# 순환기
# =====================================================================
def _performance(ctx, comp_cfg, m):
    curve = comp_cfg.get("performance_curve") or {}
    missing = [k for k in ("c0", "c1", "c2", "rated_density_kg_m3") if curve.get(k) is None]
    if missing:
        raise ModelInputMissing(f"operation.yaml compressor.performance_curve.{missing} (M09)")
    return QuadraticPerformance(rated_speed=float(comp_cfg["initial_rotation_rate_rad_s"]), rated_mass_flow=m,
                                rated_density=float(curve["rated_density_kg_m3"]),
                                rated_pressure_rise=float(comp_cfg["rated_pressure_rise_Pa"]),
                                c0=float(curve["c0"]), c1=float(curve["c1"]), c2=float(curve["c2"]),
                                efficiency=float(comp_cfg["rated_efficiency"]))


def make_main_circulator(ctx, key, ini, m, *, m_dot_set=None):
    """주순환기. ``m_dot_set``(t → kg/s, 사건 실행기의 control_inputs)이 있으면 유량 지정 모드의 유량 신호로 쓴다."""
    cond, op = ctx.cond, ctx.op
    circ = cond.get("circulator") or {}
    btype = circ.get("boundary_type", "prescribed_mass_flow")
    heat_model = circ.get("heat_model", "cubic_similarity")
    comp_cfg = op["compressor"]
    common = dict(name=key, m_rated=m, initial=ini, heat_model=heat_model,
                  efficiency=comp_cfg.get("rated_efficiency"), steady=ctx.steady)
    if btype == "prescribed_mass_flow":
        if m_dot_set is not None and circ.get("mass_flow_signal") is not None:
            raise ValueError(f"{ctx.where}.circulator.mass_flow_signal conflicts with control_inputs.main_circulator.mass_flow")
        if m_dot_set is not None:
            m_set = m_dot_set                                  # 사건 실행기 입력 (t → kg/s)
        elif circ.get("mass_flow_signal") is not None:
            m_set = signal(ctx, circ["mass_flow_signal"], f"{key}.mass_flow")
        else:
            m_set = float(circ["mass_flow_kg_s"])              # 상수 지정 유량 (S0와 같은 float)
        comp = Compressor(comp_cfg, ctx.he, mode="prescribed_flow", m_dot_set=m_set, **common)
    elif btype == "speed":
        perf = _performance(ctx, comp_cfg, m)
        speed = signal(ctx, circ.get("speed_signal"), f"{key}.speed_fraction", default=1.0)
        given = circ.get("rotation_rate_rad_s") if circ.get("steady_initialization") == "speed" else None
        cal = {k.split(".", 1)[1]: v for k, v in ctx.calibrated.items() if k.startswith(f"{key}.")}
        comp = Compressor(comp_cfg, ctx.he, mode="performance", performance=perf, speed_schedule=speed,
                          speed_given=given, m_dot_set=None if given is not None else m, calibrated=cal, **common)
    elif btype == "inertia":
        perf = _performance(ctx, comp_cfg, m)
        I = _get(ctx.geo, "compressor.rotational_inertia_kg_m2")
        tq = comp_cfg.get("torque_curve") or {}
        model = comp_cfg.get("torque_model")
        if model == "homologous" and any(tq.get(k) is None for k in ("b0", "b1", "b2")):
            raise ModelInputMissing("operation.yaml compressor.torque_curve b0, b1, b2 (M09)")
        drive = signal(ctx, circ.get("drive_signal"), f"{key}.drive_fraction", default=1.0)
        given = circ.get("rotation_rate_rad_s") if circ.get("steady_initialization") == "speed" else None
        cal = {k.split(".", 1)[1]: v for k, v in ctx.calibrated.items() if k.startswith(f"{key}.")}
        comp = Compressor(comp_cfg, ctx.he, mode="coastdown_inertia", performance=perf, inertia=I,
                          drive_signal=drive, loss_torque_coefficient=comp_cfg.get("loss_torque_coefficient_N_m_s"),
                          torque_model=model, torque_coefficients=tq, speed_given=given,
                          m_dot_set=None if given is not None else m, calibrated=cal, **common)
    else:
        raise ValueError(f"{ctx.where}.circulator.boundary_type must be prescribed_mass_flow, speed or inertia")
    if m_dot_set is not None and btype != "prescribed_mass_flow":
        raise ValueError(f"control_inputs.main_circulator.mass_flow needs circulator.boundary_type prescribed_mass_flow "
                         f"(got {btype})")
    ctx.actions[f"{key}.trip"] = comp.trip
    ctx.steady_sources.append(comp)
    ctx.active[key] = {"mode": comp.mode, "boundary_type": btype, "heat_model": heat_model}
    if heat_model == "cubic_similarity":
        ctx.model_assumptions.append(f"{key}: He 가열 Q = Q_rated (ṁ/ṁ_rated)³ 근사 모드 (shaft_power 모드와 비교용)")
    return comp


def make_scs_circulator(ctx, key, ini):
    scs = ctx.cond.get("scs") or {}
    cfg = ctx.op.get("scs_circulator")
    if cfg is None:
        raise ModelInputMissing("operation.yaml scs_circulator (rated_heat_to_helium_W, rated_mass_flow_kg_s)")
    m_rated = float(cfg["rated_mass_flow_kg_s"])
    flow = signal(ctx, scs.get("helium_flow_kg_s"), f"{key}.mass_flow", default=0.0)
    comp = Compressor(cfg, ctx.he, name=key, mode="prescribed_flow", m_dot_set=flow, m_rated=m_rated,
                      initial=dict(ini, m_dot=float(flow(0.0))), heat_model="cubic_similarity", steady=ctx.steady)
    ctx.active[key] = {"mode": "prescribed_flow", "flow": flow.describe()}
    ctx.model_assumptions.append(f"{key}: SCS 순환기 성능곡선 미확보 → He 유량 지정 기동 이력 [가정 근사 모드]")
    return comp


# =====================================================================
# 밸브
# =====================================================================
def make_valve(ctx, key, cfg, ini, *, demand=None, m_nominal=None):
    if cfg is None:
        raise ModelInputMissing(f"geometry.yaml valve data for '{key}'")
    v = Valve(cfg, ctx.he, name=key, valve_type=cfg.get("type"), demand=demand, initial=ini, m_nominal=m_nominal,
              source=cfg.get("source", "geometry.yaml"), steady=ctx.steady)
    for act, fn in v.event_actions().items():
        if v.type != "check":
            ctx.actions[f"{key}.{act}"] = fn
    ctx.active[key] = v.describe()
    return v


# =====================================================================
# SG
# =====================================================================
def make_sg(ctx, sg_he, m):
    cond, op = ctx.cond, ctx.op
    level = _get(cond, "sg_heat_sink.model_level")
    if level == "SG-0":
        sink_cfg = op["boundaries"]["sg_heat_sink"]
        T_w = _get(cond, "sg_heat_sink.water_temperature_K")
        if T_w is not None and float(T_w) != float(sink_cfg["water_temperature_K"]):
            raise ValueError(f"{ctx.where}.sg_heat_sink.water_temperature_K differs from operation.yaml")
        if ctx.steady:
            sink = FixedTemperatureWaterSink(sink_cfg, helium_side=sg_he, calibrate_outlet_K=float(
                cond["sg_heat_sink"]["calibration_target_helium_outlet_K"]))
        else:
            U = ctx.calibrated.get("sg.secondary.U_overall")
            if U is None:
                raise ValueError("mode='transient' with SG-0 needs U_sg (the steady-state calibrated U)")
            sink = FixedTemperatureWaterSink(sink_cfg, helium_side=sg_he, U=float(U))
            ctx.parts["U_sg"] = float(U)
        hx = HeatExchanger(helium_side=sg_he, wall=NoStorageWall(n_cells=sg_he.n), secondary_side=sink,
                           coupling=SG0Coupling(sg_he, sink), name="sg")
        ctx.parts["sink"] = sink
        ctx.steady_sources.append(_SinkParams(sink))
        if not ctx.steady:
            ctx.actions["sg.secondary.isolate"] = sink.isolate
        ctx.balance.energy_sources["sg_removed_W"] = lambda t, y, c=ctx: -float(
            ctx.system().outputs(t, y)["sg.secondary.Q_removed"])
        ctx.active["sg"] = {"model_level": "SG-0"}
        return hx
    if level != "SG-R":
        raise NotImplementedError(f"{ctx.where}.sg_heat_sink.model_level {level!r} (SG-0, SG-R)")
    # 이번 구현에서는 헬륨 관군 cross flow 상관식을 제외한다.
    # 헬륨에서 전열관으로의 열전달은 지정 관벽 온도와 유효 열전달계수를 사용하는 축약 모델로 계산한다.
    # SG 2차측 물·증기 유동과 상변화는 계산 범위에 포함하지 않는다.
    red = dict(op["boundaries"].get("sg_reduced") or {})
    red.update(cond.get("sg_reduced") or {})
    hs = ctx.geo["heat_exchanger"]["helium_side"]
    z = np.asarray(hs["elevation_profile_m"], dtype=float)
    z_cells = 0.5 * (z[1:] + z[:-1])
    mode = red.get("wall_mode", "specified")
    offset = signal(ctx, red.get("wall_temperature_offset_K"), "sg.wall_temperature_offset_K")
    wall_T = ext_T = wall = None
    retained = red.get("retained_secondary")
    secondary = None
    if mode == "specified":
        wall_T = WallTemperatureBoundary(red.get("wall_temperature"), z_cells, offset=offset,
                                         source="operation.yaml boundaries.sg_reduced.wall_temperature")
        wall = SpecifiedWall(n_cells=sg_he.n)
    else:
        cw = red.get("computed_wall") or {}
        ext_T = WallTemperatureBoundary(cw.get("external_temperature"), z_cells, offset=offset)
        C = cw.get("heat_capacity_J_K")
        if C is None:
            raise ModelInputMissing("operation.yaml boundaries.sg_reduced.computed_wall.heat_capacity_J_K")
        wall = StoredWall(np.broadcast_to(np.asarray(C, dtype=float), (sg_he.n,)), initial_T=ext_T(0.0))
    if retained is not None:
        if mode != "computed":
            raise ValueError("SG-R retained_secondary requires wall_mode: computed")
        secondary = RetainedSecondary(retained["mass_kg"], retained["cv_J_kgK"],
                                      initial_T=ext_T(0.0), steady=ctx.steady)
    h_fixed = red.get("h_ref_W_m2K")
    if not ctx.steady and h_fixed is None:
        h_fixed = ctx.calibrated.get("sg.reduced.h_ref")
        if h_fixed is None:
            raise ValueError("transient SG-R needs calibrated['sg.reduced.h_ref'] from the steady state")
    coupling = ReducedSGCoupling(sg_he, wall_mode=mode, wall_T=wall_T, wall=wall if mode == "computed" else None,
                                 external_T=ext_T, external_G_W_m2K=(red.get("computed_wall") or {}).get(
                                     "external_conductance_W_m2K"),
                                 h_ref=h_fixed, calibrate_outlet_K=None if h_fixed is not None else float(
                                     red["calibration_target_helium_outlet_K"]),
                                 flow_exponent=red.get("flow_exponent"), m_ref=m, retained_secondary=secondary)
    hx = HeatExchanger(helium_side=sg_he, wall=wall, secondary_side=secondary, coupling=coupling, name="sg",
                       external_boundary=secondary is None)
    ctx.parts["sg_coupling"] = coupling
    ctx.steady_sources.append(coupling)
    ctx.balance.energy_sources["sg_removed_W"] = lambda t, y, c=ctx: -float(
        ctx.system().outputs(t, y)["sg.reduced.Q_removed"])
    ctx.active["sg"] = {"model_level": "SG-R", "wall_mode": mode, "flow_exponent": coupling.n,
                        "h_ref": "calibrated" if h_fixed is None else h_fixed}
    if isinstance(wall, StoredWall):
        ctx.balance.storage["sg_wall_J"] = (wall.heat_capacity, lambda y, c: wall.temperatures(y, c))
        if not ctx.steady:
            ctx.actions["sg.secondary.isolate"] = coupling.isolate
        ctx.active["sg"].update(wall_heat_capacity_J_K=float(wall.C.sum()),
                                external_conductance_W_m2K=float(cw["external_conductance_W_m2K"]))
    if secondary is not None:
        ctx.balance.storage["sg_retained_secondary_J"] = (
            secondary.heat_capacity, lambda y, c: secondary.temperatures(y, c))
        ctx.active["sg"]["retained_secondary_mass_kg"] = float(secondary.mass_kg.sum())
        ctx.model_assumptions.append("SG 격리 재고: 정격 물·증기 질량의 현열 저장, 셀별 질량·비열·열전달계수 근사")
    ctx.exclusions += ["SG 헬륨 관군 cross flow 상관식 (이번 구현 제외)",
                       "SG 2차측 물·증기 유동과 상변화 (계산 범위 밖)"]
    return hx


class _SinkParams:
    """SG-0 U 보정값을 steady_parameters로 내보낸다."""

    def __init__(self, sink):
        self.sink = sink

    def steady_parameters(self, y, context):
        return {"U_overall": self.sink.U(y, context)} if self.sink.calibrating else {}

    @property
    def name(self):
        return "sg.secondary"


# =====================================================================
# RCCS
# =====================================================================
def make_rccs(ctx, rpv):
    cond, op = ctx.cond, ctx.op
    level = _get(cond, "rccs.model_level")
    if level == "RCCS-0":
        T_s = signal(ctx, _get(cond, "rccs.boundary_temperature_K"), "rccs.boundary_temperature_K")
        sink = RCCS0Sink(ctx.geo["rccs"], rpv, ctx.sp, T_sink=T_s)
        link = sink.link()
        ctx.balance.energy_sources["rccs_removed_W"] = lambda t, y, c=ctx: float(
            np.sum(ctx.system()._trial_context(t, y).heat_rates["rpv_rccs.to_a"]))
        ctx.active["rccs"] = {"model_level": "RCCS-0", "T_sink": T_s.describe()}
        ctx.parts["rccs"] = sink
        return sink, link, None
    if level != "RCCS-1":
        raise NotImplementedError(f"{ctx.where}.rccs.model_level {level!r} (RCCS-0, RCCS-1)")
    amb = signal(ctx, _get(cond, "rccs.ambient_temperature_K") or op["boundaries"]["rccs"].get("ambient_temperature_K"),
                 "rccs.ambient_temperature_K")
    rc = RCCS(ctx.geo["rccs"], AirProperties(), vessel=rpv, solid_properties=ctx.sp, ambient_T=amb)
    ctx.balance.energy_sources["rccs_removed_W"] = lambda t, y, c=ctx: -float(
        rc.heat_to_ambient(t, y, ctx.system().context))
    ctx.balance.storage["rccs_panel_J"] = (rc.heat_capacity,
                                           lambda y, c: np.atleast_1d(c.get(y, rc.key("T_panel"))))
    ctx.active["rccs"] = {"model_level": "RCCS-1", "ambient": amb.describe(), "air": rc.air.source}
    ctx.parts["rccs"] = rc
    return rc, rc.link(), rc


# =====================================================================
# 열구조체
# =====================================================================
def index_overlap(n_s, n_f, reverse=False):
    """구조체 셀 n_s ↔ 유체 셀 n_f를 길이 비율로 대응 (W[i, j], 행 합 1). reverse면 유체 셀 순서가 반대."""
    xs = np.linspace(0.0, 1.0, n_s + 1)
    xf = np.linspace(0.0, 1.0, n_f + 1)
    W = np.clip(np.minimum(xs[1:, None], xf[None, 1:]) - np.maximum(xs[:-1, None], xf[None, :-1]), 0.0, None)
    W /= (xs[1:] - xs[:-1])[:, None]
    return W[:, ::-1] if reverse else W


def pipe_h_function(pipe, corr, W):
    """구조체 표면 h [W/(m²K)] (구조체 셀) = 상관식(유체 셀 상태를 W로 사상)."""
    def h(T_s, T_f, t, y, context):
        fs = pipe.coupling_state(t, y, context)
        state = {k: W @ fs[k] for k in ("m_dot", "T_bulk", "mu", "k", "cp", "rho")}
        state["T_wall"] = T_s
        geometry = dict(D_h=W @ fs["D_h"], A_flow=W @ fs["A_flow"], shape=fs["shape"][0])
        return np.asarray(corr.coefficient(state, geometry), dtype=float)
    return h


def make_heat_structures(ctx, rccs_boundary_T):
    """domain.heat_structures 중 노심·RPV·SG가 아닌 열구조체를 조건 heat_structure_treatment대로 만든다."""
    cond, geo = ctx.cond, ctx.geo
    models = geo.get("heat_structure_models") or {}
    treat = cond.get("heat_structure_treatment") or {}
    out = []
    for hs in [h for h in (_get(cond, "domain.heat_structures") or ()) if h not in ctx.core_modeled]:
        t = treat.get(hs)
        if t is None:
            raise ValueError(f"{ctx.where}.heat_structure_treatment.{hs} is missing: choose "
                             "{treatment: model} or {treatment: adiabatic, reason, basis} (미구현 단열을 막는다)")
        if t.get("treatment") == "adiabatic":
            if not t.get("reason") or t.get("basis") not in ("physical", "benchmark_definition", "missing_data"):
                raise ValueError(f"{ctx.where}.heat_structure_treatment.{hs}: adiabatic needs reason and basis "
                                 "(physical | benchmark_definition | missing_data)")
            ctx.adiabatic[hs] = {"reason": t["reason"], "basis": t["basis"]}
            continue
        if t.get("treatment") != "model":
            raise ValueError(f"{ctx.where}.heat_structure_treatment.{hs}.treatment must be model or adiabatic")
        keys = [k for k in models if k == hs or k.startswith(f"{hs}_")]
        if not keys:
            raise ModelInputMissing(f"geometry.yaml heat_structure_models has no entry for {hs}")
        for mk in keys:
            out.append(_make_one_structure(ctx, mk, models[mk], t, rccs_boundary_T))
    return out


def _side_fluid(ctx, node):
    key = ctx.unit_of.get(int(node))
    if key is None:
        raise ValueError(f"heat structure fluid node {node} is not in the domain")
    return key, ctx.units[key].kind


def _make_one_structure(ctx, mk, cfg, treat, rccs_boundary_T):
    cfg = dict(cfg)
    sides = {"inner": dict(cfg.get("inner") or {}), "outer": dict(cfg.get("outer") or {})}
    for side in sides:
        override = treat.get(f"{side}_adiabatic_reason")
        if override:
            sides[side] = {"adiabatic": override}
    name = f"hs_{mk.lower().replace('-', '')}"
    # 축방향 셀: 관 유체와 붙으면 그 관 셀 수
    n_axial = 1
    for side in ("inner", "outer"):
        s = sides[side]
        if s.get("node") is not None and s.get("correlation") == "pipe":
            key, _ = _side_fluid(ctx, s["node"])
            n_axial = max(n_axial, ctx.comps[key].n)
    L = cfg.get("length_m")
    if cfg.get("geometry") == "cylinder":
        cfg["z_faces"] = list(np.linspace(0.0, float(L), n_axial + 1))
    else:
        cfg["length_m"] = 1.0
    T_side = {}
    for side in ("inner", "outer"):
        s = sides[side]
        if s.get("node") is not None:
            key, _ = _side_fluid(ctx, s["node"])
            T = ctx.T_guess[key]
            T_side[side] = T[1] if isinstance(T, tuple) else T
    if not T_side:
        T_side = {"inner": ctx.T_guess[ctx.order[0]] if hasattr(ctx, "order") else 500.0}
    T0 = dict(inner=T_side.get("inner", T_side.get("outer")), outer=T_side.get("outer", T_side.get("inner")))
    inner_links, outer_links = [], []
    hs = HeatStructure(cfg, ctx.sp, name=name, initial=dict(T=T0),
                       inner_links=[(f"{name}_inner", "to_a")] if not sides["inner"].get("adiabatic") else [],
                       outer_links=[(f"{name}_outer", "to_a")] if not sides["outer"].get("adiabatic") else [],
                       inner_adiabatic_reason=sides["inner"].get("adiabatic"),
                       outer_adiabatic_reason=sides["outer"].get("adiabatic"),
                       source=f"geometry.yaml heat_structure_models.{mk}")
    links = []
    for side in ("inner", "outer"):
        s = sides[side]
        if s.get("adiabatic"):
            continue
        lname = f"{name}_{side}"
        if s.get("node") is not None:
            key, kind = _side_fluid(ctx, s["node"])
            fluid = ctx.comps[key]
            if s.get("correlation") == "pipe":
                if kind != "pipe":
                    raise ValueError(f"{mk}: correlation 'pipe' needs a pipe node (got {kind})")
                reverse = bool(s.get("reverse", False))
                W = index_overlap(hs.n_axial, fluid.n, reverse)
                link = FluidSurfaceLink(lname, hs, side, fluid_T=lambda t, y, c, f=fluid: f.coupling_state(t, y, c)[
                    "T_bulk"], h=pipe_h_function(fluid, ctx.corr, W), n_fluid=fluid.n)
                link.W = W
                ctx.pipe_heat.setdefault(key, []).append(f"{lname}.to_b")
            else:
                h = s.get("h_W_m2K")
                if h is None:
                    raise ModelInputMissing(f"geometry.yaml heat_structure_models.{mk}.{side}.h_W_m2K")
                plen = fluid if kind == "branch" else ctx.plenum_of(key)
                link = FluidSurfaceLink(lname, hs, side, fluid_T=lambda t, y, c, p=plen: np.array([float(
                    p.properties.temperature(c.get(y, p.p_sys_key), c.get(y, p.key("h_he"))))]), h=float(h), n_fluid=1)
                ctx.plenum_heat.setdefault(plen.name, []).append(f"{lname}.to_b")
            links.append(link.link())
        elif s.get("radiation_to") == "rccs":
            link = RadiationToBoundaryLink(lname, hs, side, T_boundary=rccs_boundary_T,
                                           emissivity=float(s.get("emissivity")))
            links.append(link.link())
            ctx.balance.energy_sources[f"{lname}_W"] = lambda t, y, ln=lname, c=ctx: float(
                np.sum(ctx.system()._trial_context(t, y).heat_rates[f"{ln}.to_a"]))
        elif s.get("temperature_K") is not None:
            # Fixed cavity boundary: equal-area gray enclosure plus convection.
            T_b, h = float(s["temperature_K"]), float(s["h_W_m2K"])
            eps, eps_b = float(s["emissivity"]), float(s["enclosure_emissivity"])
            if not (math.isfinite(T_b) and T_b > 0 and math.isfinite(h) and h >= 0
                    and 0 < eps <= 1 and 0 < eps_b <= 1):
                raise ValueError(f"{mk}.{side}: invalid fixed cavity boundary")
            link = RadiationToBoundaryLink(lname, hs, side, T_boundary=T_b,
                                           emissivity=1.0 / (1.0 / eps + 1.0 / eps_b - 1.0), h_conv=h)
            links.append(link.link())
            ctx.balance.energy_sources[f"{lname}_W"] = lambda t, y, ln=lname, c=ctx: float(
                np.sum(ctx.system()._trial_context(t, y).heat_rates[f"{ln}.to_a"]))
        else:
            raise ValueError(f"{mk}.{side}: give node (+ correlation or h_W_m2K), radiation_to or adiabatic")
    ctx.balance.storage[f"{name}_J"] = (hs.heat_capacity, lambda y, c, h=hs: h.temperatures(y, c))
    ctx.active[name] = hs.describe()
    return hs, links


# =====================================================================
# SCS 열교환기 (SCHE)
# =====================================================================
def make_sche(ctx, pipe):
    geo, op = ctx.geo, ctx.op
    sc = geo["scs"].get("sche") or {}
    ref = op["reference"]["scs_design_R19"]
    if sc.get("UA_design") != "from_design_point":
        raise ModelInputMissing("geometry.yaml scs.sche.UA_design must be from_design_point")
    he_in, he_out = ref["helium_temperature_K"]["inlet"], ref["helium_temperature_K"]["outlet"]
    w_in, w_out = ref["water_temperature_K"]["inlet"], ref["water_temperature_K"]["outlet"]
    m_he = float(ref["helium_mass_flow_kg_s"])
    Q = m_he * float(ctx.he.cp_const) * (he_in - he_out)
    UA = Q / counterflow_lmtd(he_in, he_out, w_in, w_out)
    water = op["boundaries"].get("scs_water") or {}
    scs = ctx.cond.get("scs") or {}
    m_w = signal(ctx, scs.get("water_flow_kg_s"), "scs.water_flow_kg_s", default=water.get("mass_flow_kg_s"))
    T_w = signal(ctx, scs.get("water_inlet_temperature_K"), "scs.water_inlet_temperature_K",
                 default=water.get("inlet_temperature_K"))
    hx = WaterCooledHX(pipe, UA_design=UA, m_he_design=m_he, flow_exponent=sc.get("flow_exponent"), water_flow=m_w,
                       water_inlet_T=T_w, cp_water=water.get("cp_J_kgK"), name="sche")
    ctx.pipe_heat.setdefault(pipe.name, []).append("sche.to_a")
    ctx.balance.energy_sources["sche_removed_W"] = lambda t, y, c=ctx: -hx.heat_removed(t, y, ctx.system().context)
    ctx.active["sche"] = {"UA_design_W_K": UA, "basis": "R19 Table 5.4-7 counterflow LMTD", "metal_storage": "neglected"}
    ctx.model_assumptions.append(f"SCHE 금속 축열 무시 [가정], UA 설계점 {UA / 1e3:.1f} kW/K (R19 Table 5.4-7 LMTD)")
    return hx


# =====================================================================
# 정체 공간·파단·주입 (플레넘 추가 포트)
# =====================================================================
def stagnant_specs(ctx):
    """state 모드면 [(이름, 체적, 연결 노드)]."""
    if (ctx.cond.get("stagnant_volumes") or "comparison_only") != "state":
        return []
    vols = _get(ctx.geo, "flow_network.stagnant_volumes") or {}
    out = []
    for name, v in vols.items():
        node = v.get("connected_node")
        if node is None or int(node) not in ctx.unit_of:
            raise ModelInputMissing(f"geometry.yaml flow_network.stagnant_volumes.{name}.connected_node in the domain")
        out.append((name, float(v["volume_m3"]), int(node)))
    return out


def make_stagnant(ctx, name, volume, p0):
    T = ctx.op["helium_inventory"]["stagnant_volume_temperature_K"]
    sv = StagnantVolume(f"stagnant_{name}", ctx.he, volume_m3=volume, temperature_K=float(T), initial_p=p0,
                        m_scale=1.0, source="geometry.yaml flow_network.stagnant_volumes")
    ctx.balance.energy_sources[f"stagnant_{name}_wall_W"] = lambda t, y, s=sv, c=ctx: s.wall_heat(
        t, y, ctx.system().context)
    return sv


def make_break(ctx, port):
    br = ctx.cond["break"]
    area = signal(ctx, br.get("area_m2"), "break.area_m2")
    pb = signal(ctx, br.get("back_pressure_Pa"), "break.back_pressure_Pa")
    comp = BreakFlow("break", port, ctx.he, area=area, discharge_coefficient=br.get("discharge_coefficient"),
                     back_pressure=pb, m_scale=10.0, source=br.get("source", ""))
    ctx.balance.mass_sources["break_kg_s"] = lambda t, y, c=ctx: comp.mass_rate(t, y, ctx.system().context)
    ctx.balance.energy_sources["break_enthalpy_W"] = lambda t, y, c=ctx: comp.enthalpy_rate(t, y, ctx.system().context)
    ctx.active["break"] = {"node": br.get("node"), "area": area.describe(), "Cd": comp.Cd, "back_pressure": pb.describe()}
    return comp


def make_relief(ctx, port):
    rv = ctx.cond["relief_valve"]
    pb = signal(ctx, rv.get("back_pressure_Pa"), "relief.back_pressure_Pa")
    area, cd = rv.get("flow_area_m2"), rv.get("discharge_coefficient")
    if rv.get("rated_flow_kg_s") is not None:
        if area is not None or cd is not None:
            raise ValueError("Specify rated relief flow or area and discharge coefficient")
        if any(rv.get(k) is None for k in ("rated_temperature_K", "setpoint_Pa")) or pb is None:
            raise ModelInputMissing("Rated relief flow needs rated temperature, setpoint and back pressure")
        p, T = float(rv["setpoint_Pa"]), float(rv["rated_temperature_K"])
        rate = float(rv["rated_flow_kg_s"])
        cp, cv = float(ctx.he.cp(p, T)), float(ctx.he.cv(p, T))
        flux, _ = ideal_gas_mass_flux(p, T, float(pb(0.0)), cp / cv, cp - cv)
        if not (math.isfinite(rate) and rate > 0.0 and flux > 0.0):
            raise ValueError("Rated relief flow and reference nozzle flux must be positive")
        area, cd = rate / flux, 1.0
    comp = ReliefValve("relief_valve", port, ctx.he, flow_area=area,
                       discharge_coefficient=cd, back_pressure=pb,
                       setpoint=rv.get("setpoint_Pa"), opening_band=rv.get("opening_band_Pa"),
                       stroke_time=rv.get("stroke_time_s"), reseat=rv.get("reseat_Pa"),
                       m_scale=10.0, steady=ctx.steady)
    ctx.parts["relief_valve"] = comp
    if comp.p_reseat is not None and not ctx.steady:
        ctx.actions["relief_valve.switch"] = comp.switch
    ctx.balance.mass_sources["relief_kg_s"] = lambda t, y, c=ctx: comp.mass_rate(t, y, ctx.system().context)
    ctx.balance.energy_sources["relief_enthalpy_W"] = lambda t, y, c=ctx: comp.enthalpy_rate(t, y, ctx.system().context)
    ctx.active["relief_valve"] = {k: rv[k] for k in ("node", "setpoint_Pa", "opening_band_Pa", "reseat_Pa",
                                                   "rated_flow_kg_s", "rated_temperature_K", "source") if k in rv}
    ctx.active["relief_valve"]["effective_flow_area_m2"] = float(cd * area)
    return comp


def make_injection(ctx, port, h_of_T):
    wi = ctx.cond["water_ingress"]
    m = signal(ctx, wi.get("mass_flow_kg_s"), "water_ingress.mass_flow_kg_s")
    T = signal(ctx, wi.get("temperature_K"), "water_ingress.temperature_K")
    if m is None or T is None:
        raise ModelInputMissing(f"{ctx.where}.water_ingress.mass_flow_kg_s and temperature_K signals")
    comp = InjectionBoundary("water_ingress", port, m_dot=m, h_in=lambda t: h_of_T(T(t)),
                             composition=wi.get("composition") or {"H2O": 1.0})
    ctx.balance.mass_sources["injection_kg_s"] = lambda t, y, c=ctx: comp.mass_rate(t, y, ctx.system().context)
    ctx.balance.energy_sources["injection_enthalpy_W"] = lambda t, y, c=ctx: comp.enthalpy_rate(
        t, y, ctx.system().context)
    ctx.active["water_ingress"] = {"node": wi.get("node"), "mass_flow": m.describe(), "temperature": T.describe(),
                                   "composition": comp.composition}
    return comp


def rpv_link_helpers(ctx, rpv, he, r_ro, r_vi, eps_in, eps_out):
    """riser → RPV 링크의 고체 측 온도·직렬 컨덕턴스 (단일 노드 Vessel 또는 다절점 HeatStructure)."""
    from models.vessel.vessel import helium_gap_conductance
    gap = helium_gap_conductance(he, r_ro, r_vi, rpv.dz, eps_in, eps_out)
    if isinstance(rpv, HeatStructure):
        def solid_T(y, c):
            return rpv.surface_temperature(y, c, "inner")

        def series(Ts, Tf, p):
            Gg = gap(Ts, Tf, p)
            k = np.asarray(ctx.sp.conductivity("pressure_vessel", Ts), dtype=float)
            Gh = 1.0 / rpv._half_resistance(k, 0, 0)
            return Gg * Gh / (Gg + Gh)
        return solid_T, series
    return (lambda y, c: c.get(y, rpv.T_key)), gap
