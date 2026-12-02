"""실행기: 입력 검사 → 정상해 → 과도 residual 재확인 → 정상 유지 → 지정 사건 과도 → 보존 진단 → 출력.

척도 구분
    상태 척도   registry.scale_vector()   — 유한차분 Jacobian 단계, 상태 변화량 비교
    residual 척도   system.residual_scales()  — Newton 수렴 판정과 residual 노름 (scaled ∞-노름)
풀이 설정은 시나리오 파일의 ``solution`` 절에서 읽는다. config/solver.yaml은 3변수 데모 전용이라 쓰지 않는다.

정상 초기화 (steady_state.yaml solution, docs/model.md)
    1. builder mode="steady": 폐루프는 p_sys 소유 플레넘의 질량식 1개를 p_sys − p0 = 0으로, SG-0 U는 보정 미지수
    2. ydot = 0 Newton (희소 Jacobian: builder가 선언한 블록 패턴, 없으면 두 점 유한차분 패턴 — jacobian_pattern)
    3. 검증: builder mode="transient"(원래 질량식, 보정 U 고정)에 정상해를 이름별로 옮겨 ydot = 0 residual을 다시 계산
    4. 과도 시스템에서 일치 초기화 후 DASSL로 무외란 유지 적분 — 정상해가 유지되는지와 전역 질량·에너지 수지 확인
"""
from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import yaml

from models._inputs import ModelInputMissing
from solvers import DASSL, IntegrationResult
from solvers.jacobian import finite_difference_jacobian
from solvers.initialization import consistent_initialize
from solvers.newton import NewtonOptions, newton_solve
from system.builder import (ROOT, BuiltSystem, build_system, fingerprint_of, load_inputs, steady_parameters,
                            validate_project_scope)
from system.progress import IntegrationProgress, load_progress_options
from system.scenarios import resolve_scenario_path, result_prefix, scenario_key, scenario_status_reason
from system.events import EventResult, InputSignal, event_settings
from validation import conservation

SG_U_KEY = "sg.secondary.U_overall"


class SimulationFailure(RuntimeError):
    """The requested calculation did not satisfy its numerical residual criterion."""


# =====================================================================
# 설정
# =====================================================================
@dataclass(frozen=True)
class HoldSettings:
    t_end_s: float
    dt_initial_s: float
    rtol: float
    atol: float
    max_step_s: float
    max_order: int = 5
    method: str = 'DASSL'


@dataclass(frozen=True)
class RunSettings:
    newton: NewtonOptions
    sparse_jacobian: bool
    steady_residual_max: float          # 정상해·검증 residual 허용 (scaled ∞-노름)
    hold: HoldSettings | None
    numerical_limits: dict = field(default_factory=dict)


def settings_from_scenario(inputs) -> RunSettings:
    """시나리오 ``solution`` 절 → RunSettings. 필요한 키가 없으면 파일·키를 적어 실패한다."""
    sol = inputs.scenario.get("solution") or {}
    sf = inputs.files["scenario"]

    def req(mapping, key, where):
        if not isinstance(mapping, dict) or mapping.get(key) is None:
            raise ModelInputMissing(f"{sf}: missing solution.{where}{key} (scenario '{inputs.scenario_name}')")
        return mapping[key]

    if req(sol, "method", "") not in {'solve_steady_state', 'steady_then_transient', 'transient'}:
        raise NotImplementedError(f"{sf}: unsupported solution.method {sol['method']!r}")
    nw = req(sol, "newton", "")
    newton = NewtonOptions(max_iter=int(req(nw, "max_iter", "newton.")), rtol=float(req(nw, "rtol", "newton.")),
                           atol=float(req(nw, "atol", "newton.")))
    acc = req(sol, "acceptance", "")
    supported = {"scaled_residual_max", "steady_energy_relative_max", "hold_drift_scaled_max",
                 "hold_mass_error_rel_max", "hold_energy_error_rel_max"}
    if set(acc) - supported:
        raise ValueError(f"{sf}: unknown solution.acceptance keys: {sorted(set(acc) - supported)}")
    for key, value in acc.items():
        if not np.isfinite(float(value)) or float(value) <= 0:
            raise ValueError(f"{sf}: solution.acceptance.{key} must be positive and finite")
    jacobian = req(sol, "jacobian", "")
    if jacobian not in ("sparse_finite_difference", "dense_finite_difference"):
        raise ValueError(f"{sf}: unsupported solution.jacobian {jacobian!r}")
    if sol.get("fallback") is not None:
        raise NotImplementedError(f"{sf}: solution.fallback is not implemented")
    hold = None
    h = sol.get("hold_transient")
    if h is not None:
        hold = HoldSettings(*(float(req(h, k, "hold_transient.")) for k in
                              ("t_end_s", "dt_initial_s", "rtol", "atol", "max_step_s")),
                            max_order=int(h.get("max_order", 5)), method=h.get("method", "DASSL"))
        if not np.isfinite(hold.t_end_s) or hold.t_end_s <= 0:
            raise ValueError(f"{sf}: solution.hold_transient.t_end_s must be positive and finite")
    return RunSettings(newton=newton, sparse_jacobian=jacobian == "sparse_finite_difference",
                       steady_residual_max=float(req(acc, "scaled_residual_max", "acceptance.")), hold=hold,
                       numerical_limits={k: float(v) for k, v in acc.items() if k != "scaled_residual_max"})


# =====================================================================
# 공통 도구
# =====================================================================
PATTERN_PERTURBATION = 1.0e-3     # 상태 척도 대비 (구조 패턴용 일반점)


def residual_pattern(residual, t, y, ydot, *, scale=None, perturb=PATTERN_PERTURBATION, seed=12345):
    """F_y와 F_ydot 비영 패턴의 합집합 + 대각 (bool 밀집 행렬).

    두 도함수를 따로 유한차분해 합친다. y와 ydot을 한 열에서 함께 섭동하면 F_y + c·F_ydot의 패턴이 되어,
    두 항이 상쇄되는 열(예: F0 = y0 − c·y1 + ẏ1)에서 각각 비영인 성분이 빠진다.
    F_y는 주어진 점과, 상태 척도 × ``perturb``만큼 고정 난수로 흔든 일반점에서 한 번 더 구해 합친다.
    초기 추정이 균일 엔탈피라 h − h_in = 0인 점에서는 ∂(에너지)/∂ṁ이 0이 되어 패턴에서 빠지고, 이후 Newton이
    부정확한 Jacobian으로 선형 수렴한다 (HS-11 추가로 드러남, 2026-11-30). perturb=0이면 주어진 점만 쓴다.
    ``scale``(상태 척도)로 나눈 변수에서 차분한다. 수치 관측일 뿐 구조 패턴을 보장하지 않는다
    (builder가 블록 의존성을 선언하면 jacobian_pattern이 그것을 쓴다).
    """
    y, ydot = np.asarray(y, dtype=float), np.asarray(ydot, dtype=float)
    s = np.ones_like(y) if scale is None else np.asarray(scale, dtype=float)
    J_y = finite_difference_jacobian(lambda z: residual(t, z * s, ydot), y / s, step_scales=1.0)
    J_ydot = finite_difference_jacobian(lambda z: residual(t, y, z * s), ydot / s, step_scales=1.0)
    pattern = (J_y != 0) | (J_ydot != 0) | np.eye(y.size, dtype=bool)
    if perturb:
        y_p = y + perturb * s * np.random.default_rng(seed).standard_normal(y.size)
        J_p = finite_difference_jacobian(lambda z: residual(t, z * s, ydot), y_p / s, step_scales=1.0)
        pattern |= J_p != 0
    return pattern


def jacobian_pattern(system, t, y, ydot, *, probe_zero_flow=False):
    """Use the builder's structural pattern if it declares one; otherwise the sampled pattern.

    A sampled derivative can miss couplings at equal temperatures/zero flow; residual_pattern therefore
    samples the initial point and a perturbed generic point. The current builder (transient models) does
    not declare component blocks: a full block pattern costs 380 vs 19 FD colors for S0 system_loop
    (2026-11-30), because the 287-state core block becomes dense.
    Local declarations may name a scalar state or use a (state key, flat index) pair.
    """
    if system.jacobian_sparsity is not None:
        return system.jacobian_sparsity.copy()
    pattern = residual_pattern(system.residual, t, y, ydot, scale=system.registry.scale_vector())
    if probe_zero_flow:
        # The high-flow probes see only the upstream stencil where the tanh
        # weight saturates. The zero-flow probe reveals both sides for reversal.
        scales = system.registry.scale_vector()
        y_low = y.copy()
        for name in system.registry.names:
            spec = system.registry.spec(name)
            if spec.unit == "kg/s":
                y_low[spec.indices] = 0.0
        low = finite_difference_jacobian(lambda z: system.residual(t, z * scales, ydot),
                                         y_low / scales, step_scales=1.0)
        pattern |= low != 0
    declared = {}
    for component in system.components:
        dependencies = getattr(component, "jacobian_dependencies", None)
        if dependencies is not None:
            declared.update(dependencies())
    if not declared:
        return pattern
    rows = {name: i for i, name in enumerate(system.residual_ids(t, y, ydot))}
    for name, keys in declared.items():
        for key in keys:
            if isinstance(key, str):
                columns = system.registry.spec(key).indices
            else:
                state, index = key
                spec = system.registry.spec(state)
                if not 0 <= index < spec.size:
                    raise ValueError(f"Jacobian dependency index {index} is outside {state}")
                columns = spec.indices.start + index
            pattern[rows[name], columns] = True
    return pattern


def scaled_norm(system, t, y, ydot):
    r, ids, scales = system.residual_details(t, y, ydot)
    z = np.abs(r / scales)
    i = int(np.argmax(z))
    return float(z[i]), ids[i]


def transfer_state(src: BuiltSystem, y_src, dst: BuiltSystem):
    """이름별로 상태를 옮긴다. dst의 모든 상태가 src에 있어야 한다 (src에만 있는 보정 미지수는 버린다)."""
    rs, rd = src.system.registry, dst.system.registry
    missing = [n for n in rd.names if n not in rs.names]
    if missing:
        raise ValueError(f"states missing in the source system: {missing[:5]}")
    y = rd.initial_state()
    for name in rd.names:
        y[rd.spec(name).indices] = np.asarray(rs.get(y_src, name), dtype=float).ravel()
    return y


# =====================================================================
# 단계
# =====================================================================
@dataclass
class SteadyResult:
    built: BuiltSystem
    y: np.ndarray
    residual_norm: float
    worst_residual_id: str
    newton_iterations: int
    wall_s: float


def solve_steady(built: BuiltSystem, settings: RunSettings, *, log=None) -> SteadyResult:
    system = built.system
    t0 = time.perf_counter()
    y0 = system.registry.initial_state()
    zero = np.zeros_like(y0)
    pattern = jacobian_pattern(system, 0.0, y0, zero) if settings.sparse_jacobian else None
    def progress(event):
        log(f"  [steady] Newton={event['iteration']}/{settings.newton.max_iter} "
            f"scaled_residual={event['residual_norm']:.3e} target={event['target']:.3e} "
            f"wall={time.perf_counter()-t0:.1f} s")

    sol = newton_solve(lambda y: system.residual(0.0, y, zero), y0, options=settings.newton,
                       residual_scale=system.residual_scales(), jacobian_sparsity=pattern,
                       progress=progress if log is not None else None)
    iterations = sol.iterations
    norm, worst = scaled_norm(system, 0.0, sol.x, zero)
    # Newton 기준은 첫 residual에 비례(atol + rtol·max(1, r0))해 큰 r0에서 느슨하게 멈출 수 있다. 직전 해에서 다시
    # 시작해 (r0가 작아짐) 절대 허용 아래로 내려가게 한다 (최대 3회).
    for _ in range(3):
        if norm <= settings.steady_residual_max:
            break
        sol = newton_solve(lambda y: system.residual(0.0, y, zero), sol.x, options=settings.newton,
                           residual_scale=system.residual_scales(), jacobian_sparsity=pattern,
                           progress=progress if log is not None else None)
        iterations += sol.iterations
        norm, worst = scaled_norm(system, 0.0, sol.x, zero)
    sol.iterations = iterations
    if norm > settings.steady_residual_max:
        raise SimulationFailure(f"steady state not converged: scaled residual {norm:.3e} at {worst} "
                           f"(> {settings.steady_residual_max:g})")
    return SteadyResult(built, sol.x, norm, worst, sol.iterations, time.perf_counter() - t0)


@dataclass
class Verification:
    built: BuiltSystem                 # 과도 시스템 (원래 질량식, 보정값 고정)
    y: np.ndarray
    residual_norm: float
    worst_residual_id: str
    U_sg: float | None
    calibrated: dict = field(default_factory=dict)   # 정상 → 과도 보정값 (builder.steady_parameters)
    initial_ydot: np.ndarray | None = None


def verify_steady(steady: SteadyResult, settings: RunSettings, *, power=None, control_inputs=None) -> Verification:
    """Transfer stored states and calibrations, then compute consistent initial rates.

    Finite irradiation histories need nonzero decay-group rates even when the
    thermal initial state was obtained from a steady balance.
    """
    cal = steady_parameters(steady.built, steady.y)
    U = cal.get(SG_U_KEY)
    bt = build_system(steady.built.inputs, mode="transient", calibrated=cal, power=power,
                      control_inputs=control_inputs)
    y = transfer_state(steady.built, steady.y, bt)
    zero = np.zeros_like(y)
    norm, worst = scaled_norm(bt.system, 0.0, y, zero)
    yp = zero
    if norm > settings.steady_residual_max:
        pattern = jacobian_pattern(bt.system, 0.0, y, zero) if settings.sparse_jacobian else None
        mask = bt.system.registry.differential_mask()
        history_rates = np.zeros_like(mask)
        for key in bt.system.registry.names:
            if key.endswith(".d_hat"):
                history_rates[bt.system.registry.spec(key).indices] = True
        z_order = np.concatenate((np.flatnonzero(~mask), np.flatnonzero(mask)))
        for _ in range(4):
            y, yp = consistent_initialize(bt.system.residual, 0.0, y, mask, ydot_guess=yp,
                                         options=settings.newton, residual_scale=bt.system.residual_scales(),
                                         jacobian_sparsity=None if pattern is None else pattern[:, z_order])
            # Only decay inventories may evolve at the initial operating point.
            # Keep the existing steady thermal/hydraulic verification meaningful.
            yp[~history_rates] = 0.0
            norm, worst = scaled_norm(bt.system, 0.0, y, yp)
            if norm <= settings.steady_residual_max:
                break
    if norm > settings.steady_residual_max:
        raise SimulationFailure(f"steady solution fails the transient residual: {norm:.3e} at {worst}")
    return Verification(bt, y, norm, worst, U, cal, yp)


@dataclass
class HoldResult:
    result: object                     # solvers.IntegrationResult
    ydot0_differential_max: float      # 일치 초기화 후 미분 상태 변화율 최대 (scaled, 1/s)
    drift_scaled_max: float            # 유지 적분 끝 상태 변화 (상태 척도) 최대
    balance: dict
    wall_s: float


def run_hold(ver: Verification, hold: HoldSettings, settings: RunSettings, *, log=None,
             progress_options=None) -> HoldResult:
    """검증된 정상해에서 무외란 과도를 적분한다."""
    system = ver.built.system
    reg = system.registry
    t0 = time.perf_counter()
    mask = reg.differential_mask()
    scales = system.residual_scales()
    pattern = (jacobian_pattern(system, 0.0, ver.y, np.zeros_like(ver.y)) if settings.sparse_jacobian else None)
    s = reg.scale_vector()
    solver = DASSL(dt=hold.dt_initial_s, max_order=hold.max_order, rtol=hold.rtol, atol=hold.atol,
                   max_step=hold.max_step_s, residual_scale=scales, method=hold.method)
    # The integrator performs consistent initialization and reorders the pattern itself.
    result = solver.solve(system.residual, t_span=(0.0, hold.t_end_s), y0=ver.y, differential_mask=mask,
                          jacobian_sparsity=pattern,
                          preflight=lambda t, y, yd, cj: system.validate_for_solve(t, y, yd, cj=cj,
                                                                                   jacobian_sparsity=pattern),
                          progress=IntegrationProgress(log, progress_options) if log is not None else None)
    ydot_max = float(np.max(np.abs(result.ydot[0, mask] / s[mask]))) if mask.any() else 0.0
    drift = float(np.max(np.abs(result.y[-1] - result.y[0]) / s))
    if log is not None:
        log('  [hold] integration complete; checking mass/energy conservation...')
    balance = conservation.transient_balance(ver.built, result.t, result.y)
    return HoldResult(result, ydot_max, drift, balance, time.perf_counter() - t0)


# =====================================================================
# 결과 요약과 비교
# =====================================================================
def _port_p(built, key, side):
    comp = built.parts[key]
    port = comp.port(side) if hasattr(comp, "port") else comp.ports()[f"helium_{side}"]
    return port.p


SUMMARY_OUTPUTS = {
    "fuel_temperature_max_K": "core.solid.T_fuel_max",
    "core_outlet_temperature_K": "core.fluid.T_outlet_mixed",
    "rpv_temperature_max_K": "rpv.T_max",
}


def summary(built: BuiltSystem, t, y, *, outputs=None, inventory_mass=None, boundary_terms=None) -> dict:
    """시나리오 outputs·comparison에 대응하는 주요 결과 (SI)."""
    system, reg = built.system, built.system.registry
    out = system.outputs(t, y) if outputs is None else outputs
    get = lambda k: float(reg.get(y, k))  # noqa: E731
    s = {"p_sys_Pa": get("p_sys"), **{key: float(out[name]) for key, name in SUMMARY_OUTPUTS.items()}}
    # 연료 최고온도 위치: 컴팩트 평균(노드)과 컴팩트 중심(정상 근사) 각각. TRISO 입자 모델은 없다
    solid = built.parts.get("solid")
    if solid is not None:
        z = np.asarray(built.inputs.geometry["core"]["elevation_profile_m"], dtype=float)
        zc = 0.5 * (z[1:] + z[:-1])
        for basis, suffix in (("compact_average", "T_fuel"), ("compact_center", "T_compact_center")):
            best = None
            for col in solid.columns:
                arr = np.asarray(out[f"core.solid.{col.label}.{suffix}"], dtype=float)
                i = int(np.argmax(arr))
                if best is None or arr[i] > best[0]:
                    cell = int(np.flatnonzero(col.fuel)[i])
                    best = (float(arr[i]), col.label, cell, float(zc[cell]))
            s[f"fuel_temperature_max_{basis}_K"] = best[0]
            s[f"fuel_temperature_max_{basis}_location"] = {"channel": best[1], "cell": best[2], "z_m": best[3]}
    # He 재고: 모델 유로 체적(과도 질량 보존 진단과 같은 정의)과, 정체 공간을 더한 비교용 총재고 추정을 따로 둔다
    m_model = conservation.helium_mass(built, t, y) if inventory_mass is None else inventory_mass
    stagnant = conservation.stagnant_helium_mass(built, t, y)
    s["helium_inventory_model_kg"] = m_model
    s["helium_inventory_stagnant_kg"] = stagnant["mass_kg"]
    s["helium_inventory_total_estimate_kg"] = m_model + stagnant["mass_kg"]
    bal = conservation.boundary_rates(built, t, y) if boundary_terms is None else boundary_terms
    s["rccs_heat_removal_W"] = bal["rccs_removed_W"]
    order = built.flow_order
    up = next(k for k in order if order[(order.index(k) + 1) % len(order)] == "core")
    down = order[(order.index("core") + 1) % len(order)]
    s["core_inlet_temperature_K"] = float(out[f"{up}.T_he"]) if f"{up}.T_he" in out else None
    s["pressure_drop_plenum_to_plenum_Pa"] = get(f"{up}.p_fluid_cell") - get(f"{down}.p_fluid_cell")
    s["core_pressure_drop_Pa"] = s["pressure_drop_plenum_to_plenum_Pa"]
    for ch in built.parts["fluid"].channels:
        s[f"channel_mass_flow_kg_s.{ch.label}"] = float(out[f"core.fluid.{ch.label}.m_dot_inlet"])
    dz = np.abs(np.diff(np.asarray(built.inputs.geometry["core"]["elevation_profile_m"], dtype=float)))
    T_barrel = np.asarray(out["core.solid.core_barrel.T"], dtype=float)
    s["core_barrel_temperature_avg_K"] = float(T_barrel @ dz / dz.sum()) if T_barrel.shape == dz.shape else None
    if "sg" in built.parts:
        s["sg_heat_removal_W"] = bal["sg_removed_W"]
        if "sg.secondary.U_overall" in out:
            s["sg_overall_U_W_m2K"] = float(out["sg.secondary.U_overall"])
        if "sg.reduced.h_ref" in out:
            s["sg_helium_h_ref_W_m2K"] = float(out["sg.reduced.h_ref"])
        s["sg_helium_outlet_temperature_K"] = float(np.asarray(out["sg.helium.T_he"])[-1])
    if "main_circulator" in built.parts:
        s["circulator_pressure_rise_Pa"] = float(out["main_circulator.pressure_rise"])
        s["circulator_heat_W"] = bal["circulator_heat_W"]
        s["circulator_inlet_pressure_Pa"] = get(_port_p(built, "main_circulator", "inlet"))
    if "sg_inlet_plenum" in built.parts:
        s["sg_inlet_pressure_Pa"] = get("sg_inlet_plenum.p_fluid_cell")
    return s


def compare(built: BuiltSystem, values: dict) -> dict:
    """조건의 comparison(참고값)과 acceptance(판정)를 계산값과 나란히 둔다."""
    cond = built.inputs.condition
    rows = {}
    for k, ref in (cond.get("comparison") or {}).items():
        if isinstance(ref, (int, float)) and k in values and values[k] is not None:
            rows[k] = {"reference": float(ref), "computed": values[k], "difference": values[k] - float(ref)}
    accept = {}
    for k, limit in (cond.get("acceptance") or {}).items():
        if k not in values or values[k] is None:
            raise ValueError(f"unknown or unavailable acceptance quantity: {k}")
        if not np.isfinite(float(limit)):
            raise ValueError(f"acceptance.{k} limit must be finite")
        accept[k] = {"limit": float(limit), "computed": values[k],
                     "pass": bool(np.isfinite(values[k]) and values[k] <= float(limit))}
    return {"comparison": rows, "acceptance": accept}


def numerical_checks(report):
    """Evaluate configured numerical limits; skipped hold checks stay explicitly unassessed."""
    values = {"steady_energy_relative_max": report.energy_balance["relative_imbalance"]}
    if report.hold is not None:
        values.update(hold_drift_scaled_max=report.hold.drift_scaled_max,
                      hold_mass_error_rel_max=report.hold.balance["mass_error_rel_max"],
                      hold_energy_error_rel_max=report.hold.balance["energy_error_rel_max"])
    checks = {}
    for key, limit in report.settings.numerical_limits.items():
        value = values.get(key)
        checks[key] = {"limit": limit, "computed": value,
                       "pass": None if value is None else bool(np.isfinite(value) and value <= limit)}
    return checks


# =====================================================================
# 출력
# =====================================================================
def flatten_names(registry):
    """Registry 이름/shape → CSV 열 이름과 단위. 평탄화한 이름이 겹치면 오류."""
    cols, units = [], []
    for name in registry.names:
        spec = registry.spec(name)
        if spec.shape:
            for idx in np.ndindex(*spec.shape):
                cols.append(f"{name}[{','.join(map(str, idx))}]")
                units.append(spec.unit)
        else:
            cols.append(name)
            units.append(spec.unit)
    if len(set(cols)) != len(cols):
        dup = sorted({c for c in cols if cols.count(c) > 1})
        raise ValueError(f"duplicate flattened output names: {dup[:5]}")
    return cols, units


def _flatten_outputs(out: dict):
    flat = {}
    for k, v in out.items():
        a = np.asarray(v, dtype=float)
        if a.ndim == 0:
            flat[k] = float(a)
        else:
            for idx in np.ndindex(*a.shape):
                flat[f"{k}[{','.join(map(str, idx))}]"] = float(a[idx])
    return flat


def _output_unit(name: str):
    leaf = name.split("[")[0].rsplit(".", 1)[-1]
    for prefix, unit in (("T_", "K"), ("Q_", "W"), ("m_dot", "kg/s"), ("U_overall", "W/(m2 K)"),
                         ("pressure_rise", "Pa"), ("p", "Pa")):
        if leaf.startswith(prefix):
            return unit
    return None


def _code_version():
    def git(*args):
        try:
            return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, timeout=10).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            return ""
    commit = git("rev-parse", "HEAD")
    return {"commit": commit or None, "branch": git("rev-parse", "--abbrev-ref", "HEAD") or None,
            "dirty": bool(git("status", "--porcelain", "--untracked-files=no")) if commit else None}


def _sha256(rel):
    p = ROOT / rel
    return hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None


def _jsonable(v):
    if isinstance(v, dict):
        return {k: _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, (np.floating, np.integer, np.bool_)):
        return v.item()
    return v


def write_outputs(report, out_dir: Path) -> dict:
    """상태·출력 시계열 CSV 두 개와 메타데이터 JSON을 쓴다."""
    out_dir.mkdir(parents=True, exist_ok=True)
    built = report.transient.built if report.transient is not None else report.steady.built
    if report.event_transient is not None:
        built = report.event_transient.built
    reg, system = built.system.registry, built.system
    if report.event_transient is not None:
        ts, ys = report.event_transient.result.t, report.event_transient.result.y
    elif report.hold is not None:
        ts, ys = report.hold.result.t, report.hold.result.y
    else:
        ts, ys = np.array([0.0]), np.array([report.transient.y if report.transient else report.steady.y])
    base = result_prefix(built.inputs.scenario_name, built.inputs.condition_name)
    cols, units = flatten_names(reg)
    paths = {"states": out_dir / f"{base}_states.csv", "outputs": out_dir / f"{base}_outputs.csv",
             "meta": out_dir / f"{base}_meta.json"}
    with paths["states"].open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_s", *cols])
        for t, y in zip(ts, ys):
            w.writerow([repr(float(t)), *(repr(float(v)) for v in y)])
    flat_rows = [_flatten_outputs(system.outputs(t, y)) for t, y in zip(ts, ys)]
    if report.event_transient is not None:
        for t, row in zip(ts, flat_rows):
            row['control.Q_core_W'] = report.event_transient.schedule(t)
            row['control.power_fraction'] = row['control.Q_core_W'] / report.event_transient.schedule.initial_W
            if 'main_circulator.mass_flow' in report.event_transient.signals:
                row['control.m_dot_kg_s'] = report.event_transient.signals['main_circulator.mass_flow'](t)
    out_cols = list(flat_rows[0])
    with paths["outputs"].open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_s", *out_cols])
        for t, row in zip(ts, flat_rows):
            w.writerow([repr(float(t)), *(repr(row[c]) for c in out_cols)])
    meta = report.metadata()
    meta["files"] = {k: p.name for k, p in paths.items()}
    meta["units"] = {"time_s": "s", **dict(zip(cols, units))}
    meta["output_units_inferred"] = {c: _output_unit(c) for c in out_cols}
    if report.event_transient is not None:
        meta['output_units_inferred']['control.power_fraction'] = '1'
    paths["meta"].write_text(json.dumps(_jsonable(meta), ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    return paths


# =====================================================================
# 묶음 실행
# =====================================================================
@dataclass
class RunReport:
    steady: SteadyResult
    transient: Verification | None
    hold: HoldResult | None
    settings: RunSettings
    summary: dict = field(default_factory=dict)
    checks: dict = field(default_factory=dict)
    energy_balance: dict = field(default_factory=dict)
    started_utc: str = ""
    paths: dict = field(default_factory=dict)
    progress_logging: dict = field(default_factory=dict)
    event_transient: object = None

    def metadata(self) -> dict:
        b = self.steady.built
        relevant = b.describe()
        hold = None
        if self.hold is not None:
            r = self.hold.result
            hold = {"t_end_s": float(r.t[-1]), "accepted_steps": int(len(r.orders)), "rejected_steps": int(r.rejected_steps),
                    "error_test_failures": int(r.error_test_failures), "newton_failures": int(r.newton_failures),
                    "max_order": int(max(r.orders)) if len(r.orders) else 0,
                    "newton_iterations_total": int(np.sum(r.newton_iterations)),
                    "ydot0_differential_scaled_max": self.hold.ydot0_differential_max,
                    "drift_scaled_max": self.hold.drift_scaled_max,
                    "mass_error_rel_max": self.hold.balance["mass_error_rel_max"],
                    "energy_error_rel_max": self.hold.balance["energy_error_rel_max"],
                    "wall_s": self.hold.wall_s, "method": r.method}
        return {"kind": "HTGR event transient" if self.event_transient else "HTGR primary system run (S0 steady state)",
                'event_transient': self.event_transient.metadata() if self.event_transient else None,
                "started_utc": self.started_utc,
                "progress_logging": self.progress_logging,
                "code_version": _code_version(),
                "input_sha256": {k: _sha256(v) for k, v in b.inputs.files.items()},   # 원시 파일 해시 (출처 기록용)
                "input_fingerprint": fingerprint_of(b.inputs),                        # 유효 입력값 지문
                **relevant,
                "unknowns": {"steady": b.system.registry.size,
                             "transient": self.transient.built.system.registry.size if self.transient else None},
                "solver": {"steady": {"newton_iterations": self.steady.newton_iterations,
                                      "scaled_residual_max": self.steady.residual_norm,
                                      "worst_residual_id": self.steady.worst_residual_id,
                                      "sparse_jacobian": self.settings.sparse_jacobian, "wall_s": self.steady.wall_s},
                           "verification": None if self.transient is None else
                           {"scaled_residual_max": self.transient.residual_norm,
                            "worst_residual_id": self.transient.worst_residual_id, "U_sg_fixed": self.transient.U_sg},
                           "hold_transient": hold},
                "summary": self.summary, "energy_balance_steady": self.energy_balance, **self.checks,
                "note": "PSID·벤치마크 값은 참고 비교이며 판정은 acceptance만. 가정 목록(assumptions, model_assumptions) 확인"}


def run_scenario(scenario="steady_state", condition=None, *, assumptions=(), config_dir=None, hold=True,
                 output_dir=None, write=True, log=print) -> RunReport:
    if log is print:
        log = lambda message: print(message, flush=True)
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    scen_path = resolve_scenario_path(scenario, config_dir)
    head = yaml.safe_load(scen_path.read_text(encoding="utf-8")) if scen_path.is_file() else None
    if head is None:
        raise FileNotFoundError(f"scenario file not found: {scen_path}")
    if not isinstance(head, dict):
        raise ValueError(f'{scen_path.name}: YAML top level must be a mapping')
    restriction = scenario_status_reason(head, scenario_key(scen_path, config_dir))
    if restriction:
        raise NotImplementedError(f'{scen_path.name}: {restriction}')
    if head.get("id") != "S0" and (head.get('solution') or {}).get('method') != 'steady_then_transient':
        raise NotImplementedError(f"{scen_path.name}: only the S0 steady-state runner is implemented "
                                  f"(scenario id {head.get('id')!r} needs an event/scenario runner)")
    inputs = load_inputs(scenario, condition, config_dir=config_dir, assumptions=assumptions)
    validate_project_scope(inputs)
    settings = settings_from_scenario(inputs)
    events = event_settings(inputs, settings)
    if events is not None and not hold:
        raise ValueError('--no-hold cannot skip the pre-event steady history of an event scenario')
    progress_options = load_progress_options(config_dir)
    log(f'  [progress] every {progress_options.every_steps} accepted steps; settings: {progress_options.settings_file}')
    built = build_system(inputs, mode="steady")
    d = built.describe()
    log(f"[{scenario}/{inputs.condition_name}] built: {built.system.registry.size} unknowns, "
        f"{len(d['assumptions'])} [가정] input(s), {len(d['calibration'])} calibrated K from "
        f"{[v for k, v in inputs.files.items() if k.startswith(('assumptions', 'calibration'))]}")
    log('  [steady] starting Newton solve...')
    steady = solve_steady(built, settings, log=log)
    log(f"  steady: {steady.newton_iterations} Newton iterations, scaled residual {steady.residual_norm:.2e}, "
        f"{steady.wall_s:.1f} s")
    log('  [verification] rebuilding transient equations and checking residual...')
    ver = verify_steady(steady, settings)
    log(f"  verification (transient residual, ydot=0): {ver.residual_norm:.2e} at {ver.worst_residual_id}")
    report = RunReport(steady, ver, None, settings, started_utc=started)
    report.progress_logging = {'basis': 'accepted_steps', 'every_steps': progress_options.every_steps,
                               'settings_file': progress_options.settings_file,
                               'settings_sha256': progress_options.settings_sha256}
    if hold and settings.hold is not None:
        report.hold = run_hold(ver, settings.hold, settings, log=log, progress_options=progress_options)
        r = report.hold.result
        log(f"  hold transient 0–{r.t[-1]:g} s: {len(r.orders)} steps ({r.rejected_steps} rejected), "
            f"drift {report.hold.drift_scaled_max:.2e}, mass err {report.hold.balance['mass_error_rel_max']:.1e}, "
            f"energy err {report.hold.balance['energy_error_rel_max']:.1e}, {report.hold.wall_s:.1f} s")
    report.summary = summary(ver.built, 0.0, ver.y)
    report.energy_balance = conservation.steady_energy_balance(ver.built, 0.0, ver.y)
    if events is not None:
        report.event_transient = run_events(ver, report.hold, settings, events, log=log,
                                            progress_options=progress_options)
        report.summary = report.event_transient.final_summary
    report.checks = compare(ver.built, report.summary)
    report.checks["numerical_acceptance"] = numerical_checks(report)
    if report.event_transient is not None:
        for key, row in report.checks['acceptance'].items():
            peak = report.event_transient.extrema[key]
            row.update(computed=peak['max'], time_s=peak['max_time_s'], scope='whole_history',
                       **{'pass': peak['max'] <= row['limit']})
        for key, limit in events['acceptance'].items():
            value = report.event_transient.balance[key]
            report.checks['numerical_acceptance']['transient_' + key] = {
                'computed': value, 'limit': limit, 'pass': bool(np.isfinite(value) and value <= limit)}
    report.checks["passed"] = all(row["pass"] is not False for group in ("acceptance", "numerical_acceptance")
                                  for row in report.checks[group].values())
    report.checks["hold_verified"] = report.hold is not None
    if write:
        report.paths = write_outputs(report, Path(output_dir) if output_dir else ROOT / "output" / "results")
        log(f"  wrote: {', '.join(str(p) for p in report.paths.values())}")
    return report

def run_events(ver, hold, settings, config, *, log, progress_options=None):
    started = time.perf_counter()
    signals = config['signals']
    schedule = signals.get('core.power') or InputSignal('core.power', 'W',
        ((0.0, float(ver.built.inputs.condition['reactor']['thermal_power_W'])),
         (config['t_end_s'], float(ver.built.inputs.condition['reactor']['thermal_power_W']))))
    built = build_system(ver.built.inputs, mode='transient', calibrated=ver.calibrated, control_inputs=signals)
    system = built.system
    initial = transfer_state(ver.built, hold.result.y[-1], built)
    pattern = jacobian_pattern(system, hold.result.t[-1], initial, np.zeros_like(initial))
    boundaries = config['boundaries']
    pieces, segments, left = [hold.result], [], float(hold.result.t[-1])
    for right in boundaries:
        if right <= left:
            continue
        log(f'  [event] segment {left:g} -> {right:g} s; '
            f'power {schedule(left)/1e6:g} -> {schedule(right)/1e6:g} MW; SG U fixed')
        # Integrate to the left limit at a step. The following segment's
        # consistent initialization applies the new command at the same time.
        controls = {name: (lambda t, signal=signal, edge=right:
                    signal(np.nextafter(edge, -np.inf) if t == edge and edge in signal.jumps else t))
                    for name, signal in signals.items()}
        segment_built = build_system(ver.built.inputs, mode='transient', calibrated=ver.calibrated,
                                     control_inputs=controls)
        segment_system = segment_built.system
        solver = DASSL(dt=config['dt_initial_s'], rtol=config['rtol'], atol=config['atol'],
                       max_step=config['max_step_s'], max_order=config.get('max_order', 5),
                       residual_scale=system.residual_scales(), newton_options=settings.newton,
                       method=config.get('method', 'DASSL'))
        piece = solver.solve(segment_system.residual, t_span=(left, right), y0=initial,
                             differential_mask=segment_system.registry.differential_mask(), jacobian_sparsity=pattern,
                             progress=IntegrationProgress(log, progress_options, label='transient',
                                                          step_offset=sum(len(p.orders) for p in pieces)))
        pieces.append(piece)
        segments.append({'start_s': left, 'end_s': right, 'accepted_steps': len(piece.orders), 'method': piece.method,
                         'rejected_steps': piece.rejected_steps})
        initial, left = piece.y[-1], right
    # At a step boundary retain one CSV row with the right-side algebraic
    # state. Differential states remain continuous through initialization.
    ys = [p.y.copy() for p in pieces]
    yps = [p.ydot.copy() for p in pieces]
    jumps = {t for signal in signals.values() for t in signal.jumps}
    left_limits = {float(p.t[-1]): p.y[-1].copy() for p in pieces if p.t[-1] in jumps}
    for i in range(1, len(pieces)):
        ys[i - 1][-1] = ys[i][0]
        yps[i - 1][-1] = yps[i][0]
    result = IntegrationResult(
        t=np.concatenate([p.t if i == 0 else p.t[1:] for i, p in enumerate(pieces)]),
        y=np.vstack([row if i == 0 else row[1:] for i, row in enumerate(ys)]),
        ydot=np.vstack([row if i == 0 else row[1:] for i, row in enumerate(yps)]),
        newton_iterations=np.concatenate([p.newton_iterations for p in pieces]),
        method=' + '.join(dict.fromkeys(p.method for p in pieces)),
        orders=np.concatenate([p.orders for p in pieces]), error_norms=np.concatenate([p.error_norms for p in pieces]),
        error_test_failures=sum(p.error_test_failures for p in pieces),
        newton_failures=sum(p.newton_failures for p in pieces))
    log('  [transient] checking full history and post-event mass/energy balance...')
    whole = conservation.transient_balance(built, result.t, result.y, left_limits=left_limits)
    mask = result.t >= hold.result.t[-1]
    post = conservation.transient_balance(built, result.t[mask], result.y[mask], left_limits=left_limits)
    values = [summary(built, t, y) for t, y in zip(result.t, result.y)]
    extrema = {}
    keys = set(ver.built.inputs.condition.get('acceptance') or {}) | {
        'fuel_temperature_max_K', 'rpv_temperature_max_K', 'core_outlet_temperature_K', 'p_sys_Pa'}
    for key in keys:
        series = np.asarray([v[key] for v in values])
        lo, hi = int(series.argmin()), int(series.argmax())
        extrema[key] = {'min': float(series[lo]), 'min_time_s': float(result.t[lo]),
                        'max': float(series[hi]), 'max_time_s': float(result.t[hi])}
    return EventResult(built, result, schedule, signals, config['events'], post, whole, segments, time.perf_counter()-started,
                       values[0], values[-1], extrema)
