"""전역 보존 진단.

``balance_residual``은 단순 산술 유틸리티다. 아래 함수들은 builder가 만든 실제 계통(BuiltSystem)에서
전역 질량·에너지를 진단한다. 진단값이며 과도 residual 식에 들어가지 않는다 (국부 질량·에너지식이 해를 정한다).

정의 (저마하수, 운동·위치에너지 무시, h = c_p (T − T_ref))
    M_he        = Σ_i ρ(p_sys, h_i) V_i                 보존 재고 (builder.inventory: 유로 + 상태 정체 공간)
    U_he        = Σ_i M_i h_i − p_sys Σ_i V_i            He 내부에너지 [J] (T_ref 기준)
    U_solid     = Σ_j ∫_{T_ref}^{T_j} C_j(T) dT           builder.balance.storage (노심 고체, RPV, 열구조체, RCCS 패널,
                                                         SG 관벽 계산 모드) — Gauss–Legendre 8점, T_ref 300 K
전역 수지 (내부 열교환은 상쇄된다)
    dM_he/dt          = Σ mass_sources                  (개방 경계, 파단(−), 물 주입(+))
    d(U_he + U_solid)/dt = Σ energy_sources            (노심 출력, 순환기 축일, SG·RCCS·SCHE·열구조체 경계 제거(−),
                                                         경계·파단·주입 엔탈피 유속, 정체 공간 벽 열)
비교 전용 재고: 상태 없는 정체 공간(stagnant_volumes: comparison_only)은 p_sys와 고정 온도에서 추정만 한다.
"""
from __future__ import annotations

import numpy as np

from models._inputs import ModelInputMissing


def balance_residual(accumulation_rate, source_rate, sink_rate):
    """d(저장량)/dt - 유입원 + 유출원. 단위 일치가 선행되어야 함."""
    return accumulation_rate - source_rate + sink_rate


# ---------------------------------------------------------------------------------------------
# 저장량
# ---------------------------------------------------------------------------------------------
def _enthalpy_cells(component, t, y, ctx):
    from models.core.fluid import ParallelChannelCoreFluid
    from models.heat_exchanger.helium_side import SGHeliumSide

    if hasattr(component, "enthalpy_cells"):
        return np.asarray(component.enthalpy_cells(t, y, ctx), dtype=float)
    if isinstance(component, ParallelChannelCoreFluid):
        keys = [component._ck(ch, "h_he") for ch in component.channels]
    elif isinstance(component, SGHeliumSide):
        keys = [component.pipe.key("h_he")]
    else:
        keys = [component.key("h_he")]
    return np.concatenate([np.atleast_1d(np.asarray(ctx.get(y, k), dtype=float)) for k in keys])


def helium_mass(built, t, y) -> float:
    """보존 He 재고 [kg] (builder.inventory). 과도 질량 보존 진단은 이 값을 쓴다."""
    return built.total_inventory(t, y)


def stagnant_helium_mass(built, t, y) -> dict:
    """비교 전용 정체 공간 He 추정 [kg] (상태 없는 정체 공간만; 상태 모드면 0)."""
    inputs = built.inputs
    T = (inputs.operation.get("helium_inventory") or {}).get("stagnant_volume_temperature_K")
    if T is None:
        raise ModelInputMissing(f"{inputs.files['operation']}: missing helium_inventory.stagnant_volume_temperature_K "
                                f"(scenario '{inputs.scenario_name}', condition '{inputs.condition_name}')")
    V = float(sum(v for _, v in built.comparison_only_inventory))
    he = built.parts["he"]
    p_sys = float(built.system.context.get(y, "p_sys"))
    rho = float(he.density(p_sys, he.enthalpy(p_sys, float(T))))
    return {"volume_m3": V, "temperature_K": float(T), "density_kg_m3": rho, "mass_kg": rho * V}


def helium_energy(built, t, y) -> float:
    """U_he = Σ M h − p_sys V [J]."""
    built.system.bind(t, y)
    ctx = built.system.context
    p_sys = float(ctx.get(y, "p_sys"))
    total = 0.0
    for comp in built.inventory:
        masses = np.asarray(comp.helium_inventory(t, y, ctx), dtype=float)
        h = _enthalpy_cells(comp, t, y, ctx)
        if h.shape != masses.shape:
            raise ValueError(f"{comp.name}: enthalpy cells {h.shape} do not match inventory cells {masses.shape}")
        total += float(masses @ h) - p_sys * float(np.sum(comp.helium_volumes()))
    return total


SOLID_T_REF_K = 300.0
_GL_X, _GL_W = np.polynomial.legendre.leggauss(8)


def _sensible_energy(heat_capacity, T):
    """Σ_j ∫_{T_ref}^{T_j} C_j(T') dT' — 노드별 온도 의존 열용량 C(T) [J/K] 배열 함수의 적분."""
    T = np.asarray(T, dtype=float)
    half = 0.5 * (T - SOLID_T_REF_K)
    total = np.zeros_like(T)
    for x, w in zip(_GL_X, _GL_W):
        total += w * np.asarray(heat_capacity(SOLID_T_REF_K + half * (1.0 + x)), dtype=float).reshape(T.shape)
    return float(np.sum(half * total))


def solid_energy(built, t, y) -> float:
    """U_solid = Σ ∫ C(T) dT [J] (builder.balance.storage, 기준 T_ref = 300 K)."""
    built.system.bind(t, y)
    ctx = built.system.context
    return float(sum(_sensible_energy(C, T_of(y, ctx)) for C, T_of in built.balance.storage.values()))


def solid_energy_parts(built, t, y) -> dict:
    ctx = built.system.context
    return {name: _sensible_energy(C, T_of(y, ctx)) for name, (C, T_of) in built.balance.storage.items()}


# ---------------------------------------------------------------------------------------------
# 경계 항
# ---------------------------------------------------------------------------------------------
def boundary_rates(built, t, y) -> dict:
    """전역 에너지 경계 항 [W] (계통으로 들어오면 +)과 기존 이름의 요약 값.

    기존 키 (S0 비교): core_power_W, circulator_heat_W, sg_removed_W(+ 제거량), rccs_removed_W(+ 제거량),
    boundary_enthalpy_flux_W, net_W.
    """
    built.system.bind(t, y)
    terms = {name: float(f(t, y)) for name, f in built.balance.energy_sources.items()}
    out = {"terms_W": terms}
    out["core_power_W"] = terms.get("core_power_W", 0.0)
    out["circulator_heat_W"] = sum(v for k, v in terms.items() if k.endswith("_heat_W") and "circulator" in k)
    out["sg_removed_W"] = -terms.get("sg_removed_W", 0.0)
    out["rccs_removed_W"] = -terms.get("rccs_removed_W", 0.0)
    out["boundary_enthalpy_flux_W"] = sum(v for k, v in terms.items() if k.startswith("bc_"))
    out["net_W"] = float(sum(terms.values()))
    return out


def boundary_mass_flux(built, t, y) -> float:
    """계통으로 들어오는 순질량률 [kg/s] (폐루프·사건 없음이면 0)."""
    built.system.bind(t, y)
    return float(sum(float(f(t, y)) for f in built.balance.mass_sources.values()))


def steady_energy_balance(built, t, y) -> dict:
    terms = boundary_rates(built, t, y)
    terms["relative_imbalance"] = abs(terms["net_W"]) / max(abs(terms["core_power_W"]), 1.0)
    return terms


# ---------------------------------------------------------------------------------------------
# 과도 이력 수지
# ---------------------------------------------------------------------------------------------
def _trapezoid(values, t, left_limits=None):
    values, t = np.asarray(values, dtype=float), np.asarray(t, dtype=float)
    end_values = values[1:].copy()
    for i, ti in enumerate(t[1:]):
        if left_limits and ti in left_limits:
            end_values[i] = left_limits[ti]
    return np.concatenate([[0.0], np.cumsum(0.5 * (end_values + values[:-1]) * np.diff(t))])


def transient_balance(built, t, ys, *, energy_scale_W=None, left_limits=None, progress=None,
                      summary_rates=None) -> dict:
    """적분 이력의 전역 질량·에너지 수지 (사다리꼴 적분).

    질량   M(t) − M(0) − ∫ Σ ṁ_src dt,  에너지 [U_he + U_solid](t) − (0) − ∫ Σ Q_src dt
    에너지는 최대 경계 열전달률(최소 1 W) × 시간 구간으로 정규화한다 (energy_scale_W로 변경 가능).
    left_limits {t: y(t⁻)}를 주면 앞 구간의 끝 유속은 좌극한으로 계산한다.
    """
    t = np.asarray(t, dtype=float)
    M, m_src, E, net = np.empty((4, len(t)))
    boundary_scale = 0.0
    has_terms = False
    for i, (ti, yi) in enumerate(zip(t, ys)):
        M[i] = helium_mass(built, ti, yi)
        m_src[i] = boundary_mass_flux(built, ti, yi)
        E[i] = helium_energy(built, ti, yi) + solid_energy(built, ti, yi)
        rates = boundary_rates(built, ti, yi)
        net[i] = rates["net_W"]
        terms = rates.get("terms_W")
        if terms is None:
            terms = {k: v for k, v in rates.items() if k != "net_W"}
        for value in terms.values():
            magnitude = abs(float(value))
            boundary_scale = max(boundary_scale, magnitude) if has_terms else magnitude
            has_terms = True
        if summary_rates is not None:
            for key, values in summary_rates.items():
                values[i] = rates[key]
        if progress is not None:
            progress(i + 1)
    left_net, left_mass = {}, {}
    for ti, yi in (left_limits or {}).items():
        before = np.nextafter(float(ti), -np.inf)
        left_net[ti] = boundary_rates(built, before, yi)["net_W"]
        left_mass[ti] = boundary_mass_flux(built, before, yi)
    mass_integral = _trapezoid(m_src, t, left_mass)
    energy_integral = _trapezoid(net, t, left_net)
    mass_err = M - M[0] - mass_integral
    energy_err = E - E[0] - energy_integral
    span = max(float(t[-1] - t[0]), 1e-30)
    scale = float(energy_scale_W) if energy_scale_W else max(1.0, boundary_scale)
    e_ref = scale * span
    return {"M_he_kg": M, "U_total_J": E,
            "mass_error_rel_max": float(np.max(np.abs(mass_err)) / M[0]),
            "energy_error_rel_max": float(np.max(np.abs(energy_err)) / e_ref),
            "energy_error_rel_end": float(abs(energy_err[-1]) / e_ref),
            "mass_error_kg": mass_err, "energy_error_J": energy_err,
            "mass_source_integral_kg": float(mass_integral[-1]),
            "energy_reference_J": e_ref,
            **species_balance(built, t, ys, left_limits=left_limits, inventory_mass=M),
            "energy_source_integral_J": float(energy_integral[-1])}


def species_balance(built, t, ys, *, left_limits=None, inventory_mass=None) -> dict:
    """물 유입 성분 수지: Σ w_k M (t) − ∫ S_k dt − ∫ (방출 성분) (전역 조성)."""
    comp = getattr(built, "parts", {}).get("composition")   # built=None: 단위 시험의 대체 수지 함수
    if comp is None:
        return {}
    ctx = built.system.context
    from system.composition import TRACKED
    def at(ti, yi, mass=None):
        built.system.bind(ti, yi)
        M = helium_mass(built, ti, yi) if mass is None else mass
        w = np.array([float(ctx.get(yi, k)) for k in comp.props.keys])
        out = sum(float(f(ti, yi)) for name, f in built.balance.mass_sources.items()
                  if name.startswith(("break", "relief")))
        return w * M, comp.source_vector(ti, yi, ctx) + w * out

    M_k = np.empty((len(t), len(comp.props.keys)))
    rates = np.empty_like(M_k)
    for i, (ti, yi) in enumerate(zip(t, ys)):
        M_k[i], rates[i] = at(ti, yi, None if inventory_mass is None else inventory_mass[i])
    left_rates = {ti: at(np.nextafter(float(ti), -np.inf), yi)[1]
                  for ti, yi in (left_limits or {}).items()}
    integrated = np.array([_trapezoid(rate, t, {ti: value[j] for ti, value in left_rates.items()})
                           for j, rate in enumerate(rates.T)]).T
    err = M_k - M_k[0] - integrated
    scale = max(float(np.max(np.abs(M_k))), 1e-12)
    return {"species_mass_kg_end": dict(zip(TRACKED, map(float, M_k[-1]))),
            "species_error_rel_max": float(np.max(np.abs(err)) / scale)}
