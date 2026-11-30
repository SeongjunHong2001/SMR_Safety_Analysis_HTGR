"""물성·상관식·모델 적용 범위 검사 — 실행 판정에 들어간다.

과도 이력(또는 정상해)에서 아래 양의 최소·최대를 모아 문서화된 적용 범위와 비교한다.
    He 압력·온도      provider valid_p_Pa, valid_T_K (physics/properties.py, [가정] 300–1900 K, 0.05–8 MPa)
    노심 고체 온도    흑연 c_p 식 T 제한 300–2000 K (R1 AIV.3), 온도 의존 k 모드면 H-451 표 300–1900 K
    노심 유로 Re      McEligot 난류식 (Re > 2300 근처부터) — 층류 바닥값 구간은 '정보'로 적는다 (위반 아님)
    순환기 속도 비    operation compressor.speed_range_fraction [0, 1.2]
    RCCS-1 공기 온도  data/properties/air.yaml valid_T_K
    붕괴열 시간       PSID 표 맞춤 범위 10 s – 3.2 yr (밖은 외삽 → 정보)
    반응도            |ρ| < β (즉발 임계 초과는 점동특성 정규화 범위 밖 → 위반)
결과 {"checks": [{quantity, min, max, valid, status}], "all_within": bool}. status: ok | violation | info.
"""
from __future__ import annotations

import numpy as np

from validation.conservation import _enthalpy_cells


def _row(name, lo, hi, valid, *, info=False, note=""):
    ok = valid[0] <= lo and hi <= valid[1]
    return {"quantity": name, "min": float(lo), "max": float(hi), "valid": [float(valid[0]), float(valid[1])],
            "status": "ok" if ok else ("info" if info else "violation"), "note": note}


def range_checks(built, t, Y, *, max_samples=200) -> dict:
    t = np.atleast_1d(np.asarray(t, dtype=float))
    Y = np.atleast_2d(np.asarray(Y, dtype=float))
    # Safety/model validity decisions use every stored accepted state.  Keep the
    # legacy argument for callers, but never use it to downsample a verdict.
    idx = range(len(t))
    sys_ = built.system
    ctx = sys_.context
    he = built.parts["he"]
    p_all, T_he, T_solid, Re_all, speed, air, rho = [], [], [], [], [], [], []
    solid = built.parts.get("solid")
    fluid = built.parts.get("fluid")
    power = built.parts.get("power")
    comp_w = []
    for i in idx:
        y = Y[i]
        sys_.bind(t[i], y)
        p = float(ctx.get(y, "p_sys"))
        if built.parts.get("composition") is not None:
            comp_w.append(sum(float(ctx.get(y, k)) for k in built.parts["composition"].props.keys))
        p_all.append(p)
        for comp in built.inventory:
            T_he.append(np.asarray(he.temperature(p, _enthalpy_cells(comp, t[i], y, ctx)), dtype=float))
        if solid is not None:
            T_solid.append(solid.temperatures(y, ctx))
        if fluid is not None:
            fs = fluid.coupling_state(t[i], y, ctx)
            Re_all.append(np.abs(fs["m_dot"]) * fs["D_h"] / (fs["A_flow"] * fs["mu"]))
        for comp in sys_.components:
            if hasattr(comp, "speed") and getattr(comp, "performance", None) is not None:
                w = comp.speed(t[i], y, ctx)
                if w is not None:
                    speed.append(w / comp.rated_speed)
            if type(comp).__name__ == "RCCS":
                air.append(float(ctx.get(y, comp.key("T_air_out"))))
        if power is not None and getattr(power, "has_kinetics", False) and getattr(power, "reference", None):
            rho.append(power.reactivity(t[i], y, sys_._trial_context(t[i], y))[0])
    checks = [_row("helium pressure [Pa]", min(p_all), max(p_all), he.valid_p_Pa),
              _row("helium temperature [K]", min(float(a.min()) for a in T_he), max(float(a.max()) for a in T_he),
                   he.valid_T_K)]
    if T_solid:
        lo, hi = min(float(a.min()) for a in T_solid), max(float(a.max()) for a in T_solid)
        checks.append(_row("core solid temperature [K] (graphite c_p fit)", lo, hi, (300.0, 2000.0)))
        if getattr(built.parts.get("sp"), "mode", "") == "temperature_fluence":
            checks.append(_row("graphite k table temperature [K]", lo, hi, (300.0, 1900.0)))
    if Re_all:
        lo, hi = min(float(a.min()) for a in Re_all), max(float(a.max()) for a in Re_all)
        checks.append(_row("core channel Re (McEligot turbulent)", lo, hi, (2300.0, 1e7), info=True,
                           note="Re < 2300 구간은 층류 바닥값·천이 혼합 (상관식 설계 범위)"))
    if speed:
        rng = tuple(built.inputs.operation["compressor"].get("speed_range_fraction") or (0.0, 1.2))
        checks.append(_row("circulator speed fraction", min(speed), max(speed), rng))
    if air:
        from models.rccs.rccs import AirProperties
        checks.append(_row("RCCS-1 air outlet temperature [K]", min(air), max(air), AirProperties().valid_T_K))
    if power is not None and getattr(power, "groups", None) is not None and power.mode == "fission_plus_decay":
        checks.append(_row("decay heat fit time [s]", float(t[0]), float(t[-1]), (10.0, 1.0e8), info=True,
                           note="PSID Table 4.2-15 맞춤 범위 밖은 외삽"))
    if rho:
        beta = power.kinetics.beta
        checks.append(_row("reactivity [Δk/k]", min(rho), max(rho), (-1.0, beta),
                           note="ρ ≥ β (즉발 임계) 는 위반"))
    if comp_w:
        lim = built.parts["composition"].props.dilute_limit
        checks.append(_row("non-He mass fraction (global well-mixed dilute model)", min(comp_w), max(comp_w),
                           (0.0, lim)))
    return {"checks": checks, "all_within": all(c["status"] != "violation" for c in checks),
            "samples": len(idx)}
