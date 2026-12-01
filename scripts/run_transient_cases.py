"""대표 과도 사례 일괄 실행 (코드 검증용) — 결과 파일·요약·민감도.

    python scripts/run_transient_cases.py                       # 전체 사례
    python scripts/run_transient_cases.py power_change break_depressurization
    python scripts/run_transient_cases.py --sensitivity          # power_change dt·격자 민감도 추가

입력: config/scenarios/transient_cases.yaml + config/assumptions/test_only_transient_inputs.yaml(시험 전용 합성 값)
      + config/calibration/s0_pressure_loss_K.yaml. 결과: output/transient_cases/<case>_{states,outputs}.csv, _meta.json,
      summary.json, summary.md. 결과는 코드 완성 확인이며 자료 검증이 아니다 (meta verification_status).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from system.simulation import _jsonable, summary  # noqa: E402
from system.transient import run_transient_scenario  # noqa: E402

ASSUMPTIONS = ["config/assumptions/test_only_transient_inputs.yaml", "config/calibration/s0_pressure_loss_K.yaml"]
CASES = ("power_change", "circulator_trip", "natural_circulation", "valve_cycle", "scs_start", "break_depressurization",
         "water_ingress", "feature_matrix")
def coastdown_check(report):
    """관성 코스트다운 독립 비교: 상사 근사 (ν ≈ α) 해석해 ω(t) = ω0/(1 + (t − t_trip)/τ_c), τ_c = I ω_r²/(τ_r ω0)."""
    b = report.built
    comp = b.parts.get("main_circulator")
    if comp is None or comp.mode != "coastdown_inertia" or comp.tripped_at is None:
        return None
    ctx = b.system.context
    w0 = float(report.verification.calibrated["main_circulator.omega0"])
    tau_c = float(comp.inertia) * comp.rated_speed ** 2 / (comp.rated_torque() * w0)
    rows = []
    for t, y in zip(report.result.t, report.result.y):
        dt = t - comp.tripped_at
        if 0 < dt <= 0.5 * tau_c:
            rows.append((t, float(ctx.get(y, comp.key("omega"))), w0 / (1 + dt / tau_c)))
    err = max(abs(a - b) / b for _, a, b in rows) if rows else None
    return {"tau_c_s": tau_c, "window_s": 0.5 * tau_c, "max_relative_difference": err,
            "note": "유량∝속도 상사 근사 해석해와 비교 (밀도·루프 저항 변화로 몇 % 차이 허용)"}


def run(cases, out_dir, *, sensitivity=False, assumptions=ASSUMPTIONS, log=print):
    out_dir.mkdir(parents=True, exist_ok=True)
    results = {}
    for case in cases:
        t0 = time.perf_counter()
        log(f"=== {case}")
        try:
            rep = run_transient_scenario("transient_cases", case, assumptions=assumptions, output_dir=out_dir,
                                         log=log)
        except Exception as exc:          # noqa: BLE001 — 실패도 요약에 기록
            results[case] = {"status": "error", "error": f"{type(exc).__name__}: {exc}"}
            log(f"  FAILED: {exc}")
            continue
        b = rep.built
        maxima = {}
        for t, y in zip(rep.result.t, rep.result.y):
            for k, v in summary(b, t, y).items():
                if isinstance(v, float) and math.isfinite(v):
                    maxima[k] = max(maxima.get(k, -math.inf), v)
        results[case] = {"status": "ok", "wall_s": time.perf_counter() - t0,
                         "steps": int(sum(s.accepted_steps for s in rep.result.segments)),
                         "restarts": rep.result.restarts, "judgement": rep.judgement,
                         "conservation": {k: v for k, v in rep.result.balance.items() if not isinstance(v, np.ndarray)},
                         "summary_initial": rep.summary_initial, "summary_final": rep.summary_final,
                         "maxima": {k: maxima[k] for k in ("fuel_temperature_max_K", "rpv_temperature_max_K",
                                                           "core_outlet_temperature_K", "p_sys_Pa") if k in maxima},
                         "events": [dict(name=e.name, fired_at=e.fired_at, detected_at=e.detected_at, required=e.required)
                                    for e in rep.result.events],
                         "range_checks": rep.ranges, "verification_status": rep.verification_status(),
                         # 파단 감압률의 등온·단열 한계 비교는 SG·노심 열교환이 지배하는 계통에서는 성립하지 않아 넣지 않는다
                         # (임계·아임계 유량식은 tests/transient/test_physics_kernels.py가 해석해와 비교)
                         "independent_checks": {k: v for k, v in (("coastdown_analytic", coastdown_check(rep)),) if v},
                         "files": {k: str(v) for k, v in rep.paths.items()}}
    if sensitivity:
        from validation.sensitivity import run_sensitivity
        log("=== sensitivity (power_change)")
        results["sensitivity_power_change"] = run_sensitivity(
            "transient_cases", "power_change", metrics=["core.power.n", "core.solid.T_fuel_max", "p_sys"],
            times=[10.5, 30.0, 100.0], assumptions=assumptions, t_end=150.0, log=log)
    (out_dir / "summary.json").write_text(json.dumps(_jsonable(results), ensure_ascii=False, indent=2),
                                          encoding="utf-8")
    lines = ["# 대표 과도 사례 요약 (코드 검증)", "",
             f"적용 입력: {', '.join(map(str, assumptions))}", "",
             "| 사례 | 상태 | 스텝 | 재시작 | 판정 | 질량 오차 | 에너지 오차(최대) | 최고 연료 K | 최고 RPV K |",
             "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for case, r in results.items():
        if case.startswith("sensitivity"):
            continue
        if r["status"] != "ok":
            lines.append(f"| {case} | 실패 | | | | | | | |")
            continue
        c, mx = r["conservation"], r["maxima"]
        lines.append(f"| {case} | ok | {r['steps']} | {r['restarts']} | {'PASS' if r['judgement']['pass'] else 'FAIL'} "
                     f"| {c['mass_error_rel_max']:.1e} | {c['energy_error_rel_max']:.1e} "
                     f"| {mx.get('fuel_temperature_max_K', float('nan')):.1f} "
                     f"| {mx.get('rpv_temperature_max_K', float('nan')):.1f} |")
    (out_dir / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return results


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cases", nargs="*", default=list(CASES))
    ap.add_argument("--sensitivity", action="store_true")
    ap.add_argument("--out", default=str(ROOT / "output" / "transient_cases"))
    ap.add_argument("--assumptions", action="append", help="추정 입력 파일 (미지정 시 test_only)")
    a = ap.parse_args()
    assumptions = [*a.assumptions, ASSUMPTIONS[-1]] if a.assumptions else ASSUMPTIONS
    report = run(a.cases, Path(a.out), sensitivity=a.sensitivity, assumptions=assumptions)
    raise SystemExit(0 if all(report[case].get("judgement", {}).get("pass", False) for case in a.cases) else 3)
