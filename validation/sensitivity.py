"""시간 간격·격자 민감도 (Role 5).

같은 과도 사례를 적분 허용오차·최대 스텝(dt)과 배관 격자(grid_refinement)를 바꿔 다시 풀고, 지정한 출력의
최대값·끝값·시각별 값을 기준 변형과 비교한다. 결과는 판정이 아니라 수치 오차 크기의 기록이다.

변형 기본값
    dt    rtol 1e-4 / max_step 20 s (기준) ↔ rtol 1e-5 / max_step 5 s
    grid  grid_refinement 1 (기준) ↔ 2 (배관 셀 2배; 노심 17·SG 9 축셀은 고정)
"""
from __future__ import annotations

import numpy as np

DEFAULT_VARIANTS = (
    {"name": "reference"},
    {"name": "dt_fine", "settings_override": {"rtol": 1e-5, "atol": 1e-5, "max_step_s": 5.0}},
    {"name": "grid_x2", "condition_override": {"grid_refinement": 2}},
)


def _series(report, key):
    built = report.built
    reg = built.system.registry
    vals = []
    for t, y in zip(report.result.t, report.result.y):
        if key in reg.names:
            v = np.asarray(reg.get(y, key), dtype=float)
        else:
            v = np.asarray(built.system.outputs(t, y)[key], dtype=float)
        vals.append(float(v.max()))
    return np.asarray(report.result.t), np.asarray(vals)


def run_sensitivity(scenario, condition, *, metrics, times, assumptions=(), t_end=None, variants=DEFAULT_VARIANTS,
                    log=print):
    """변형마다 metrics(출력·상태 키)의 최대·끝·시각별 값과 기준 대비 상대 차를 돌려준다."""
    from system.transient import run_transient_scenario
    rows = {}
    for v in variants:
        so = dict(v.get("settings_override") or {})
        if t_end is not None:
            so["t_end_s"] = t_end
        rep = run_transient_scenario(scenario, condition, assumptions=assumptions, write=False,
                                     settings_override=so or None, condition_override=v.get("condition_override"),
                                     log=lambda *a: None)
        row = {"steps": int(sum(s.accepted_steps for s in rep.result.segments)),
               "unknowns": rep.built.system.registry.size,
               "mass_error_rel_max": rep.result.balance["mass_error_rel_max"],
               "energy_error_rel_end": rep.result.balance["energy_error_rel_end"], "metrics": {}}
        for key in metrics:
            t, val = _series(rep, key)
            row["metrics"][key] = {"max": float(val.max()), "end": float(val[-1]),
                                   "at": {str(tt): float(np.interp(tt, t, val)) for tt in times}}
        rows[v["name"]] = row
        log(f"  sensitivity {v['name']}: {row['steps']} steps, {row['unknowns']} unknowns")
    ref = rows[variants[0]["name"]]
    for name, row in rows.items():
        row["relative_difference_vs_reference"] = {
            key: {stat: (row["metrics"][key][stat] - ref["metrics"][key][stat]) / max(abs(ref["metrics"][key][stat]), 1e-30)
                  for stat in ("max", "end")} for key in metrics}
    return rows
