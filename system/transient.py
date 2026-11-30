"""과도 실행기: 정상 초기화 → 정상→과도 이전 → 사건·신호 꺾임점마다 끊어 적분 → 보존·범위 판정 → 출력.

흐름
    1. load_inputs(과도 시나리오) — 조건은 initial_condition(S0)을 overrides로 이어받는다
    2. build_system(mode="steady") → solve_steady (희소 Newton) → steady_parameters (보정값·기준온도)
    3. build_system(mode="transient", calibrated=…) → transfer_state(이름별) → 일치 초기 변화율·residual 확인 (verify_steady)
    4. 적분 구간: [0, t_end]를 신호 꺾임점·사건 시각으로 나눈다. 구간 시작마다 일치 초기화로 재시작한다
       (미분 상태 = 저장 열·질량 상태는 그대로, 대수 상태와 모든 변화율은 다시 푼다). DASSL 이력은 구간마다 새로 시작.
    5. 사건: time_s(정해진 시각) 또는 trigger(출력이 below/above 값을 지남, delay_s 지연). 조건 사건은 수용 스텝에서
       교차를 찾아 직전 수용점부터 선형 보간한 교차 시각까지 다시 적분한 뒤 사건을 적용한다.
       동작(action)은 builder.actions 이름 (예: main_circulator.trip, core.power.scram, slsv.open).
    6. 보존 진단 (validation.conservation.transient_balance), 범위 검사 (validation.range_checks), 판정.
출력 (write_outputs)
    <scenario>_<condition>_states.csv, _outputs.csv, _meta.json — meta에 활성 모델·단순화·제외·입력 출처(파일 해시, [가정],
    보정)·사건·구간 통계·보존 오차·범위 검사·검증 상태(code_complete와 data_validated 분리)를 적는다.
"""
from __future__ import annotations

import json
import math
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from models._inputs import ModelInputMissing
from solvers import DASSL
from solvers.dassl import IntegrationFailure
from solvers.initialization import consistent_initialize
from solvers.newton import NewtonFailure, NewtonOptions
from system.builder import build_system, fingerprint_of, load_inputs, steady_parameters
from system.scenarios import result_prefix
from system.simulation import (RunSettings, _code_version, _flatten_outputs, _jsonable, _output_unit, _sha256,
                               compare, flatten_names, jacobian_pattern, settings_from_scenario, solve_steady,
                               summary, transfer_state, verify_steady)
from validation import conservation
from validation.range_checks import range_checks

# =====================================================================
# 설정과 사건
# =====================================================================


@dataclass(frozen=True)
class TransientSettings:
    t_end_s: float
    dt_initial_s: float
    rtol: float
    atol: float
    max_step_s: float
    max_order: int = 5
    max_steps: int = 200_000
    output_every: int = 1                    # 수용 스텝 n개마다 출력 (CSV)
    energy_scale_W: float | None = None
    newton_rtol: float = 1.0e-8              # BDF 보정 Newton (척도 residual). 일치 초기화 허용 = rtol + atol
    newton_atol: float = 1.0e-8
    jacobian_reuse: bool = True


def transient_settings(inputs) -> TransientSettings:
    sol = inputs.scenario.get("solution") or {}
    tr = sol.get("transient")
    sf = inputs.files["scenario"]
    if tr is None:
        raise ModelInputMissing(f"{sf}: missing solution.transient (rtol, atol, dt_initial_s, max_step_s)")
    tr = {**tr, **(inputs.condition.get("transient_solution") or {})}   # 조건별 덮어쓰기 (예: 물 유입 최대 스텝)
    t_end = inputs.condition.get("end_time_s", tr.get("t_end_s"))
    if t_end is None:
        raise ModelInputMissing(f"{sf}: conditions.{inputs.condition_name}.end_time_s")
    for k in ("dt_initial_s", "rtol", "atol", "max_step_s"):
        if tr.get(k) is None:
            raise ModelInputMissing(f"{sf}: missing solution.transient.{k}")
    return TransientSettings(float(t_end), float(tr["dt_initial_s"]), float(tr["rtol"]), float(tr["atol"]),
                             float(tr["max_step_s"]), int(tr.get("max_order", 5)), int(tr.get("max_steps", 200_000)),
                             int(tr.get("output_every", 1)), tr.get("energy_scale_W"),
                             float(tr.get("newton_rtol", 1.0e-8)), float(tr.get("newton_atol", 1.0e-8)),
                             bool(tr.get("jacobian_reuse", True)))


@dataclass
class Event:
    name: str
    action: str
    time_s: float | None = None
    trigger: dict | None = None
    delay_s: float = 0.0
    fired_at: float | None = None
    detected_at: float | None = None

    def due(self, t, tol=1e-12):
        return self.fired_at is None and self.time_s is not None and self.time_s <= t + tol


def parse_events(inputs, built) -> list:
    out = []
    for i, ev in enumerate(inputs.condition.get("events") or ()):
        name = ev.get("name", f"event{i}")
        action = ev.get("action")
        if action not in built.actions:
            raise ValueError(f"event {name}: action {action!r} is not available (known: {sorted(built.actions)})")
        if (ev.get("time_s") is None) == (ev.get("trigger") is None):
            raise ValueError(f"event {name}: give exactly one of time_s or trigger")
        trig = ev.get("trigger")
        if trig is not None:
            if "output" not in trig or (("below" in trig) == ("above" in trig)):
                raise ValueError(f"event {name}: trigger needs output and one of below/above")
        out.append(Event(name, action, None if ev.get("time_s") is None else float(ev["time_s"]), trig,
                         float(ev.get("delay_s", 0.0))))
    for ev in out:
        if (ev.time_s is not None and (not math.isfinite(ev.time_s) or ev.time_s < 0)
                or not math.isfinite(ev.delay_s) or ev.delay_s < 0):
            raise ValueError(f"event {ev.name}: time and delay must be finite and nonnegative")
    return out


def _trigger_value(built, t, y, trig):
    out = built.system.outputs(t, y)
    key = trig["output"]
    if key in out:
        return float(np.max(np.atleast_1d(out[key])) if "above" in trig else np.min(np.atleast_1d(out[key])))
    reg = built.system.registry
    if key in reg.names:
        return float(np.asarray(reg.get(y, key)).ravel()[0])
    raise KeyError(f"trigger output {key!r} not found in outputs or states")


def _crossed(value, trig):
    return value < float(trig["below"]) if "below" in trig else value > float(trig["above"])


# =====================================================================
# 적분
# =====================================================================
@dataclass
class SegmentRecord:
    t0: float
    t1: float
    accepted_steps: int
    rejected_steps: int
    newton_iterations: int
    max_order: int
    ydot0_differential_scaled_max: float


@dataclass
class TransientResult:
    t: np.ndarray
    y: np.ndarray
    segments: list
    events: list
    balance: dict
    wall_s: float
    restarts: int


def restart_initialize(system, t, y, mask, scales, pattern, newton, *, passes=4):
    """사건·꺾임점 재시작 일치 초기화: 미분 상태 고정, 대수 상태·변화율 풀이.

    Newton 수렴 기준이 첫 residual에 비례(atol + rtol·max(1, r0))하므로, 불연속 직후 큰 r0에서는 느슨하게 멈춘다.
    직전 해에서 다시 시작해 r0를 줄이며 반복해 척도 residual이 atol + rtol 아래로 내려가게 한다.
    """
    z_order = np.concatenate([np.flatnonzero(~mask), np.flatnonzero(mask)])
    pat = None if pattern is None else pattern[:, z_order]
    yp = None
    target = newton.atol + newton.rtol
    for _ in range(passes):
        y, yp = consistent_initialize(system.residual, t, y, mask, ydot_guess=yp, options=newton, residual_scale=scales,
                                      jacobian_sparsity=pat)
        if float(np.max(np.abs(system.residual(t, y, yp) / scales))) <= target:
            break
    return y, yp


def integrate(built, y_start, settings: TransientSettings, events, *, log=print, pattern=None) -> TransientResult:
    """Integrate up to accepted-step trigger crossings, then restart at the event."""
    system, reg = built.system, built.system.registry
    mask, scales = reg.differential_mask(), system.residual_scales()
    s = reg.scale_vector()
    if pattern is None:
        pattern = jacobian_pattern(system, 0.0, y_start, np.zeros_like(y_start))
    t, y = 0.0, np.asarray(y_start, dtype=float).copy()
    T, Y, segments, pending = [t], [y.copy()], [], []
    left_limits, extra_breaks = {}, set()
    restarts = 0
    started = time.perf_counter()
    newton = NewtonOptions(max_iter=20, rtol=settings.newton_rtol, atol=settings.newton_atol)

    def fire_due(now):
        fired = False
        due = [ev for ev in events if ev.due(now)]
        due += [ev for ft, ev in pending if ft <= now + 1e-12 and ev.fired_at is None]
        for ev in due:
            if ev.fired_at is not None:
                continue
            extra_breaks.update(float(b) for b in built.actions[ev.action](now) or ())
            ev.fired_at = now
            fired = True
            log(f"    event {ev.name} ({ev.action}) at t = {now:g} s")
        pending[:] = [(ft, ev) for ft, ev in pending if ev.fired_at is None]
        return fired

    def watch_events():
        return [ev for ev in events if ev.trigger is not None and ev.detected_at is None]

    while t < settings.t_end_s - 1e-12:
        for ev in watch_events():
            if _crossed(_trigger_value(built, t, y, ev.trigger), ev.trigger):
                ev.detected_at = t
                pending.append((t + ev.delay_s, ev))
        fired = fire_due(t)
        if fired:
            restarts += 1
        # Preserve the left state for flux quadrature, and save the consistent
        # right state at this time in the ordinary, strictly increasing history.
        if t > 0:
            left_limits[t] = y.copy()
        y, yp = restart_initialize(system, t, y, mask, scales, pattern, newton)
        Y[-1] = y.copy()
        bps = set(built.breakpoints(t, settings.t_end_s))
        bps |= {b for b in extra_breaks if t < b < settings.t_end_s}
        bps |= {ev.time_s for ev in events if ev.fired_at is None and ev.time_s is not None
                and t < ev.time_s < settings.t_end_s}
        bps |= {ft for ft, _ in pending if t < ft < settings.t_end_s}
        t_next = min(bps | {settings.t_end_s})
        watch = watch_events()

        def crossed(ti, yi, ypi):
            return any(_crossed(_trigger_value(built, ti, yi, ev.trigger), ev.trigger) for ev in watch)

        solver = DASSL(dt=min(settings.dt_initial_s, t_next - t), max_order=settings.max_order,
                       rtol=settings.rtol, atol=settings.atol, max_step=settings.max_step_s,
                       residual_scale=scales, max_steps=settings.max_steps, newton_options=newton,
                       jacobian_reuse=settings.jacobian_reuse)
        try:
            res = solver.solve(system.residual, t_span=(t, t_next), y0=y, ydot0=yp,
                               differential_mask=mask, jacobian_sparsity=pattern,
                               stop_condition=crossed if watch else None)
        except (IntegrationFailure, NewtonFailure) as exc:
            raise IntegrationFailure(f"segment [{t:g}, {t_next:g}] s: {exc}") from exc
        candidates = []
        for ev in watch:
            if _crossed(_trigger_value(built, res.t[-1], res.y[-1], ev.trigger), ev.trigger):
                v0 = _trigger_value(built, res.t[-2], res.y[-2], ev.trigger)
                v1 = _trigger_value(built, res.t[-1], res.y[-1], ev.trigger)
                lim = float(ev.trigger.get("below", ev.trigger.get("above")))
                frac = 0.0 if v1 == v0 else float(np.clip((lim - v0) / (v1 - v0), 0.0, 1.0))
                candidates.append((float(res.t[-2] + frac * (res.t[-1] - res.t[-2])), ev))
        n_keep = len(res.t) - 1 if candidates else len(res.t)
        T.extend(map(float, res.t[1:n_keep]))
        Y.extend(row.copy() for row in res.y[1:n_keep])
        t, y = float(res.t[n_keep - 1]), res.y[n_keep - 1].copy()
        segments.append(SegmentRecord(float(res.t[0]), t, n_keep - 1, int(res.rejected_steps),
                                      int(np.sum(res.newton_iterations)),
                                      int(max(res.orders)) if len(res.orders) else 0,
                                      float(np.max(np.abs(res.ydot[0][mask] / s[mask]))) if mask.any() else 0.0))
        if candidates:
            t_cross = min(tc for tc, _ in candidates)
            for tc, ev in candidates:
                if abs(tc - t_cross) <= 1e-10 * max(1.0, abs(t_cross)):
                    ev.detected_at = t_cross
                    pending.append((t_cross + ev.delay_s, ev))
                    log(f"    trigger {ev.name} at t = {t_cross:.6g} s")
            if t_cross > t + 1e-12:
                y, yp = restart_initialize(system, t, y, mask, scales, pattern, newton)
                short = DASSL(dt=min(settings.dt_initial_s, t_cross - t), max_order=settings.max_order,
                              rtol=settings.rtol, atol=settings.atol, max_step=settings.max_step_s,
                              residual_scale=scales, newton_options=newton,
                              jacobian_reuse=settings.jacobian_reuse).solve(
                                  system.residual, t_span=(t, t_cross), y0=y, ydot0=yp,
                                  differential_mask=mask, jacobian_sparsity=pattern)
                T.extend(map(float, short.t[1:]))
                Y.extend(row.copy() for row in short.y[1:])
                segments.append(SegmentRecord(t, t_cross, len(short.orders), int(short.rejected_steps),
                                              int(np.sum(short.newton_iterations)),
                                              int(max(short.orders)) if len(short.orders) else 0, 0.0))
                t, y = t_cross, short.y[-1].copy()
        log(f"  segment → t = {t:.6g} s")
    T_arr, Y_arr = np.asarray(T), np.vstack(Y)
    balance = conservation.transient_balance(built, T_arr, Y_arr, energy_scale_W=settings.energy_scale_W,
                                             left_limits=left_limits)
    return TransientResult(T_arr, Y_arr, segments, events, balance, time.perf_counter() - started, restarts)


# =====================================================================
# 묶음 실행
# =====================================================================
@dataclass
class TransientReport:
    inputs: object
    steady: object
    verification: object
    result: TransientResult
    settings: TransientSettings
    run_settings: RunSettings
    started_utc: str = ""
    summary_initial: dict = field(default_factory=dict)
    summary_final: dict = field(default_factory=dict)
    ranges: dict = field(default_factory=dict)
    judgement: dict = field(default_factory=dict)
    paths: dict = field(default_factory=dict)

    @property
    def built(self):
        return self.verification.built

    def verification_status(self) -> dict:
        """코드 완성도와 자료 검증 상태를 분리해 적는다."""
        d = self.built.describe()
        unvalidated = [a["key"] for a in d["assumptions"]]
        synthetic = [a["key"] for a in d["assumptions"] if "synthetic" in str(a["source"]).lower()
                     or "test_only" in str(a["source"]).lower()]
        adiabatic_missing = [k for k, v in self.built.adiabatic.items() if v.get("basis") == "missing_data"]
        return {"code_complete": True,
                "code_complete_note": "활성 모델 모두 표준 경로에서 조립·계산됨 (tests/transient 구성요소·계통 시험)",
                "data_validated": not unvalidated and not adiabatic_missing,
                "unvalidated_inputs_[가정]": unvalidated,
                "synthetic_test_only_inputs": synthetic,
                "adiabatic_by_missing_data": adiabatic_missing,
                "independent_comparison": self.inputs.condition.get("comparison") or {}}

    def metadata(self) -> dict:
        b = self.built
        r = self.result
        return {"kind": "HTGR primary system transient run", "started_utc": self.started_utc,
                "code_version": _code_version(),
                "input_sha256": {k: _sha256(v) for k, v in b.inputs.files.items()},
                "input_fingerprint": fingerprint_of(b.inputs),
                **b.describe(),
                "calibrated_steady_parameters": self.verification.calibrated,
                "solver": {"steady": {"newton_iterations": self.steady.newton_iterations,
                                      "scaled_residual_max": self.steady.residual_norm,
                                      "worst_residual_id": self.steady.worst_residual_id},
                           "verification": {"scaled_residual_max": self.verification.residual_norm,
                                            "worst_residual_id": self.verification.worst_residual_id},
                           "transient": {**vars(self.settings), "restarts": r.restarts, "wall_s": r.wall_s,
                                         "segments": [vars(sg) for sg in r.segments]}},
                "events": [dict(name=e.name, action=e.action, time_s=e.time_s, trigger=e.trigger,
                                detected_at=e.detected_at, fired_at=e.fired_at) for e in r.events],
                "conservation": {k: v for k, v in r.balance.items() if not isinstance(v, np.ndarray)},
                "summary_initial": self.summary_initial, "summary_final": self.summary_final,
                "range_checks": self.ranges, "judgement": self.judgement,
                "verification_status": self.verification_status(),
                "note": "참고값 비교는 판정이 아님. 판정 = acceptance + 범위 검사 + 보존 오차. "
                        "[가정] 입력이 있으면 data_validated = false"}


def _acceptance_limits(condition, available):
    limits = condition.get("acceptance") or {}
    if not isinstance(limits, dict):
        raise ValueError("acceptance must be a mapping")
    unknown = set(limits) - set(available)
    if unknown:
        raise ValueError(f"unknown or unavailable acceptance quantity: {sorted(unknown)}")
    for key, limit in limits.items():
        if isinstance(limit, bool) or not np.isfinite(float(limit)):
            raise ValueError(f"acceptance.{key} limit must be finite")
    return limits


def judge(report: TransientReport, *, mass_tol=1e-4, energy_tol=1e-3) -> dict:
    """Judge every stored accepted state, without downsampling safety criteria."""
    built, res = report.built, report.result
    first = summary(built, res.t[0], res.y[0])
    numeric = {key for key, value in first.items() if isinstance(value, (float, np.floating))}
    limits = _acceptance_limits(built.inputs.condition, numeric)
    maxima = {key: -math.inf for key in limits}
    for ti, yi in zip(res.t, res.y):
        values = summary(built, ti, yi)
        for key in limits:
            maxima[key] = float(np.maximum(maxima[key], float(values[key])))
    accept = {key: {"limit": float(limit), "computed_max": maxima[key],
                    "pass": bool(np.isfinite(maxima[key]) and maxima[key] <= float(limit))}
              for key, limit in limits.items()}
    bal = res.balance
    conserved = (bal["mass_error_rel_max"] <= mass_tol and bal["energy_error_rel_end"] <= energy_tol)
    ranges = bool(report.ranges.get("all_within", True))
    return {"acceptance": accept, "conservation_pass": bool(conserved), "range_pass": ranges,
            "pass": bool(all(row["pass"] for row in accept.values()) and conserved and ranges)}


def write_transient_outputs(report: TransientReport, out_dir: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    import csv
    built = report.built
    reg, system = built.system.registry, built.system
    res = report.result
    every = max(1, report.settings.output_every)
    idx = sorted(set(range(0, len(res.t), every)) | {len(res.t) - 1})
    base = result_prefix(built.inputs.scenario_name, built.inputs.condition_name)
    cols, units = flatten_names(reg)
    paths = {"states": out_dir / f"{base}_states.csv", "outputs": out_dir / f"{base}_outputs.csv",
             "meta": out_dir / f"{base}_meta.json"}
    with paths["states"].open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_s", *cols])
        for i in idx:
            w.writerow([repr(float(res.t[i])), *(repr(float(v)) for v in res.y[i])])
    rows = [_flatten_outputs(system.outputs(res.t[i], res.y[i])) for i in idx]
    out_cols = list(rows[0])
    with paths["outputs"].open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_s", *out_cols])
        for i, row in zip(idx, rows):
            w.writerow([repr(float(res.t[i])), *(repr(row.get(c, float("nan"))) for c in out_cols)])
    meta = report.metadata()
    meta["files"] = {k: p.name for k, p in paths.items()}
    meta["units"] = {"time_s": "s", **dict(zip(cols, units))}
    meta["output_units_inferred"] = {c: _output_unit(c) for c in out_cols}
    paths["meta"].write_text(json.dumps(_jsonable(meta), ensure_ascii=False, indent=2), encoding="utf-8")
    return paths


def run_transient_scenario(scenario, condition=None, *, assumptions=(), config_dir=None, output_dir=None, write=True,
                           settings_override=None, condition_override=None, log=print) -> TransientReport:
    """과도 시나리오 한 조건 실행. condition_override는 조건에 깊게 덮어쓴다 (민감도: grid_refinement 등)."""
    import dataclasses
    from system.builder import _deep_merge
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    inputs = load_inputs(scenario, condition, config_dir=config_dir, assumptions=assumptions)
    if condition_override:
        inputs = dataclasses.replace(inputs, condition=_deep_merge(inputs.condition, condition_override))
    run_settings = settings_from_scenario(inputs)
    tset = transient_settings(inputs)
    if settings_override:
        tset = TransientSettings(**{**vars(tset), **settings_override})
    steady_built = build_system(inputs, mode="steady")
    log(f"[{scenario}/{inputs.condition_name}] steady system: {steady_built.system.registry.size} unknowns")
    initial = summary(steady_built, 0.0, steady_built.system.registry.initial_state())
    _acceptance_limits(inputs.condition, {k for k, v in initial.items() if isinstance(v, (float, np.floating))})
    steady = solve_steady(steady_built, run_settings)
    log(f"  steady: {steady.newton_iterations} Newton, residual {steady.residual_norm:.2e} ({steady.wall_s:.1f} s)")
    ver = verify_steady(steady, run_settings)
    log(f"  transfer → transient system ({ver.built.system.registry.size} unknowns), consistent residual "
        f"{ver.residual_norm:.2e}; calibrated {sorted(ver.calibrated)}")
    events = parse_events(inputs, ver.built)
    result = integrate(ver.built, ver.y, tset, events, log=log)
    report = TransientReport(inputs, steady, ver, result, tset, run_settings, started_utc=started)
    report.summary_initial = summary(ver.built, 0.0, ver.y)
    report.summary_final = summary(ver.built, float(result.t[-1]), result.y[-1])
    report.ranges = range_checks(ver.built, result.t, result.y)
    report.judgement = judge(report)
    log(f"  done: t = {result.t[-1]:g} s, {sum(s.accepted_steps for s in result.segments)} steps, "
        f"{result.restarts} restarts, mass err {result.balance['mass_error_rel_max']:.1e}, energy err (end) "
        f"{result.balance['energy_error_rel_end']:.1e}, judgement {'PASS' if report.judgement['pass'] else 'FAIL'}")
    if write:
        from system.builder import ROOT
        report.paths = write_transient_outputs(report, Path(output_dir) if output_dir else ROOT / "output" / "results")
        log(f"  wrote: {', '.join(str(p) for p in report.paths.values())}")
    return report
