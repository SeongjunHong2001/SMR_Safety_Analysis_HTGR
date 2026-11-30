"""시간 함수 경계조건·사건 신호 (Role 5).

경계조건(압력·온도·유량·열·주입)과 밸브 지령·외부 반응도 같은 시간 함수를 한 형식으로 만든다.
모든 신호는 ``signal(t) -> float``로 부르고, 기울기가 끊기는 시각을 ``breakpoints``로 알려 준다.
과도 실행기(system/transient.py)는 이 시각에서 적분을 끊고 일치 초기화로 다시 시작한다
(BDF가 꺾인 점을 넘어 큰 스텝을 시도하다 거절되는 것을 피한다).

YAML 형식 (단위는 키 이름에 적는다. 예: ``pressure_Pa``, ``temperature_K``)
    3.0                                             상수
    {type: constant, value: 3.0}                    상수
    {type: step, at_s: 10, before: 1.0, after: 0.0} 계단
    {type: ramp, start_s: 0, end_s: 30, from: 157.1, to: 0.0}   선형 변화, 앞뒤는 끝값 유지
    {type: table, t_s: [...], values: [...], interpolation: linear|step|loglog}
                                                    표 (범위 밖은 끝값 유지). loglog는 양수 표의 log-log 보간
    {type: exponential, start_s: 0, from: 1.0, to: 0.0, tau_s: 5.0}   1차 지수 변화
기울기 불연속 시각(breakpoints): 계단·램프 양 끝·표의 모든 점(linear/step)·지수 시작.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np


class SignalError(ValueError):
    """신호 정의 오류 (파일·키를 메시지에 적는다)."""


class Signal:
    """t → float. 하위 클래스가 ``value``와 ``breakpoints``를 정한다."""

    breakpoints: tuple = ()

    def __call__(self, t):
        v = float(self.value(float(t)))
        if not math.isfinite(v):
            raise FloatingPointError(f"signal {self.describe()} is not finite at t={t}")
        return v

    def value(self, t):  # pragma: no cover - abstract
        raise NotImplementedError

    def describe(self) -> dict:
        return {"type": type(self).__name__}

    def scaled(self, factor, offset=0.0):
        return Affine(self, float(factor), float(offset))

    def range(self):
        """신호가 가질 수 있는 값 범위 (min, max) — 입력 범위 검사용."""
        lo, hi = math.inf, -math.inf
        for t in (*self.breakpoints, 0.0):
            v = self(t)
            lo, hi = min(lo, v), max(hi, v)
        return lo, hi


@dataclass(frozen=True)
class Constant(Signal):
    v: float

    def value(self, t):
        return self.v

    def describe(self):
        return {"type": "constant", "value": self.v}


@dataclass(frozen=True)
class Step(Signal):
    at_s: float
    before: float
    after: float

    @property
    def breakpoints(self):
        return (self.at_s,)

    def value(self, t):
        return self.after if t >= self.at_s else self.before

    def describe(self):
        return {"type": "step", "at_s": self.at_s, "before": self.before, "after": self.after}


@dataclass(frozen=True)
class Ramp(Signal):
    start_s: float
    end_s: float
    v0: float
    v1: float

    def __post_init__(self):
        if not self.end_s > self.start_s:
            raise SignalError(f"ramp end_s ({self.end_s}) must exceed start_s ({self.start_s})")

    @property
    def breakpoints(self):
        return (self.start_s, self.end_s)

    def value(self, t):
        if t <= self.start_s:
            return self.v0
        if t >= self.end_s:
            return self.v1
        return self.v0 + (self.v1 - self.v0) * (t - self.start_s) / (self.end_s - self.start_s)

    def describe(self):
        return {"type": "ramp", "start_s": self.start_s, "end_s": self.end_s, "from": self.v0, "to": self.v1}


@dataclass(frozen=True)
class Exponential(Signal):
    start_s: float
    v0: float
    v1: float
    tau_s: float

    def __post_init__(self):
        if not self.tau_s > 0:
            raise SignalError("exponential tau_s must be > 0")

    @property
    def breakpoints(self):
        return (self.start_s,)

    def value(self, t):
        if t <= self.start_s:
            return self.v0
        return self.v1 + (self.v0 - self.v1) * math.exp(-(t - self.start_s) / self.tau_s)

    def describe(self):
        return {"type": "exponential", "start_s": self.start_s, "from": self.v0, "to": self.v1, "tau_s": self.tau_s}


@dataclass(frozen=True)
class Table(Signal):
    t_s: tuple
    values: tuple
    interpolation: str = "linear"

    def __post_init__(self):
        t = np.asarray(self.t_s, dtype=float)
        v = np.asarray(self.values, dtype=float)
        if t.ndim != 1 or t.size < 1 or t.shape != v.shape or not np.all(np.isfinite(t)) or not np.all(np.isfinite(v)):
            raise SignalError("table t_s and values must be finite 1-D arrays of equal length")
        if np.any(np.diff(t) <= 0):
            raise SignalError("table t_s must be strictly increasing")
        if self.interpolation not in ("linear", "step", "loglog"):
            raise SignalError(f"table interpolation {self.interpolation!r} (linear, step, loglog)")
        if self.interpolation == "loglog" and (np.any(t <= 0) or np.any(v <= 0)):
            raise SignalError("loglog table needs positive t_s and values")

    @property
    def breakpoints(self):
        return () if self.interpolation == "loglog" else tuple(float(x) for x in self.t_s)

    def value(self, t):
        ts, vs = np.asarray(self.t_s, dtype=float), np.asarray(self.values, dtype=float)
        if self.interpolation == "step":
            i = int(np.searchsorted(ts, t, side="right")) - 1
            return float(vs[max(i, 0)])
        if self.interpolation == "loglog":
            tt = min(max(t, ts[0]), ts[-1])
            return float(np.exp(np.interp(np.log(tt), np.log(ts), np.log(vs))))
        return float(np.interp(t, ts, vs))

    def describe(self):
        return {"type": "table", "t_s": list(self.t_s), "values": list(self.values),
                "interpolation": self.interpolation}


@dataclass(frozen=True)
class Affine(Signal):
    base: Signal
    factor: float
    offset: float = 0.0

    @property
    def breakpoints(self):
        return self.base.breakpoints

    def value(self, t):
        return self.factor * self.base(t) + self.offset

    def describe(self):
        return {"type": "affine", "factor": self.factor, "offset": self.offset, "base": self.base.describe()}


@dataclass(frozen=True)
class Product(Signal):
    parts: tuple

    @property
    def breakpoints(self):
        return tuple(sorted({b for p in self.parts for b in p.breakpoints}))

    def value(self, t):
        out = 1.0
        for p in self.parts:
            out *= p(t)
        return out

    def describe(self):
        return {"type": "product", "parts": [p.describe() for p in self.parts]}


def _num(spec, key, where):
    if not isinstance(spec, dict) or spec.get(key) is None:
        raise SignalError(f"{where}: missing {key}")
    v = spec[key]
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        raise SignalError(f"{where}.{key} must be a finite number (got {v!r})")
    return float(v)


def make_signal(spec, where="signal", *, time_shift=0.0) -> Signal:
    """YAML 값 → Signal. ``time_shift``는 사건 기준 시각(예: 트립 시각)만큼 신호를 민다."""
    if isinstance(spec, Signal):
        return spec
    if spec is None:
        raise SignalError(f"{where}: signal is null (미정 입력)")
    if isinstance(spec, bool):
        raise SignalError(f"{where}: boolean is not a signal")
    if isinstance(spec, (int, float)):
        if not math.isfinite(spec):
            raise SignalError(f"{where}: constant must be finite")
        return Constant(float(spec))
    if not isinstance(spec, dict) or "type" not in spec:
        raise SignalError(f"{where}: signal must be a number or a mapping with 'type'")
    kind = spec["type"]
    s = float(time_shift)
    if kind == "constant":
        return Constant(_num(spec, "value", where))
    if kind == "step":
        return Step(_num(spec, "at_s", where) + s, _num(spec, "before", where), _num(spec, "after", where))
    if kind == "ramp":
        return Ramp(_num(spec, "start_s", where) + s, _num(spec, "end_s", where) + s,
                    _num(spec, "from", where), _num(spec, "to", where))
    if kind == "exponential":
        return Exponential(_num(spec, "start_s", where) + s, _num(spec, "from", where), _num(spec, "to", where),
                           _num(spec, "tau_s", where))
    if kind == "table":
        t = spec.get("t_s")
        v = spec.get("values")
        if t is None or v is None:
            raise SignalError(f"{where}: table needs t_s and values")
        return Table(tuple(float(x) + s for x in t), tuple(float(x) for x in v),
                     spec.get("interpolation", "linear"))
    raise SignalError(f"{where}: unknown signal type {kind!r}")


def breakpoints_of(*signals, t0=-math.inf, t1=math.inf):
    """여러 신호의 기울기 불연속 시각을 (t0, t1) 안에서 정렬해 돌려준다."""
    pts = set()
    for sig in signals:
        if sig is None:
            continue
        for b in getattr(sig, "breakpoints", ()):
            if t0 < b < t1:
                pts.add(float(b))
    return tuple(sorted(pts))


@dataclass
class SignalBank:
    """이름 → Signal. builder가 만든 신호를 실행기·출력이 한곳에서 찾도록 모아 둔다."""

    signals: dict = field(default_factory=dict)

    def add(self, name, signal):
        if name in self.signals:
            raise ValueError(f"duplicate signal name {name!r}")
        self.signals[name] = signal
        return signal

    def breakpoints(self, t0=-math.inf, t1=math.inf):
        return breakpoints_of(*self.signals.values(), t0=t0, t1=t1)

    def values(self, t):
        return {name: sig(t) for name, sig in self.signals.items()}

    def describe(self):
        return {name: sig.describe() for name, sig in self.signals.items()}
