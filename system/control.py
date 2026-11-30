"""기본 되먹임 제어기 (Role 5): PI + 출력 한계 + 변화율 한계 + 적분 포화 방지, 구동기 충돌 방지.

제어기 상태 (differential)
    {name}.integral   적분 오차 [측정 단위·s]
    {name}.u          구동기 출력 (정규화 지령, 예: 순환기 속도 비, 밸브 개도, 구동 토크 비)
식
    e        = s_p(t) − m(y)                       (direction = reverse면 부호 반대)
    u*       = clamp_s(b + K_p e + K_i I, u_min, u_max)     clamp_s: 매끄러운 한계 (softplus)
    İ        = e · (1 − σ)                        σ = 포화 정도 (u* 한계 근처 → 1) — 적분 포화 방지
    u̇        = r_max tanh((u* − u)/(r_max τ_u))    변화율 한계 r_max [1/s], 작은 오차에서는 1차 지연 τ_u
정상 초기화: 정상 계에서 u = u₀, I = (u₀ − b − K_p e₀)/K_i 로 고정 (bias = u₀를 쓰면 I₀ = 0).
구동기 연결: 구동기 신호 자리에 ``StateSignal(u 키)``를 넣는다. 장치는 신호가 ``at(t, y, context)``를 가지면 상태에서 읽는다.
충돌 방지: 한 구동기에 제어기 둘, 또는 시간 신호와 제어기를 함께 주면 builder가 오류를 낸다.
측정값: 등록 상태 키(+ index)와 변환(none | helium_temperature: p_sys와 엔탈피에서 온도).
"""
from __future__ import annotations

import math

import numpy as np

from interfaces.component import Component


class StateSignal:
    """상태 벡터에서 읽는 구동기 신호 (제어기 출력)."""

    def __init__(self, key, default=None):
        self.key = key
        self.default = default
        self.breakpoints = ()

    def at(self, t, y, context):
        return float(context.get(y, self.key))

    def __call__(self, t):
        if self.default is None:
            raise RuntimeError(f"StateSignal {self.key} needs the state (call .at(t, y, context))")
        return float(self.default)

    def describe(self):
        return {"type": "controller_output", "state": self.key}


def signal_value(sig, t, y, context):
    """시간 신호 또는 상태 신호의 현재 값."""
    return sig.at(t, y, context) if hasattr(sig, "at") else float(sig(t))


def _softclip(x, lo, hi, w):
    sp = lambda v: w * np.logaddexp(0.0, v / w)  # noqa: E731
    return lo + sp(x - lo) - sp(x - hi)


class PIController(Component):
    def __init__(self, name, *, measured_key, setpoint, kp, ki, bias, u_min, u_max, rate_limit, tau_s,
                 index=None, transform="none", properties=None, direction="direct", u0=None, steady=False,
                 hold_initial=None):
        for label, v in (("kp", kp), ("ki", ki), ("u_min", u_min), ("u_max", u_max), ("rate_limit", rate_limit),
                         ("tau_s", tau_s), ("bias", bias)):
            if v is None:
                raise ValueError(f"controller {name}: {label} is required")
        if not u_max > u_min or not rate_limit > 0 or not tau_s > 0 or ki < 0:
            raise ValueError(f"controller {name}: need u_max > u_min, rate_limit > 0, tau_s > 0, ki ≥ 0")
        if transform not in ("none", "helium_temperature"):
            raise ValueError("controller transform must be none or helium_temperature")
        self.name = name
        self.key_m, self.index, self.transform = measured_key, index, transform
        self.setpoint = setpoint
        self.kp, self.ki, self.bias = float(kp), float(ki), float(bias)
        self.u_min, self.u_max = float(u_min), float(u_max)
        self.r_max, self.tau = float(rate_limit), float(tau_s)
        self.sign = 1.0 if direction == "direct" else -1.0
        self.props = properties
        self.u0 = float(bias if u0 is None else u0)
        self.width = 0.01 * (self.u_max - self.u_min)
        # 정상 계: u = bias, I = 0 고정 (제어기는 정상 운전점을 바꾸지 않는다). hold_initial이면 과도 설정값 =
        # 정상 측정값 m0 + 설정값 신호(변화분). m0는 steady_parameters로 넘어온다.
        self.steady = bool(steady)
        self.hold_initial = hold_initial

    @property
    def output(self):
        return StateSignal(self.key("u"), default=self.u0)

    def measured(self, y, context):
        v = np.asarray(context.get(y, self.key_m), dtype=float)
        v = float(v.ravel()[self.index]) if self.index is not None else float(v)
        if self.transform == "helium_temperature":
            v = float(self.props.temperature(float(context.get(y, "p_sys")), v))
        return v

    def register(self, registry):
        registry.register(self.key("integral"), kind="differential", unit="-", initial=0.0, scale=1.0)
        registry.register(self.key("u"), kind="differential", unit="-", initial=self.u0, scale=1.0)

    def setpoint_value(self, t):
        sp = float(self.setpoint(t))
        return sp + float(self.hold_initial) if self.hold_initial is not None else sp

    def steady_parameters(self, y, context):
        return {"measured0": self.measured(y, context)}

    def _target(self, t, y, context):
        e = self.sign * (self.setpoint_value(t) - self.measured(y, context))
        raw = self.bias + self.kp * e + self.ki * float(context.get(y, self.key("integral")))
        u_star = float(_softclip(raw, self.u_min, self.u_max, self.width))
        sat = 1.0 - math.exp(-abs(raw - u_star) / self.width)
        return e, u_star, sat

    def residual(self, t, y, ydot, context):
        u = float(context.get(y, self.key("u")))
        if self.steady:
            return np.array([float(context.get(y, self.key("integral"))), u - self.u0])
        e, u_star, sat = self._target(t, y, context)
        return np.array([float(context.get(ydot, self.key("integral"))) - e * (1.0 - sat),
                         float(context.get(ydot, self.key("u"))) - self.r_max * math.tanh((u_star - u)
                                                                                            / (self.r_max * self.tau))])

    def residual_ids(self):
        return (self.key("integral_rate"), self.key("output_rate"))

    def residual_scales(self):
        return np.array([1e-3, self.r_max])

    def breakpoints(self):
        return tuple(getattr(self.setpoint, "breakpoints", ()))

    def outputs(self, t, y, context):
        e, u_star, sat = self._target(t, y, context)
        return {self.key("error"): e, self.key("u"): float(context.get(y, self.key("u"))), self.key("u_target"): u_star,
                self.key("measured"): self.measured(y, context), self.key("saturation"): sat}

    def describe(self):
        return {"measured": self.key_m, "index": self.index, "transform": self.transform, "kp": self.kp, "ki": self.ki,
                "bias": self.bias, "limits": [self.u_min, self.u_max], "rate_limit": self.r_max, "tau_s": self.tau,
                "setpoint": getattr(self.setpoint, "describe", lambda: str(self.setpoint))()}
