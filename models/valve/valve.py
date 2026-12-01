"""밸브: 체크·차단·제어 밸브 두 포트 장치 (체적 없음).

상태  ``{name}.x`` 개도 [-] (differential). 포트 ``helium_inlet``/``helium_outlet`` (유량은 장치로 들어오면 양수).
residual
    질량    ṁ_in + ṁ_out = 0                                  (체적 없음 → 닫히는 동안에도 질량 보존)
    에너지  h_out,outlet − h_instream,inlet = 0, h_out,inlet − h_instream,outlet = 0   (등엔탈피, 에너지 보존)
    운동량  Δp x_e² − K̃(x) ṁ|ṁ|_s / (2 ρ A²) = 0
            x_e = x_leak + (1 − x_leak) x (누설 유효 개도), K̃ = K_open x_e² + K_throttle (1 − x_e²)
            → x = 1: Δp = K_open ṁ²/(2ρA²),  닫힘: ṁ = x_leak A √(2ρΔp/K_throttle) (누설 유량)
            Δp = p_in − p_out (정방향 양수), |ṁ|_s = √(ṁ² + ṁ_ε²) (영유량 근처 선형화)
    개도    ẋ = (1/t_s) tanh((x_t − x)/δ),  t_s = 여는 중이면 opening_time_s, 닫는 중이면 closing_time_s (매끄러운 전환)
            → 목표까지 거의 일정 속도(행정 시간), 목표 δ 이내에서 지수 접근.
    정상 계(steady=True)는 평형식 x − x_t = 0을 쓴다 (ẋ = 0에서 tanh 포화로 Jacobian 행이 0이 되는 것을 막는다).
목표 개도 x_t
    check       x_t = ramp((Δp − Δp_crack)/Δp_full): 정방향 Δp가 개방 시작 Δp를 넘으면 열리고, 역방향이면 닫힘(누설만)
    isolation   x_t = 지령 신호 d(t) ∈ [0, 1], 사건 close/open이 지령을 덮어쓴다
    control     x_t = 지령 신호 또는 제어기 출력 (system/control.py)
"""
from __future__ import annotations

import math

import numpy as np

from interfaces.component import Component
from interfaces.ports import FluidStreamPort
from models._inputs import ModelInputMissing
from physics import pressure_loss as pl

TYPES = ("check", "isolation", "control")
REQUIRED = {
    "check": ("flow_area_m2", "K_open", "K_throttle", "leakage_area_fraction", "opening_time_s", "closing_time_s",
              "cracking_dp_Pa", "full_open_dp_Pa"),
    "isolation": ("flow_area_m2", "K_open", "K_throttle", "leakage_area_fraction", "opening_time_s", "closing_time_s"),
    "control": ("flow_area_m2", "K_open", "K_throttle", "leakage_area_fraction", "opening_time_s", "closing_time_s"),
}
DELTA = 0.02          # 개도 접근 대역 (2 %)


def smooth_ramp01(z, d=0.05):
    """0 → 1 매끄러운 경사 (softplus 차)."""
    sp = lambda v: d * np.logaddexp(0.0, v / d)  # noqa: E731
    return float(sp(z) - sp(z - 1.0))


class Valve(Component):
    """두 포트 밸브. ``config``는 밸브 입력 dict (위 REQUIRED 키, 단위는 키 이름)."""

    def __init__(self, config=None, properties=None, *, name="valve", valve_type=None, demand=None, initial=None,
                 m_nominal=None, eps_mdot_rel=1.0e-4, p_sys_key="p_sys", source=None, steady=False):
        self.config = dict(config or {})
        self.properties = properties
        self.name = name
        self.type = valve_type or self.config.get("type")
        self.demand = demand
        self.initial = None if initial is None else {k: float(v) for k, v in initial.items()}
        self.m_nominal = m_nominal
        self.eps_mdot_rel = float(eps_mdot_rel)
        self.p_sys_key = p_sys_key
        self.source = source or "config"
        self.steady = bool(steady)
        self.commands = []                # 사건 시각순 (t, 개도 지령)
        self._ready = False
        if self.config:
            self._setup()

    def _setup(self):
        if self.type not in TYPES:
            raise ValueError(f"Valve '{self.name}': type must be one of {TYPES} (got {self.type!r})")
        missing = [k for k in REQUIRED[self.type] if self.config.get(k) is None]
        if missing:
            raise ModelInputMissing(f"Valve '{self.name}' ({self.source}): missing required input(s) {missing}")
        c = self.config
        self.A = float(c["flow_area_m2"])
        self.K_open = float(c["K_open"])
        self.K_thr = float(c["K_throttle"])
        self.x_leak = float(c["leakage_area_fraction"])
        self.t_open, self.t_close = float(c["opening_time_s"]), float(c["closing_time_s"])
        if not (self.A > 0 and self.K_open >= 0 and self.K_thr > 0 and 0 < self.x_leak < 0.1
                and self.t_open > 0 and self.t_close > 0):
            raise ValueError(f"Valve '{self.name}': need A > 0, K_open ≥ 0, K_throttle > 0, 0 < leakage < 0.1, "
                             "positive stroke times")
        if self.type == "check":
            self.dp_crack, self.dp_full = float(c["cracking_dp_Pa"]), float(c["full_open_dp_Pa"])
            if self.dp_crack < 0 or not self.dp_full > 0:
                raise ValueError(f"Valve '{self.name}': cracking_dp_Pa ≥ 0 and full_open_dp_Pa > 0")
        elif self.demand is None:
            raise ModelInputMissing(f"Valve '{self.name}' ({self.type}) needs a demand signal d(t) ∈ [0, 1]")
        if self.initial is None or any(k not in self.initial for k in ("m_dot", "T", "p")):
            raise ValueError(f"Valve '{self.name}' requires initial=dict(m_dot, T, p)")
        m_nom = self.m_nominal if self.m_nominal is not None else max(abs(self.initial["m_dot"]), 1.0)
        self.m_nom = float(m_nom)
        self.m_eps = pl.mdot_epsilon(self.m_nom, self.eps_mdot_rel)
        self._ready = True

    def _require(self):
        if not self._ready:
            raise ModelInputMissing(f"Valve '{self.name}': valve config (flow_area_m2, K_open, K_throttle, "
                                    "leakage_area_fraction, stroke times) is required")
        if self.properties is None:
            raise ModelInputMissing(f"Valve '{self.name}': helium properties provider is required")

    def _pk(self, port, field):
        return self.key(f"{port}.{field}")

    # -------------------------------------------------------------- 등록
    def register(self, registry):
        self._require()
        he, ini = self.properties, self.initial
        h0 = float(he.enthalpy(ini["p"], ini["T"]))
        x0 = float(ini.get("x", 1.0 if self.type == "check" else self.demand(0.0)))
        registry.register(self.key("x"), kind="differential", unit="-", initial=x0, scale=1.0)
        for port, m in (("helium_inlet", ini["m_dot"]), ("helium_outlet", -ini["m_dot"])):
            registry.register(self._pk(port, "p"), kind="algebraic", unit="Pa", initial=ini["p"], scale=1.0e5)
            registry.register(self._pk(port, "m_dot"), kind="algebraic", unit="kg/s", initial=m, scale=self.m_nom)
            registry.register(self._pk(port, "h_outflow"), kind="algebraic", unit="J/kg", initial=h0, scale=abs(h0))
            registry.register(self._pk(port, "h_instream"), kind="algebraic", unit="J/kg", initial=h0, scale=abs(h0))

    def ports(self):
        return {port: FluidStreamPort(self._pk(port, "p"), self._pk(port, "m_dot"), self._pk(port, "h_outflow"),
                                      self._pk(port, "h_instream"), medium="helium")
                for port in ("helium_inlet", "helium_outlet")}

    # -------------------------------------------------------------- 사건
    def event_actions(self):
        return {"close": lambda t: self._set_override(t, 0.0), "open": lambda t: self._set_override(t, 1.0)}

    def _set_override(self, t, value):
        if self.type == "check":
            raise ValueError(f"{self.name}: a check valve opens/closes on Δp; it has no close/open command")
        self.commands.append((float(t), float(value)))
        stroke = self.t_close if value < 0.5 else self.t_open
        return (float(t) + stroke,)

    def breakpoints(self):
        return tuple(getattr(self.demand, "breakpoints", ()) if self.demand is not None else ())

    # -------------------------------------------------------------- 물리량
    def target(self, t, y, context):
        if self.type == "check":
            dp = (float(context.get(y, self._pk("helium_inlet", "p")))
                  - float(context.get(y, self._pk("helium_outlet", "p"))))
            return smooth_ramp01((dp - self.dp_crack) / self.dp_full)
        for command_time, value in reversed(self.commands):
            if t >= command_time:
                return value
        d = float(self.demand.at(t, y, context)) if hasattr(self.demand, "at") else float(self.demand(t))
        if not -1e-6 <= d <= 1.0 + 1e-6:
            raise ValueError(f"{self.name}: demand {d} outside [0, 1]")
        return min(max(d, 0.0), 1.0)

    def x_eff(self, x):
        # x는 동역학이 [0, 1]에 둔다. 자르지 않는다 (x = 1에서 유한차분이 한쪽으로 0이 되는 것을 막음)
        return self.x_leak + (1.0 - self.x_leak) * x

    def loss_coefficient(self, x):
        """개도 x에서 K(x) = K̃/x_e² (흐름 면적 A 기준)."""
        xe = self.x_eff(x)
        return self.K_open + self.K_thr * (1.0 / (xe * xe) - 1.0)

    def _rho(self, y, context):
        he = self.properties
        p_sys = float(context.get(y, self.p_sys_key))
        m = float(context.get(y, self._pk("helium_inlet", "m_dot")))
        w = float(pl.direction_weight(m, self.m_eps))
        h = (w * float(context.get(y, self._pk("helium_inlet", "h_instream")))
             + (1.0 - w) * float(context.get(y, self._pk("helium_outlet", "h_instream"))))
        return float(he.density(p_sys, h))

    # -------------------------------------------------------------- residual
    def residual(self, t, y, ydot, context):
        self._require()
        g = lambda key: float(context.get(y, key))  # noqa: E731
        x = g(self.key("x"))
        x_dot = float(context.get(ydot, self.key("x")))
        m_in, m_out = g(self._pk("helium_inlet", "m_dot")), g(self._pk("helium_outlet", "m_dot"))
        dp = g(self._pk("helium_inlet", "p")) - g(self._pk("helium_outlet", "p"))
        xe = self.x_eff(x)
        K_tilde = self.K_open * xe * xe + self.K_thr * (1.0 - xe * xe)
        rho = self._rho(y, context)
        m_abs = math.sqrt(m_in * m_in + self.m_eps * self.m_eps)
        x_t = self.target(t, y, context)
        opening = 0.5 * (1.0 + math.tanh((x_t - x) / DELTA * 5.0))     # 여는 중 1, 닫는 중 0 (매끄러운 전환)
        rate = opening / self.t_open + (1.0 - opening) / self.t_close
        return np.array([
            m_in + m_out,
            dp * xe * xe - K_tilde * m_in * m_abs / (2.0 * rho * self.A * self.A),
            g(self._pk("helium_outlet", "h_outflow")) - g(self._pk("helium_inlet", "h_instream")),
            g(self._pk("helium_inlet", "h_outflow")) - g(self._pk("helium_outlet", "h_instream")),
            (x - x_t) if self.steady else x_dot - rate * math.tanh((x_t - x) / DELTA),
        ])

    def residual_ids(self):
        if not self._ready:
            return None
        return (self.key("mass"), self.key("momentum"), self._pk("helium_outlet", "outflow_enthalpy"),
                self._pk("helium_inlet", "outflow_enthalpy"), self.key("stroke"))

    def jacobian_dependencies(self):
        if self.type == "check":
            return {self.key("stroke"): (self._pk("helium_inlet", "p"),
                                         self._pk("helium_outlet", "p"))}
        return {}

    def residual_scales(self):
        if not self._ready:
            return None
        cp = float(self.properties.cp(self.initial["p"], self.initial["T"])) if self.properties is not None else 5195.0
        # 개도 식: 정상 x − x_t (척도 1e-3), 과도 ẋ − r tanh(...) (척도 = 행정 속도 1/t). 과도 척도를 1e-3/t로 잡으면
        # 압력 반올림 잡음(≈1e-9 Pa)이 dx_t/dΔp/δ로 증폭된 ≈1e-10 /s가 척도화 후 1e-7이 되어 Newton 목표를 못 맞춘다
        return np.array([self.m_nom, 1.0e2, cp * 10.0, cp * 10.0,
                         1.0e-3 if self.steady else 1.0 / min(self.t_open, self.t_close)])

    def outputs(self, t, y, context):
        x = float(context.get(y, self.key("x")))
        return {self.key("x"): x, self.key("m_dot"): float(context.get(y, self._pk("helium_inlet", "m_dot"))),
                self.key("dp"): float(context.get(y, self._pk("helium_inlet", "p"))
                                      - context.get(y, self._pk("helium_outlet", "p"))),
                self.key("K"): self.loss_coefficient(x), self.key("x_target"): self.target(t, y, context)}

    def describe(self):
        d = {"type": self.type, "source": self.source, **{k: self.config.get(k) for k in REQUIRED[self.type]}}
        if self.demand is not None:
            d["demand"] = getattr(self.demand, "describe", lambda: str(self.demand))()
        return d
