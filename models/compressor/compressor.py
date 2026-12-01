"""Compressor(주순환기·SCS 순환기) 압력상승, 회전자 관성, 헬륨 가열.

체적 없는 두 포트 장치. 포트는 ``helium_inlet``(흡입), ``helium_outlet``(토출)이다.

모드 (``mode``)
    "prescribed_flow"   유량 지정 ṁ_in − ṁ_set(t) = 0, 승압 dp_comp는 미지수 (S0 정상 초기화·SCS 근사 기동).
    "performance"       ω(t) = ω0 · s(t) (s: 정규화 속도 신호). 승압 = 성능곡선 ΔP(ω, ṁ, ρ_in) — 유량은 계통 Δp 균형이 정한다.
                        ω0: speed_given이면 그 값, 아니면 정상 계에서 ṁ_set을 맞추는 미지수 ``{name}.speed0``(보정)로 구해 과도에 넘긴다.
    "coastdown_inertia" 회전자 관성 ODE  I ω̇ = τ_drive(t) − τ_fluid(ω, ṁ) − c_loss ω.
                        τ_drive(t) = τ_drive0 · d(t) (d: 구동 신호, 트립 사건이면 0), τ_drive0는 정상 토크 균형 미지수
                        ``{name}.drive_torque0``로 구해 과도에 넘긴다. 유량은 계통 Δp 균형이 정한다 (유량을 0으로 강제하지 않음).
유체 토크 (torque_model)
    "homologous"  τ = (ρ/ρ_r) τ_r [b0 α² + b1 α ν + b2 ν|ν|], τ_r = ΔP_r V̇_r / (η_r ω_r), b0 + b1 + b2 = 1
    "efficiency"  τ = ΔP V̇ / (η_r ω_s), ω_s = √(ω² + ω_ε²) — 정격 근처 근사 (정지 회전자 토크는 0으로 감)
헬륨 가열 (heat_model)
    "cubic_similarity"  Q = Q_rated (|ṁ|/ṁ_rated)³ (상사법칙 근사, 기존 모드)
    "shaft_power"       Q = 축동력 P_shaft: 관성 모드는 τ_fluid ω, 그 밖은 ΔP V̇ / η_r. 압축기 손실(1 − η)과
                        하류 마찰 소산(ΔP V̇)이 모두 He에 열로 남는다고 보고 축동력 전체를 순환기 위치에 넣는다 [가정: 저마하수
                        에너지식에는 마찰 소산항이 없으므로 위치만 다르고 총량은 같다]. 전동기 손실은 He 밖.
residual
    질량 ṁ_in + ṁ_out = 0, 운동량 p_out − p_in − ΔP = 0, 유출 엔탈피 2개 (유동 방향 가중 w로 Δh 배분),
    모드별: prescribed_flow → ṁ − ṁ_set, performance 정상 보정 → ṁ − ṁ_set, coastdown_inertia → 토크 식
    (정상: τ_drive0 − τ_fluid − c ω = 0과 ṁ − ṁ_set 또는 ω − ω_given; 과도: I ω̇ − (...) = 0).
"""
from __future__ import annotations

import math

import numpy as np

from interfaces.component import Component
from interfaces.ports import FluidStreamPort
from models._inputs import ModelInputMissing
from physics import pressure_loss as pl

MODES = ("prescribed_flow", "performance", "coastdown_inertia")
HEAT_MODELS = ("cubic_similarity", "shaft_power")
TORQUE_MODELS = ("homologous", "efficiency")


class Compressor(Component):
    """주순환기. ``config``는 operation.yaml ``compressor`` dict (정격값)."""

    def __init__(self, config=None, properties=None, *, name="main_circulator", mode=None, m_dot_set=None,
                 m_rated=None, performance=None, speed_schedule=None, speed_given=None, geometry=None, initial=None,
                 inertia=None, drive_signal=None, loss_torque_coefficient=None, torque_model=None,
                 torque_coefficients=None, heat_model="cubic_similarity", efficiency=None, steady=False,
                 calibrated=None, eps_mdot_rel=1.0e-4, p_sys_key="p_sys"):
        self.config = dict(config or {})
        self.properties = properties
        self.name = name
        self.mode = mode
        self.m_dot_set = m_dot_set
        self.m_rated = m_rated
        self.performance = performance
        self.speed_schedule = speed_schedule
        self.speed_given = None if speed_given is None else float(speed_given)
        self.geometry = dict(geometry or {})
        self.initial = None if initial is None else {k: float(v) for k, v in initial.items()}
        self.inertia = inertia
        self.drive_signal = drive_signal
        self.loss_c = loss_torque_coefficient
        self.torque_model = torque_model
        self.torque_coefficients = torque_coefficients
        self.heat_model = heat_model
        self.efficiency = efficiency
        self.steady = bool(steady)
        self.calibrated = dict(calibrated or {})
        self.eps_mdot_rel = float(eps_mdot_rel)
        self.p_sys_key = p_sys_key
        self.tripped_at = None

    # -------------------------------------------------------------- 입력
    def _check(self):
        if self.mode is None or not self.config or self.properties is None:
            raise ModelInputMissing(f"Compressor '{self.name}': mode, config/operation.yaml compressor section "
                                    "and properties are required")
        if self.mode not in MODES:
            raise ValueError(f"Compressor mode must be one of {MODES}")
        if self.heat_model not in HEAT_MODELS:
            raise ValueError(f"Compressor heat_model must be one of {HEAT_MODELS}")
        if self.mode == "coastdown_inertia":
            if self.inertia is None:
                raise ModelInputMissing("Compressor mode 'coastdown_inertia' needs the rotor inertia I_circ_rotor "
                                        "(config/geometry.yaml compressor.rotational_inertia_kg_m2 is null, M09)")
            if not float(self.inertia) > 0:
                raise ValueError("rotor inertia must be > 0")
            if self.loss_c is None:
                raise ModelInputMissing("Compressor mode 'coastdown_inertia' needs compressor.loss_torque_coefficient_"
                                        "N_m_s (bearing/windage; 0 allowed with a stated reason)")
            if self.torque_model not in TORQUE_MODELS:
                raise ModelInputMissing(f"Compressor mode 'coastdown_inertia' needs torque_model in {TORQUE_MODELS}")
            if self.torque_model == "homologous" and self.torque_coefficients is None:
                raise ModelInputMissing("torque_model 'homologous' needs compressor.torque_curve coefficients b0, b1, b2 "
                                        "(M09)")
        if self.mode in ("performance", "coastdown_inertia"):
            if self.performance is None:
                raise ModelInputMissing("Compressor mode 'performance'/'coastdown_inertia' requires a performance map "
                                        "provider (M09, no validated curve yet)")
            if self.mode == "performance" and self.speed_schedule is None:
                raise ModelInputMissing("Compressor mode 'performance' requires a performance map provider "
                                        "and speed_schedule (normalized speed signal)")
            if self.m_dot_set is None and self.speed_given is None and not self.calibrated:
                raise ValueError(f"Compressor '{self.name}': give m_dot_set (calibrate speed in steady) or speed_given")
        if self.mode == "prescribed_flow" and self.m_dot_set is None:
            raise ValueError("Compressor mode 'prescribed_flow' requires m_dot_set (kg/s or callable t → kg/s)")
        if self.m_rated is None or not self.m_rated > 0:
            raise ValueError("Compressor requires m_rated (kg/s at which rated_heat_to_helium_W applies)")
        if self.initial is None or any(k not in self.initial for k in ("m_dot", "T", "p")):
            raise ValueError(f"Compressor '{self.name}' requires initial=dict(m_dot, T, p)")
        q = self.config.get("rated_heat_to_helium_W")
        if q is None:
            raise ModelInputMissing("config/operation.yaml: missing compressor.rated_heat_to_helium_W")
        self.Q_rated = float(q)
        if self.heat_model == "shaft_power" or self.mode == "coastdown_inertia":
            if self.efficiency is None:
                raise ModelInputMissing("compressor heat_model 'shaft_power' / torque models need "
                                        "compressor.rated_efficiency (config/operation.yaml)")
            if not 0.0 < float(self.efficiency) <= 1.0:
                raise ValueError("compressor efficiency must be in (0, 1]")
        self.m_eps = pl.mdot_epsilon(self.m_rated, self.eps_mdot_rel)
        if not self.steady:
            for key in self._steady_only():
                if key not in self.calibrated:
                    raise ValueError(f"Compressor '{self.name}' transient needs the steady value {key!r}")

    def _steady_only(self):
        """정상 계에서만 미지수인 보정값 이름."""
        if self.mode == "performance" and self.speed_given is None:
            return ("speed0",)
        if self.mode == "coastdown_inertia":
            return ("drive_torque0",)
        return ()

    def _pk(self, port, field):
        return self.key(f"{port}.{field}")

    @property
    def rated_speed(self):
        return float(self.performance.rated_speed)

    # -------------------------------------------------------------- 등록
    def register(self, registry):
        self._check()
        he, ini = self.properties, self.initial
        h0 = float(he.enthalpy(ini["p"], ini["T"]))
        for port, m in (("helium_inlet", ini["m_dot"]), ("helium_outlet", -ini["m_dot"])):
            registry.register(self._pk(port, "p"), kind="algebraic", unit="Pa", initial=ini["p"], scale=1.0e5)
            registry.register(self._pk(port, "m_dot"), kind="algebraic", unit="kg/s", initial=m,
                              scale=float(self.m_rated))
            registry.register(self._pk(port, "h_outflow"), kind="algebraic", unit="J/kg", initial=h0, scale=abs(h0))
            registry.register(self._pk(port, "h_instream"), kind="algebraic", unit="J/kg", initial=h0, scale=abs(h0))
        if self.mode == "prescribed_flow":
            dp0 = float(self.config.get("rated_pressure_rise_Pa") or 1.0e4)
            registry.register(self.key("dp_comp"), kind="algebraic", unit="Pa", initial=dp0, scale=1.0e4)
        if self.mode == "performance" and self.steady and self.speed_given is None:
            registry.register(self.key("speed0"), kind="algebraic", unit="rad/s", initial=self.rated_speed,
                              scale=self.rated_speed)
        if self.mode == "coastdown_inertia":
            w0 = self.speed_given if self.speed_given is not None else self.rated_speed
            if not self.steady and "omega0" in self.calibrated:
                w0 = float(self.calibrated["omega0"])
            registry.register(self.key("omega"), kind="differential", unit="rad/s", initial=w0,
                              scale=self.rated_speed)
            if self.steady:
                registry.register(self.key("drive_torque0"), kind="algebraic", unit="N*m",
                                  initial=self.rated_torque(), scale=self.rated_torque())

    def ports(self):
        return {port: FluidStreamPort(self._pk(port, "p"), self._pk(port, "m_dot"), self._pk(port, "h_outflow"),
                                      self._pk(port, "h_instream"), medium="helium")
                for port in ("helium_inlet", "helium_outlet")}

    # -------------------------------------------------------------- 사건
    def event_actions(self):
        return {"trip": self.trip}

    def trip(self, t):
        """구동 토크·속도 지령을 0으로 (관성 모드는 τ_drive = 0, 속도 지정 모드는 s(t) = 0)."""
        if self.mode == "prescribed_flow":
            raise ValueError(f"{self.name}: trip needs mode 'coastdown_inertia' or 'performance' "
                             "(prescribed flow would force the flow; give a flow signal instead)")
        if self.tripped_at is None:
            self.tripped_at = float(t)
        return ()

    def breakpoints(self):
        pts = []
        for sig in (self.speed_schedule, self.drive_signal, self.m_dot_set):
            pts += list(getattr(sig, "breakpoints", ()) if sig is not None else ())
        return tuple(pts)

    # -------------------------------------------------------------- 물리량
    def rated_torque(self):
        perf = self.performance
        V_r = perf.rated_mass_flow / perf.rated_density
        return perf.rated_pressure_rise * V_r / (float(self.efficiency) * perf.rated_speed)

    def _inlet_state(self, y, context):
        he = self.properties
        p_sys = float(context.get(y, self.p_sys_key))
        h_in = float(context.get(y, self._pk("helium_inlet", "h_instream")))
        return dict(p=p_sys, h=h_in, T=float(he.temperature(p_sys, h_in)), rho=float(he.density(p_sys, h_in)))

    def speed(self, t, y, context):
        """현재 회전 속도 ω [rad/s] (prescribed_flow는 None)."""
        if self.mode == "coastdown_inertia":
            return float(context.get(y, self.key("omega")))
        if self.mode == "performance":
            if self.speed_given is not None:
                w0 = self.speed_given
            elif self.steady:
                w0 = float(context.get(y, self.key("speed0")))
            else:
                w0 = float(self.calibrated["speed0"])
            sig = self.speed_schedule
            s = (0.0 if self.tripped_at is not None and t >= self.tripped_at else
                 float(sig.at(t, y, context)) if hasattr(sig, "at") else float(sig(t)))
            return w0 * s
        return None

    def pressure_rise(self, t, y, context):
        if self.mode == "prescribed_flow":
            return float(context.get(y, self.key("dp_comp")))
        result = self.performance.evaluate(speed=self.speed(t, y, context),
                                           mass_flow=float(context.get(y, self._pk("helium_inlet", "m_dot"))),
                                           inlet_state=self._inlet_state(y, context), geometry=self.geometry)
        return float(result["pressure_rise"])

    def fluid_torque(self, t, y, context):
        perf = self.performance
        w = self.speed(t, y, context)
        st = self._inlet_state(y, context)
        m = float(context.get(y, self._pk("helium_inlet", "m_dot")))
        if self.torque_model == "homologous":
            b0, b1, b2 = (float(self.torque_coefficients[k]) for k in ("b0", "b1", "b2"))
            alpha = w / perf.rated_speed
            nu = (m / st["rho"]) / (perf.rated_mass_flow / perf.rated_density)
            return st["rho"] / perf.rated_density * self.rated_torque() * (b0 * alpha * alpha + b1 * alpha * nu
                                                                          + b2 * nu * abs(nu))
        dp = self.pressure_rise(t, y, context)
        w_eps = 0.02 * perf.rated_speed
        return dp * (m / st["rho"]) / (float(self.efficiency) * math.sqrt(w * w + w_eps * w_eps))

    def shaft_power(self, t, y, context, m_dot=None):
        """He에 전달되는 축동력 [W] (heat_model shaft_power)."""
        if self.mode == "coastdown_inertia":
            return self.fluid_torque(t, y, context) * self.speed(t, y, context)
        m = float(context.get(y, self._pk("helium_inlet", "m_dot"))) if m_dot is None else m_dot
        st = self._inlet_state(y, context)
        return self.pressure_rise(t, y, context) * (m / st["rho"]) / float(self.efficiency)

    def heat_to_helium(self, m_dot, t=None, y=None, context=None):
        """(Q [W], Δh [J/kg]). cubic_similarity: Q = Q_rated (|ṁ|_sm/ṁ_rated)³."""
        m_abs = float(pl.smooth_abs(m_dot, self.m_eps))
        if self.heat_model == "cubic_similarity" or y is None:
            dh = self.Q_rated * m_abs * m_abs / self.m_rated ** 3
            return dh * m_abs, dh
        Q = self.shaft_power(t, y, context, m_dot=m_dot)
        return Q, Q / m_abs

    def drive_torque(self, t, y, context):
        if self.steady:
            return float(context.get(y, self.key("drive_torque0")))
        sig = self.drive_signal
        d = 1.0 if sig is None else (float(sig.at(t, y, context)) if hasattr(sig, "at") else float(sig(t)))
        if self.tripped_at is not None and t >= self.tripped_at:
            d = 0.0
        return float(self.calibrated["drive_torque0"]) * d

    # -------------------------------------------------------------- residual
    def residual(self, t, y, ydot, context):
        self._check()
        g = lambda key: float(context.get(y, key))  # noqa: E731
        m_in, m_out = g(self._pk("helium_inlet", "m_dot")), g(self._pk("helium_outlet", "m_dot"))
        _, dh = self.heat_to_helium(m_in, t, y, context)
        w = float(pl.direction_weight(m_in, self.m_eps))
        r = [m_in + m_out,
             g(self._pk("helium_outlet", "p")) - g(self._pk("helium_inlet", "p")) - self.pressure_rise(t, y, context),
             g(self._pk("helium_outlet", "h_outflow")) - (g(self._pk("helium_inlet", "h_instream")) + w * dh),
             g(self._pk("helium_inlet", "h_outflow")) - (g(self._pk("helium_outlet", "h_instream")) + (1.0 - w) * dh)]
        ms = self.m_dot_set
        target = (None if ms is None else ms.at(t, y, context) if hasattr(ms, "at") else
                  ms(t) if callable(ms) else ms)
        if self.mode == "prescribed_flow":
            r.append(m_in - float(target))
        elif self.mode == "performance" and self.steady and self.speed_given is None:
            r.append(m_in - float(target))
        elif self.mode == "coastdown_inertia":
            omega = g(self.key("omega"))
            balance = self.drive_torque(t, y, context) - self.fluid_torque(t, y, context) - float(self.loss_c) * omega
            if self.steady:
                r.append(balance)
                r.append(m_in - float(target) if self.speed_given is None else omega - self.speed_given)
            else:
                r.append(float(self.inertia) * float(context.get(ydot, self.key("omega"))) - balance)
        return np.asarray(r, dtype=float)

    def residual_ids(self):
        if self.mode not in MODES:
            return None
        ids = [self.key("mass"), self.key("momentum"), self._pk("helium_outlet", "outflow_enthalpy"),
               self._pk("helium_inlet", "outflow_enthalpy")]
        if self.mode == "prescribed_flow":
            ids.append(self.key("prescribed_flow"))
        elif self.mode == "performance" and self.steady and self.speed_given is None:
            ids.append(self.key("speed_calibration"))
        elif self.mode == "coastdown_inertia":
            ids.append(self.key("torque_balance"))
            if self.steady:
                ids.append(self.key("speed_calibration" if self.speed_given is None else "speed_given"))
        return tuple(ids)

    def residual_scales(self):
        if self.mode not in MODES or self.m_rated is None:
            return None
        m = float(self.m_rated)
        cp = (float(self.properties.cp(self.initial["p"], self.initial["T"]))
              if self.properties is not None and self.initial is not None else 5195.0)
        s = [m, 1.0e3, cp * 10.0, cp * 10.0]
        if self.mode == "prescribed_flow" or (self.mode == "performance" and self.steady and self.speed_given is None):
            s.append(m)
        elif self.mode == "coastdown_inertia":
            s.append(1e-3 * self.rated_torque())
            if self.steady:
                s.append(m if self.speed_given is None else self.rated_speed * 1e-3)
        return np.asarray(s, dtype=float)

    def jacobian_dependencies(self):
        mass_flow = self._pk("helium_inlet", "m_dot")
        return {self._pk(port, "outflow_enthalpy"): (mass_flow,)
                for port in ("helium_inlet", "helium_outlet")}

    # -------------------------------------------------------------- 보정값·출력
    def steady_parameters(self, y, context):
        """정상해 → 과도 보정값 (speed0, drive_torque0, omega0)."""
        out = {}
        if self.mode == "performance" and self.speed_given is None:
            out["speed0"] = float(context.get(y, self.key("speed0")))
        if self.mode == "coastdown_inertia":
            out["drive_torque0"] = float(context.get(y, self.key("drive_torque0")))
            out["omega0"] = float(context.get(y, self.key("omega")))
        return out

    def outputs(self, t, y, context):
        m_in = float(context.get(y, self._pk("helium_inlet", "m_dot")))
        q, _ = self.heat_to_helium(m_in, t, y, context)
        out = {self.key("pressure_rise"): float(context.get(y, self._pk("helium_outlet", "p"))
                                                - context.get(y, self._pk("helium_inlet", "p"))),
               self.key("m_dot"): m_in, self.key("Q_to_helium"): q}
        w = self.speed(t, y, context)
        if w is not None:
            out[self.key("omega")] = w
        if self.mode == "coastdown_inertia":
            out[self.key("torque_fluid")] = self.fluid_torque(t, y, context)
            out[self.key("torque_drive")] = self.drive_torque(t, y, context)
        return out
