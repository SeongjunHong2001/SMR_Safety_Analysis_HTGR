"""경계조건 Component: 시간 함수 압력·온도·유량·열·주입, 파단 방출, 릴리프 밸브.

모든 값은 상수 또는 ``system.signals`` 신호(t → 값)로 준다. 경계는 연결되지 않은 유체 포트 하나에 붙어
StreamJunction 대신 그 포트의 residual 2개(유량 또는 압력, 유입 stream 엔탈피)를 준다.

``FlowBoundary(port, m_dot(t), T_in(t))``       포트 유량 지정 (장치로 들어오면 +) + 유입 엔탈피
``PressureBoundary(port, p(t), T_in(t))``       포트 압력 지정 + 역류 시 유입 엔탈피
``InjectionBoundary(port, m_dot(t), h(t), composition)``  외부 주입(물 유입 등). 유량 ≥ 0, 조성은 system.composition이 받는다
``BreakFlow(port, area(t), Cd, p_back(t))``     파단 방출: 이상기체 임계/아임계 노즐 유량, 질량·엔탈피를 계통 밖으로
``ReliefValve(port, ...)``                     압력 작동 릴리프 밸브 (개도 상태 x, 설정압·개방 대역·행정 시간)
``HeatBoundary``                               열률 신호 Q(t) [W] — Plenum heat_rate나 Piping heat_source로 넘긴다

파단 유량 (이상기체 등엔트로피 노즐, γ = c_p/c_v, R = c_p − c_v)
    r = p_b/p_0, r_c = (2/(γ+1))^{γ/(γ−1)}
    임계(r ≤ r_c)  G = p_0 √(γ/(R T_0)) (2/(γ+1))^{(γ+1)/(2(γ−1))}
    아임계         G = p_0 √( 2γ/((γ−1) R T_0) (r^{2/γ} − r^{(γ+1)/γ}) )
    ṁ = Cd A G.  r_c에서 두 식의 값·기울기가 같다 (C¹). r → 1 근처 √ 특이점은 r ≥ 1 − δ에서 선형으로 0에 잇는다 (δ = 1e-3).
    역류(대기 유입, 공기 침입)는 모델하지 않는다 — r > 1이면 유량 0 [가정, 문서화].
    정체 상태 p_0 = 포트 압력, T_0 = 포트 유출 엔탈피의 온도 (플레넘 속도 무시).
"""
from __future__ import annotations

from bisect import bisect_right
import math

import numpy as np

from interfaces.component import Component
from models._inputs import ModelInputMissing
from system.signals import Constant, make_signal


def _sig(value, where):
    if value is None:
        return None
    return value if callable(value) else make_signal(value, where)


class _PortBC(Component):
    """포트 하나에 residual 2개를 주는 경계의 공통 부분."""

    def __init__(self, name, port):
        self.name = name
        self.port = port

    def register(self, registry):
        pass

    def connected_ports(self):
        return (self.port,)

    def breakpoints(self):
        pts = []
        for v in vars(self).values():
            pts += list(getattr(v, "breakpoints", ()) if callable(v) else ())
        return tuple(pts)


class FlowBoundary(_PortBC):
    """포트 유량 지정 (장치로 들어오는 방향 +) + 유입 stream 엔탈피 h_in(t)."""

    def __init__(self, name, port, *, m_dot, h_in):
        super().__init__(name, port)
        self.m_dot = _sig(m_dot, f"{name}.m_dot")
        self.h_in = _sig(h_in, f"{name}.h_in")

    def residual(self, t, y, ydot, context):
        g = lambda k: float(context.get(y, k))  # noqa: E731
        return np.array([g(self.port.m_dot) - self.m_dot(t), g(self.port.h_instream) - self.h_in(t)])

    def residual_ids(self):
        return (f"{self.name}.mass_flow", f"{self.name}.instream")

    def residual_scales(self):
        return np.array([100.0, 1e6])


class PressureBoundary(_PortBC):
    """포트 압력 지정 + 역류(장치로 유입) 시 유입 엔탈피 h_in(t)."""

    def __init__(self, name, port, *, p, h_in):
        super().__init__(name, port)
        self.p = _sig(p, f"{name}.p")
        self.h_in = _sig(h_in, f"{name}.h_in")

    def residual(self, t, y, ydot, context):
        g = lambda k: float(context.get(y, k))  # noqa: E731
        return np.array([g(self.port.p) - self.p(t), g(self.port.h_instream) - self.h_in(t)])

    def residual_ids(self):
        return (f"{self.name}.pressure", f"{self.name}.instream")

    def residual_scales(self):
        return np.array([1e3, 1e6])


class InjectionBoundary(FlowBoundary):
    """외부 주입 (물·증기 유입 등): ṁ(t) ≥ 0을 포트로 넣고 h(t)를 유입 엔탈피로 준다.

    composition: 주입 유체의 성분 질량분율 dict (예: {'H2O': 1.0}). 전역 조성 보존은 system.composition이 맡는다.
    """

    def __init__(self, name, port, *, m_dot, h_in, composition=None):
        super().__init__(name, port, m_dot=m_dot, h_in=h_in)
        self.composition = dict(composition or {"He": 1.0})
        if not math.isclose(sum(self.composition.values()), 1.0, abs_tol=1e-9):
            raise ValueError(f"{name}: injection composition must sum to 1")

    def residual(self, t, y, ydot, context):
        m = self.m_dot(t)
        if m < 0:
            raise ValueError(f"{self.name}: injection flow must be ≥ 0 (got {m})")
        return super().residual(t, y, ydot, context)

    def mass_rate(self, t, y, context):
        return float(context.get(y, self.port.m_dot))

    def enthalpy_rate(self, t, y, context):
        return float(context.get(y, self.port.m_dot)) * float(context.get(y, self.port.h_instream))


# ---------------------------------------------------------------------------------------------
# 파단·릴리프
# ---------------------------------------------------------------------------------------------
def ideal_gas_mass_flux(p0, T0, p_back, gamma, R, *, delta=1.0e-3):
    """등엔트로피 노즐 질량유속 G [kg/(m² s)]와 임계 여부 (위 식, r ≥ 1이면 0)."""
    if p0 <= 0 or T0 <= 0:
        raise FloatingPointError("break upstream state must be positive")
    g = gamma
    r = p_back / p0
    rc = (2.0 / (g + 1.0)) ** (g / (g - 1.0))
    coef = p0 * math.sqrt(1.0 / (R * T0))

    def sub(rr):
        return coef * math.sqrt(max(2.0 * g / (g - 1.0) * (rr ** (2.0 / g) - rr ** ((g + 1.0) / g)), 0.0))

    if r <= rc:
        return coef * math.sqrt(g) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0))), True
    if r >= 1.0:
        return 0.0, False
    if r > 1.0 - delta:
        return sub(1.0 - delta) * (1.0 - r) / delta, False
    return sub(r), False


class BreakFlow(_PortBC):
    """파단 방출 경계. ``port``는 플레넘의 추가 포트, ``properties``는 He(혼합) 물성.

    area(t) [m²] (파단 전 0), Cd [-], p_back(t) [Pa]. residual: 포트 유량 + ṁ_break = 0, 유입 엔탈피 = 포트 유출 엔탈피.
    """

    def __init__(self, name, port, properties, *, area, discharge_coefficient, back_pressure, p_scale=1.0e5,
                 m_scale=1.0, source=""):
        super().__init__(name, port)
        if discharge_coefficient is None or area is None or back_pressure is None:
            raise ModelInputMissing(f"{name}: break needs area_m2(t), discharge_coefficient and back_pressure_Pa(t)")
        self.properties = properties
        self.area = _sig(area, f"{name}.area_m2")
        self.Cd = float(discharge_coefficient)
        if not 0.0 < self.Cd <= 1.0:
            raise ValueError(f"{name}: discharge coefficient must be in (0, 1]")
        self.p_back = _sig(back_pressure, f"{name}.back_pressure_Pa")
        self.m_scale = float(m_scale)
        self.source = source

    def opening(self, t, y, context):
        return 1.0

    def mass_flow(self, t, y, context):
        """방출 유량 ṁ_break ≥ 0 [kg/s]와 임계 여부."""
        he = self.properties
        p0 = float(context.get(y, self.port.p))
        h0 = float(context.get(y, self.port.h_outflow))
        T0 = float(he.temperature(p0, h0))
        cp, cv = float(he.cp(p0, T0)), float(he.cv(p0, T0))
        A = float(self.area(t)) * self.opening(t, y, context)
        if A < 0:
            raise ValueError(f"{self.name}: break area must be ≥ 0")
        if A == 0.0:
            return 0.0, False
        G, choked = ideal_gas_mass_flux(p0, T0, float(self.p_back(t)), cp / cv, cp - cv)
        return self.Cd * A * G, choked

    def residual(self, t, y, ydot, context):
        g = lambda k: float(context.get(y, k))  # noqa: E731
        m, _ = self.mass_flow(t, y, context)
        return np.array([g(self.port.m_dot) + m, g(self.port.h_instream) - g(self.port.h_outflow)])

    def residual_ids(self):
        return (f"{self.name}.discharge", f"{self.name}.instream")

    def jacobian_dependencies(self):
        # A closed break has zero pressure/enthalpy derivatives at initialization.
        return {f"{self.name}.discharge": (self.port.p, self.port.h_outflow)}

    def residual_scales(self):
        return np.array([1e-3 * self.m_scale, 1e6])

    def mass_rate(self, t, y, context):
        """계통으로 들어오는 질량률 (방출이면 음수)."""
        return float(context.get(y, self.port.m_dot))

    def enthalpy_rate(self, t, y, context):
        return float(context.get(y, self.port.m_dot)) * float(context.get(y, self.port.h_outflow))

    def outputs(self, t, y, context):
        m, choked = self.mass_flow(t, y, context)
        return {f"{self.name}.m_dot": m, f"{self.name}.choked": float(choked),
                f"{self.name}.area_m2": float(self.area(t))}


class ReliefValve(BreakFlow):
    """압력 작동 릴리프 밸브 (방출 경계). 개도 상태 x (differential).

    완화 모델은 x_t = ramp((p − p_set)/Δp_open), ẋ = tanh((x_t − x)/0.02)/t_stroke를 쓴다.
    별도 재착좌압을 주면 압력 사건으로 전개방 및 재착좌를 전환한다. 유효 면적 = A_relief x.
    """

    def __init__(self, name, port, properties, *, flow_area, discharge_coefficient, back_pressure, setpoint,
                 opening_band=None, stroke_time=None, reseat=None, steady=False, **kw):
        if setpoint is None or flow_area is None:
            raise ModelInputMissing(f"{name}: relief valve needs flow_area_m2 and setpoint_Pa")
        super().__init__(name, port, properties, area=Constant(float(flow_area)),
                         discharge_coefficient=discharge_coefficient, back_pressure=back_pressure, **kw)
        self.p_set = float(setpoint)
        self.p_reseat = None if reseat is None else float(reseat)
        self.switch_times = []
        self.steady = bool(steady)
        if self.p_reseat is None:
            if opening_band is None or stroke_time is None:
                raise ModelInputMissing(f"{name}: gradual opening needs opening_band_Pa and stroke_time_s")
            self.dp_band, self.t_stroke = float(opening_band), float(stroke_time)
            if not (self.dp_band > 0 and self.t_stroke > 0):
                raise ValueError(f"{name}: opening_band and stroke_time must be > 0")
        elif not (0.0 < self.p_reseat < self.p_set < math.inf):
            raise ValueError(f"{name}: expected 0 < reseat_Pa < setpoint_Pa")

    @property
    def x_key(self):
        return f"{self.name}.x"

    def register(self, registry):
        kind = "differential" if self.p_reseat is None else "algebraic"
        registry.register(self.x_key, kind=kind, unit="-", initial=0.0, scale=1.0)

    def switch(self, t):
        self.switch_times.append(t)

    def opening(self, t, y, context):
        if self.p_reseat is not None:
            return float(bisect_right(self.switch_times, t) % 2)
        return float(np.clip(context.get(y, self.x_key), 0.0, 1.0))

    def residual(self, t, y, ydot, context):
        from models.valve.valve import smooth_ramp01
        base = super().residual(t, y, ydot, context)
        p = float(context.get(y, self.port.p))
        x = float(context.get(y, self.x_key))
        if self.p_reseat is not None:
            stroke = x - self.opening(t, y, context)
        else:
            x_t = smooth_ramp01((p - self.p_set) / self.dp_band)
            stroke = (x - x_t) if self.steady else float(context.get(ydot, self.x_key)) - math.tanh((x_t - x) / 0.02) / self.t_stroke
        return np.concatenate((base, [stroke]))

    def residual_ids(self):
        return super().residual_ids() + (f"{self.name}.stroke",)

    def jacobian_dependencies(self):
        return {f"{self.name}.discharge": (self.port.p, self.port.h_outflow, self.x_key),
                f"{self.name}.stroke": (self.port.p,)}

    def residual_scales(self):
        scale = 1e-3 if self.steady or self.p_reseat is not None else 1.0 / self.t_stroke
        return np.concatenate((super().residual_scales(), [scale]))

    def outputs(self, t, y, context):
        out = super().outputs(t, y, context)
        out[f"{self.name}.x"] = self.opening(t, y, context)
        return out


class HeatBoundary:
    """열률 경계 Q(t) [W] (장치로 들어오면 +). Plenum(heat_rate=...)·Piping(heat_source=...)에 넘긴다."""

    def __init__(self, name, Q, *, cells=None):
        self.name = name
        self.Q = _sig(Q, f"{name}.Q_W")
        self.cells = cells

    def __call__(self, t, y=None, context=None, pipe=None):
        q = self.Q(t)
        if self.cells is None:
            return q
        w = np.asarray(self.cells, dtype=float)
        return q * w / w.sum()

    @property
    def breakpoints(self):
        return self.Q.breakpoints


# 기존 이름 호환 (contracts 시험): 상태 없는 일반 경계 자리. 실제 경계는 위 클래스를 쓴다.
class Boundary(Component):
    """외부 급수/증기/냉각조건 자리 (구 골격). 생산 경로는 FlowBoundary·PressureBoundary 등을 쓴다."""

    def __init__(self, config=None, properties=None):
        self.config = config or {}
        self.properties = properties

    def register(self, registry):
        raise NotImplementedError("Boundary: use FlowBoundary / PressureBoundary / InjectionBoundary / BreakFlow")

    def residual(self, t, y, ydot, context):
        raise NotImplementedError("Boundary: use FlowBoundary / PressureBoundary / InjectionBoundary / BreakFlow")
