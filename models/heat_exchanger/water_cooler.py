"""SCS 열교환기 SCHE (Role 4): He 배관 셀 ↔ 냉각수 대향류 UA 모델.

He 측은 SCS 경로의 Piping(노드 400, SCHE shell)이고, 이 Component는 물 측 셀 온도와 열률을 가진다.
    Q_i = UA_i (T_He,i − T_w,m,i),   T_w,m,i = ½ (T_w,in,i + T_w,out,i)                 He → 물 [W]
    ṁ_w c_p,w (T_w,out,i − T_w,in,i) − Q_i = 0                                      물 셀 에너지 (대향류: 물은 He 출구 쪽에서 들어온다)
    UA_i = UA_design · a_i · (|ṁ_He|_s / ṁ_He,design)^n                             a_i: 셀 열전달면적 비 (합 1)
양쪽 열수지: He 셀이 잃는 열 = 물 셀이 받는 열 (ThermalLink sche.to_a = −Q, 물 측은 이 Component 잔차에 같은 Q).
금속 축열: 관 금속 열용량은 무시한다 [가정, 문서화] (2.25Cr-1Mo 물성 미확보, geometry materials 2.25Cr-1Mo null).
설계점 UA [계산] R19 Table 5.4-7: Q 23.7 MW, He 892.15 → 497.15 K, 물 316.15 → 505.15 K 대향류 LMTD → UA = Q/LMTD.
경계: 냉각수 입구 온도 T_w,in(t), 유량 ṁ_w(t) 신호 (operation.yaml boundaries.scs_water).
"""
from __future__ import annotations

import numpy as np

from interfaces.component import Component
from models._inputs import ModelInputMissing
from models.thermal_link import ThermalLink
from physics import pressure_loss as pl


def counterflow_lmtd(T_h_in, T_h_out, T_c_in, T_c_out):
    d1, d2 = T_h_in - T_c_out, T_h_out - T_c_in
    if d1 <= 0 or d2 <= 0:
        raise ValueError("counterflow temperatures must not cross")
    return d1 if abs(d1 - d2) < 1e-12 else (d1 - d2) / np.log(d1 / d2)


class WaterCooledHX(Component):
    """대향류 물 냉각 열교환기의 물 측 (He 측은 ``pipe``)."""

    def __init__(self, pipe, *, UA_design, m_he_design, flow_exponent, water_flow, water_inlet_T, cp_water,
                 area_fraction=None, name="sche", initial_T=None):
        for label, v in (("UA_design_W_K", UA_design), ("helium_flow_design_kg_s", m_he_design),
                         ("flow_exponent", flow_exponent), ("water_cp_J_kgK", cp_water)):
            if v is None:
                raise ModelInputMissing(f"SCHE needs {label}")
            if label != "flow_exponent" and not float(v) > 0:
                raise ValueError(f"SCHE {label} must be > 0")
        if water_flow is None or water_inlet_T is None:
            raise ModelInputMissing("SCHE needs cooling-water flow and inlet temperature signals "
                                    "(operation.yaml boundaries.scs_water)")
        self.pipe = pipe
        self.name = name
        self.UA = float(UA_design)
        self.m_ref = float(m_he_design)
        self.n = float(flow_exponent)
        if not 0.0 <= self.n <= 1.0:
            raise ValueError("SCHE flow_exponent must be in [0, 1]")
        self.m_w, self.T_w_in = water_flow, water_inlet_T
        self.cp_w = float(cp_water)
        a = np.full(pipe.n, 1.0 / pipe.n) if area_fraction is None else np.asarray(area_fraction, dtype=float)
        if a.shape != (pipe.n,) or not np.isclose(a.sum(), 1.0):
            raise ValueError("SCHE area_fraction must match the pipe cells and sum to 1")
        self.a = a
        self.m_eps = pl.mdot_epsilon(self.m_ref, 1e-4)
        self.T0 = initial_T

    @property
    def T_key(self):
        return self.key("T_water_out")

    def register(self, registry):
        T0 = float(self.T_w_in(0.0)) if self.T0 is None else self.T0
        registry.register(self.T_key, kind="algebraic", unit="K", shape=(self.pipe.n,), initial=T0, scale=1000.0)

    def _water_inlet_temperatures(self, t, T_out):
        """대향류: 물은 He 마지막 셀로 들어와 첫 셀로 나간다. 셀 i 입구 = 셀 i+1 출구."""
        T_in = np.empty_like(T_out)
        T_in[-1] = float(self.T_w_in(t))
        T_in[:-1] = T_out[1:]
        return T_in

    def heat(self, t, y, context):
        fs = self.pipe.coupling_state(t, y, context)
        m = np.asarray(fs["m_dot"], dtype=float)
        m_abs = np.sqrt(m * m + self.m_eps * self.m_eps)
        UA = self.UA * self.a * (m_abs / self.m_ref) ** self.n
        T_out = np.asarray(context.get(y, self.T_key), dtype=float)
        T_in = self._water_inlet_temperatures(t, T_out)
        return UA * (fs["T_bulk"] - 0.5 * (T_in + T_out)), T_in, T_out

    def transfer(self, t, y, context):
        Q, _, _ = self.heat(t, y, context)
        return -Q, Q.copy()

    def link(self):
        return ThermalLink(self.name, self.transfer)

    def residual(self, t, y, ydot, context):
        Q, T_in, T_out = self.heat(t, y, context)
        m_w = float(self.m_w(t))
        if m_w < 0:
            raise ValueError("SCHE water flow must be ≥ 0")
        return m_w * self.cp_w * (T_out - T_in) - Q

    def residual_ids(self):
        return tuple(self.key(f"water_energy[{i}]") for i in range(self.pipe.n))

    def residual_scales(self):
        return np.full(self.pipe.n, 1.0e3)

    def heat_removed(self, t, y, context):
        Q, _, _ = self.heat(t, y, context)
        return float(Q.sum())

    def outputs(self, t, y, context):
        Q, T_in, T_out = self.heat(t, y, context)
        return {self.key("Q_removed"): float(Q.sum()), self.key("T_water_outlet"): float(T_out[0]),
                self.key("T_water_inlet"): float(T_in[-1]), self.key("m_water"): float(self.m_w(t))}

    @property
    def breakpoints(self):
        return tuple(b for s in (self.m_w, self.T_w_in) for b in getattr(s, "breakpoints", ()))
