"""정체 He 공간: 유로가 아니지만 He 재고량에 들어가는 체적 (배럴–RPV 간극, UPTPS 위 공간).

플레넘의 추가 포트 하나에 연결한다. 벽이 온도를 잡아 준다고 보고(등온, T_s = 입력) 압력 변화에 따라 숨 쉬는
질량만 계산한다 — 감압 시 정체 공간 He가 플레넘으로 빠져나가 보존 재고에 포함된다.
    질량    V ρ_p(p_sys, h_s) ṗ_sys − ṁ = 0           (ṁ: 정체 공간으로 들어가면 양수)
    유출    h_outflow − h_s = 0,  h_s = h(p_sys, T_s)
    수송열  F = ṁ h* (h*: 매끄러운 상류차분, 플레넘에는 −F 적용)
    벽 열   Q_w = −ṁ(h* − h_s) + M ḣ_s − V ṗ_sys → 보존 진단 경계 항
           순수 He에서는 ḣ_s = 0. 혼합 기체는 조성에 따른 h_s·ρ 변화를 모두 포함한다.
등온 [가정]: 정체 공간 He는 큰 금속 면과 접해 있어 압력 변화 시간 척도(수십 초 이상)에서 벽 온도를 따른다고 본다.
           단열 팽창으로 두면 6.4 → 0.1 MPa 감압에서 He가 100 K 아래로 떨어져 물성 범위를 벗어난다.
"""
from __future__ import annotations

import numpy as np

from interfaces.component import Component
from interfaces.ports import FluidStreamPort
from models._inputs import ModelInputMissing
from physics import flow


class StagnantVolume(Component):
    def __init__(self, name, properties, *, volume_m3, temperature_K, initial_p, m_scale=1.0, p_sys_key="p_sys",
                 source="", composition_rates=None):
        if volume_m3 is None or temperature_K is None:
            raise ModelInputMissing(f"stagnant volume {name}: volume_m3 and temperature_K are required")
        self.name = name
        self.properties = properties
        self.V = float(volume_m3)
        self.T_s = temperature_K
        self.p0 = float(initial_p)
        self.m_scale = float(m_scale)
        self.p_sys_key = p_sys_key
        self.source = source
        self.composition_rates = composition_rates
        if not self.V > 0:
            raise ValueError(f"stagnant volume {name}: volume must be > 0")

    def _T(self, t):
        return float(self.T_s(t)) if callable(self.T_s) else float(self.T_s)

    def _pk(self, f):
        return self.key(f"port.{f}")

    def register(self, registry):
        h0 = float(self.properties.enthalpy(self.p0, self._T(0.0)))
        registry.register(self._pk("p"), kind="algebraic", unit="Pa", initial=self.p0, scale=1.0e5)
        registry.register(self._pk("m_dot"), kind="algebraic", unit="kg/s", initial=0.0, scale=self.m_scale)
        registry.register(self._pk("h_outflow"), kind="algebraic", unit="J/kg", initial=h0, scale=abs(h0))
        registry.register(self._pk("h_instream"), kind="algebraic", unit="J/kg", initial=h0, scale=abs(h0))

    def ports(self):
        return {"helium_port": FluidStreamPort(self._pk("p"), self._pk("m_dot"), self._pk("h_outflow"),
                                               self._pk("h_instream"), medium="helium")}

    def h_s(self, t, y, context):
        p_sys = float(context.get(y, self.p_sys_key))
        return float(self.properties.enthalpy(p_sys, self._T(t)))

    def residual(self, t, y, ydot, context):
        he = self.properties
        p_sys = float(context.get(y, self.p_sys_key))
        p_dot = float(context.get(ydot, self.p_sys_key))
        h = self.h_s(t, y, context)
        m = float(context.get(y, self._pk("m_dot")))
        mass = self.V * float(he.drho_dp(p_sys, h)) * p_dot - m
        if hasattr(he, "drho_dw"):                   # 등온 정체 공간: ∂ρ/∂w|_T = −ρ (R_k − R_He)/R_mix
            R, _ = he._mix()
            rho = float(he.density(p_sys, h))
            w_dot = np.array([float(context.get(ydot, k)) for k in he.keys])
            mass += self.V * float(np.sum(-rho * (he.R_i - he.he.R) / R * w_dot))
        return np.array([mass, float(context.get(y, self._pk("h_outflow"))) - h])

    def residual_ids(self):
        return (self.key("mass"), self.key("outflow_enthalpy"))

    def residual_scales(self):
        return np.array([1e-3 * self.m_scale, 1e4])

    # 재고량 (HeliumInventory)
    def helium_volumes(self):
        return np.array([self.V])

    def helium_inventory(self, t, y, context):
        p_sys = float(context.get(y, self.p_sys_key))
        return np.array([float(self.properties.density(p_sys, self.h_s(t, y, context))) * self.V])

    def enthalpy_cells(self, t, y, context):
        return np.array([self.h_s(t, y, context)])

    def boundary_energy_flux(self, y, context, *, reference_enthalpy=0.0):
        """Enthalpy flux into the stagnant volume relative to the given enthalpy."""
        m = float(context.get(y, self._pk("m_dot")))
        h_in = float(context.get(y, self._pk("h_instream"))) - reference_enthalpy
        h_out = float(context.get(y, self._pk("h_outflow"))) - reference_enthalpy
        return m * float(flow.smooth_upwind(m, h_in, h_out, 1e-6 * self.m_scale))

    def wall_heat(self, t, y, context):
        """벽이 He에 준 열 [W] (보존 진단 경계 항, 계통 밖 구조체).

        Q_w = −ṁ(h* − h_s) + M dh_s/dt − V ṗ_sys.
        For mixtures at fixed T_s, both h_s and density change with composition.
        Species rates come from the same source balance as the composition DAE.
        """
        m = float(context.get(y, self._pk("m_dot")))
        p_sys = float(context.get(y, self.p_sys_key))
        h = self.h_s(t, y, context)
        he = self.properties
        rho_p = float(he.drho_dp(p_sys, h))
        composition_density_rate = enthalpy_rate = 0.0
        if hasattr(he, "drho_dw"):
            wd = (np.zeros(len(he.keys)) if self.composition_rates is None
                  else np.asarray(self.composition_rates(t, y, context), dtype=float))
            R, _ = he._mix()
            rho = float(he.density(p_sys, h))
            composition_density_rate = -rho * float((he.R_i - he.he.R) @ wd) / R
            cp_dot = float((he.cp_i - he.he.cp_const) @ wd)
            enthalpy_rate = rho * self.V * cp_dot * (self._T(t) - he.T_ref)
        p_dot = (m / self.V - composition_density_rate) / rho_p
        transport = self.boundary_energy_flux(y, context, reference_enthalpy=h)
        return -transport + enthalpy_rate - self.V * p_dot

    def outputs(self, t, y, context):
        return {self.key("mass_kg"): float(self.helium_inventory(t, y, context)[0]),
                self.key("m_dot"): float(context.get(y, self._pk("m_dot")))}
