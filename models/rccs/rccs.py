"""RCCS.

``RCCS0Sink``   RCCS-0 고정 온도 열침원 (독립 상태 없음). RPV 외면 → 원자로 공동 → RCCS 경계(r 4.633 m)로
                복사와 정체 공기 전도를 한 경로로 계산하는 ThermalLink 전달 함수다 (side a = RPV, side b = 열침원).
                Q_i = ε_eff σ A_i (T_i⁴ − T_s⁴) + 2π k_air Δz_i (T_i − T_s) / ln(r_s / r_o)
                ε_eff = 1/(1/ε_RPV + (r_o/r_s)(1/ε_RCCS − 1)) (동심 원통), A_i = 2π r_o Δz_i
                R1 Table I.10: 경계 30 °C, ε 0.80, 하부 단열. RPV ε 0.85, 공기 0.068 W/(m·K) (R1 Table AIV.1).
``RCCS``        RCCS-1 집중 공기 루프 (선택, rccs.model_level = RCCS-1)
    RPV 외면 → 패널: 위 RCCS-0 식에서 T_s 대신 패널 온도 상태 T_p (링크 rpv_rccs, side b = 패널)
    패널 축열   C_p Ṫ_p = Σ_i Q_i − Q_pa                          (C_p = 패널 강재 질량 × c_p, 입력)
    패널 → 공기 Q_pa = h_air A_pa (T_p − T_air,m),  T_air,m = (T_amb + T_out)/2,  h_air: McEligot 기체 강제대류
                (공기 물성, 층류 바닥값 shape 입력)
    공기 에너지 ṁ c_p,air (T_out − T_amb) − Q_pa = 0
    자연순환    g H_c (ρ_amb − ρ_out) − (K_tot + f L/D_h) ṁ|ṁ|_s / (2 ρ_m A²) = 0
                H_c: 굴뚝(가열 공기 기둥) 유효 높이 입력, ρ = p_atm/(R_air T), f: Churchill (원관/평행평판)
    상태  {name}.T_panel (differential), {name}.m_air (algebraic), {name}.T_air_out (algebraic)
    입력  주변 온도 T_amb(t) 신호, 공기 물성(data/properties/air.yaml), 굴뚝 높이·손실계수·유로 면적·D_h·패널
          면적·열용량 (config/geometry.yaml rccs.rccs1). 굴뚝 높이는 출처 상충으로 null → 실행 전 입력 필요.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import yaml
from scipy.optimize import brentq

from interfaces.component import Component
from models._inputs import GEOMETRY, ModelInputMissing, require
from models.thermal_link import ThermalLink
from physics import pressure_loss as pl
from physics.heat_transfer.correlations import make_convection_correlation
from physics.heat_transfer.radiation import STEFAN_BOLTZMANN, effective_emissivity_gray_enclosure

AIR_FILE = Path(__file__).resolve().parents[2] / "data" / "properties" / "air.yaml"
RCCS1_REQUIRED = ("chimney_height_m", "air_flow_area_m2", "hydraulic_diameter_m", "heated_length_m",
                  "loss_coefficient_K", "panel_air_side_area_m2", "panel_heat_capacity_J_K", "duct_shape")


class AirProperties:
    """이상기체 공기 (data/properties/air.yaml): ρ = p/(R T), μ·k Sutherland, c_p 상수."""

    def __init__(self, path=AIR_FILE):
        with Path(path).open(encoding="utf-8") as f:
            a = yaml.safe_load(f)["air"]
        self.R = float(a["specific_gas_constant_J_kgK"])
        self.cp_const = float(a["cp_J_kgK"])
        self._mu = a["viscosity_sutherland"]
        self._k = a["conductivity_sutherland"]
        self.p_atm = float(a["pressure_Pa"])
        self.valid_T_K = tuple(a["valid_T_K"])
        self.source = a["source"]

    @staticmethod
    def _sutherland(T, x0, T0, S):
        T = np.asarray(T, dtype=float)
        return x0 * (T / T0) ** 1.5 * (T0 + S) / (T + S)

    def density(self, T, p=None):
        return (self.p_atm if p is None else p) / (self.R * np.asarray(T, dtype=float))

    def viscosity(self, T):
        m = self._mu
        return self._sutherland(T, m["mu0_Pa_s"], m["T0_K"], m["S_K"])

    def conductivity(self, T):
        k = self._k
        return self._sutherland(T, k["k0_W_mK"], k["T0_K"], k["S_K"])

    def cp(self, T):
        return np.full(np.shape(T), self.cp_const)[()]


class RCCS0Sink:
    """RCCS-0 고정 온도 경계. ``config``는 geometry.yaml ``rccs`` dict, ``vessel``은 ``Vessel``/``HeatStructure``."""

    def __init__(self, config, vessel, properties, *, T_sink, name="rpv_rccs", include_air_conduction=True):
        if not config or "boundary" not in config:
            raise ModelInputMissing(f"{GEOMETRY}: missing rccs.boundary")
        b = config["boundary"]
        self.r_s = require(b, "radius_m", "rccs.boundary")
        self.eps_s = require(b, "emissivity", "rccs.boundary")
        if T_sink is None:
            raise ModelInputMissing("config/operation.yaml: missing boundaries.rccs.boundary_temperature_K")
        self.T_sink = T_sink
        self.vessel = vessel
        if self.r_s <= vessel.r_o:
            raise ValueError("RCCS boundary radius must exceed the RPV outer radius")
        self.eps_eff = float(effective_emissivity_gray_enclosure(properties.emissivity("pressure_vessel"),
                                                                 self.eps_s, vessel.r_o / self.r_s))
        self.area = 2.0 * math.pi * vessel.r_o * vessel.dz
        self.G_air = (2.0 * math.pi * properties.fixed_conductivity("air") * vessel.dz / math.log(self.r_s / vessel.r_o)
                      if include_air_conduction else np.zeros(vessel.n))
        self.name = name

    @property
    def T_s(self):
        return float(self.T_sink(0.0)) if callable(self.T_sink) else float(self.T_sink)

    def sink_temperature(self, t):
        return float(self.T_sink(t)) if callable(self.T_sink) else float(self.T_sink)

    def heat_removed(self, T, T_s=None):
        T = np.asarray(T, dtype=float)
        Ts = self.T_s if T_s is None else T_s
        return (self.eps_eff * STEFAN_BOLTZMANN * self.area * (T ** 4 - Ts ** 4) + self.G_air * (T - Ts))

    def _vessel_surface(self, y, context):
        """(노드 온도, 반 셀 컨덕턴스 또는 None)."""
        if hasattr(self.vessel, "surface_temperature"):
            return (self.vessel.surface_temperature(y, context, "outer"),
                    self.vessel.surface_conductance(y, context, "outer"))
        return np.asarray(context.get(y, self.vessel.T_key), dtype=float), None

    def transfer_to(self, T_node, G_half, T_s):
        if G_half is None:
            return self.heat_removed(T_node, T_s)
        T_w = T_node
        for _ in range(3):                    # 표면 온도 고정점 (반 셀 저항 직렬)
            G_ext = (self.eps_eff * STEFAN_BOLTZMANN * self.area * (T_w ** 2 + T_s ** 2) * (T_w + T_s) + self.G_air)
            Q = (T_node - T_s) * G_half * G_ext / (G_half + G_ext)
            T_w = T_node - Q / G_half
        return Q

    def transfer(self, t, y, context):
        T, G = self._vessel_surface(y, context)
        Q = self.transfer_to(T, G, self.sink_temperature(t))
        return -Q, np.array([Q.sum()])

    def link(self):
        return ThermalLink(self.name, self.transfer)

    @property
    def breakpoints(self):
        return tuple(getattr(self.T_sink, "breakpoints", ())) if callable(self.T_sink) else ()


class RCCS(Component):
    """RCCS-1 집중 공기 루프. ``config``는 geometry.yaml ``rccs`` dict (boundary + rccs1)."""

    def __init__(self, config=None, air_properties=None, *, vessel=None, solid_properties=None, ambient_T=None,
                 initial=None, name="rccs", link_name="rpv_rccs", extra_link_keys=()):
        self.config = {} if config is None else dict(config)
        self.air = air_properties
        self.vessel = vessel
        self.sp = solid_properties
        self.ambient_T = ambient_T
        self.initial = initial
        self.name = name
        self.link_name = link_name
        self.extra_link_keys = list(extra_link_keys)     # 패널이 받는 다른 링크 열률 키 (예: HS-10 상부헤드 복사)
        self._ready = False
        if self.config and vessel is not None:
            self._setup()

    def _setup(self):
        r1 = self.config.get("rccs1") or {}
        missing = [k for k in RCCS1_REQUIRED if r1.get(k) is None]
        if missing:
            raise ModelInputMissing(f"{GEOMETRY}: RCCS-1 needs rccs.rccs1.{missing} (굴뚝 높이는 출처 상충, "
                                    "panel_reference 참고)")
        if self.air is None or self.ambient_T is None or self.sp is None:
            raise ModelInputMissing("RCCS-1 needs air properties (data/properties/air.yaml), ambient temperature "
                                    "signal (operation.yaml boundaries.rccs.ambient_temperature_K) and solid properties")
        self.H = float(r1["chimney_height_m"])
        self.A = float(r1["air_flow_area_m2"])
        self.D = float(r1["hydraulic_diameter_m"])
        self.L = float(r1["heated_length_m"])
        self.K = float(r1["loss_coefficient_K"])
        self.A_pa = float(r1["panel_air_side_area_m2"])
        self.C_p = float(r1["panel_heat_capacity_J_K"])
        self.shape = r1["duct_shape"]
        for name in ("H", "A", "D", "L", "A_pa", "C_p"):
            if not getattr(self, name) > 0:
                raise ValueError(f"RCCS-1 {name} must be > 0")
        if self.K < 0:
            raise ValueError("RCCS-1 loss_coefficient_K must be ≥ 0")
        self.phi_s = pl.PHI_S_CIRCULAR if self.shape == "circular" else pl.PHI_S_PARALLEL_PLATES
        b = self.config["boundary"]
        self.cavity = RCCS0Sink(self.config, self.vessel, self.sp, T_sink=0.0, name=self.link_name)
        self.corr = make_convection_correlation("mceligot")
        T0 = (self.initial or {}).get("T_panel", float(self.ambient_T(0.0)) + 50.0)
        self.T_p0 = float(T0)
        self._ready = True

    def _require(self):
        if not self._ready:
            raise ModelInputMissing("RCCS requires models/rccs/rccs.py RCCS-1 inputs (geometry rccs.rccs1, air "
                                    "properties, ambient temperature) and the RPV model")

    @property
    def keys(self):
        return {k: self.key(k) for k in ("T_panel", "m_air", "T_air_out")}

    def register(self, registry):
        self._require()
        T_amb = float(self.ambient_T(0.0))
        if not math.isfinite(T_amb) or T_amb <= 0.0:
            raise ValueError("RCCS-1 initial ambient temperature must be positive and finite")
        T_out = T_amb + 30.0
        m_air = (self.initial or {}).get("m_air")
        if m_air is None:
            m_air = self._initial_air_flow(T_amb, T_out)
        registry.register(self.key("T_panel"), kind="differential", unit="K", initial=self.T_p0, scale=1000.0)
        registry.register(self.key("m_air"), kind="algebraic", unit="kg/s", initial=float(m_air), scale=10.0)
        registry.register(self.key("T_air_out"), kind="algebraic", unit="K", initial=T_out, scale=1000.0)

    # -------------------------------------------------------------- 링크 (RPV → 패널)
    def transfer(self, t, y, context):
        T, G = self.cavity._vessel_surface(y, context)
        Q = self.cavity.transfer_to(T, G, float(context.get(y, self.key("T_panel"))))
        return -Q, np.array([Q.sum()])

    def link(self):
        return ThermalLink(self.link_name, self.transfer)

    # -------------------------------------------------------------- 물리량
    def _air_state(self, t, y, context):
        T_amb = float(self.ambient_T(t))
        T_out = float(context.get(y, self.key("T_air_out")))
        if not math.isfinite(T_out) or T_out <= 0.0:
            raise FloatingPointError("RCCS-1 trial air outlet temperature must be positive and finite")
        m = float(context.get(y, self.key("m_air")))
        T_m = 0.5 * (T_amb + T_out)
        return T_amb, T_out, m, T_m

    def _air_momentum(self, T_amb, T_out, T_m, m):
        a = self.air
        rho_amb, rho_out, rho_m = (float(a.density(T)) for T in (T_amb, T_out, T_m))
        mu = float(a.viscosity(T_m))
        m_eps = 1e-3
        m_abs = math.sqrt(m * m + m_eps * m_eps)
        Re = m_abs * self.D / (self.A * mu)
        f = float(pl.darcy_friction_factor(Re, 0.0, self.phi_s))
        dp_loss = (self.K + f * self.L / self.D) * m * m_abs / (2.0 * rho_m * self.A ** 2)
        return pl.GRAVITY * self.H * (rho_amb - rho_out) - dp_loss

    def _initial_air_flow(self, T_amb, T_out):
        """Balance buoyancy and pressure loss at the initial outlet temperature."""
        T_m = 0.5 * (T_amb + T_out)

        def momentum(m):
            return self._air_momentum(T_amb, T_out, T_m, m)

        upper = 10.0
        while momentum(upper) > 0.0:
            upper *= 2.0
        return brentq(momentum, 0.0, upper)

    def panel_to_air(self, t, y, context):
        T_amb, T_out, m, T_m = self._air_state(t, y, context)
        T_p = float(context.get(y, self.key("T_panel")))
        a = self.air
        state = dict(m_dot=np.array([m]), T_bulk=np.array([T_m]), T_wall=np.array([T_p]),
                     mu=np.atleast_1d(a.viscosity(T_m)), k=np.atleast_1d(a.conductivity(T_m)),
                     cp=np.atleast_1d(a.cp(T_m)), rho=np.atleast_1d(a.density(T_m)))
        geom = dict(D_h=np.array([self.D]), A_flow=np.array([self.A]),
                    shape="circular" if self.shape == "circular" else "parallel_plates")
        h = float(np.asarray(self.corr.coefficient(state, geom), dtype=float)[0])
        return h * self.A_pa * (T_p - T_m), h

    def residual(self, t, y, ydot, context):
        self._require()
        a = self.air
        T_amb, T_out, m, T_m = self._air_state(t, y, context)
        Q_pa, _ = self.panel_to_air(t, y, context)
        rates = getattr(context, "heat_rates", {}) or {}
        key = f"{self.link_name}.to_b"
        if key not in rates:
            raise ModelInputMissing(f"RCCS-1: heat rate {key!r} missing from the context")
        Q_in = float(np.sum(rates[key])) + sum(float(np.sum(rates[k])) for k in self.extra_link_keys)
        return np.array([
            self.C_p * float(context.get(ydot, self.key("T_panel"))) - (Q_in - Q_pa),
            m * float(a.cp(T_m)) * (T_out - T_amb) - Q_pa,
            self._air_momentum(T_amb, T_out, T_m, m),
        ])

    def residual_ids(self):
        return (self.key("panel_energy"), self.key("air_energy"), self.key("air_momentum")) if self._ready else None

    def residual_scales(self):
        return np.array([1.0e3, 1.0e3, 1.0e-2]) if self._ready else None

    def heat_to_ambient(self, t, y, context):
        """공기가 계통 밖으로 가져가는 열 [W] = ṁ c_p (T_out − T_amb)."""
        T_amb, T_out, m, T_m = self._air_state(t, y, context)
        return m * float(self.air.cp(T_m)) * (T_out - T_amb)

    def heat_capacity(self, T):
        return np.full(np.shape(T), self.C_p)

    def outputs(self, t, y, context):
        T_amb, T_out, m, _ = self._air_state(t, y, context)
        Q_pa, h = self.panel_to_air(t, y, context)
        return {self.key("T_panel"): float(context.get(y, self.key("T_panel"))), self.key("m_air"): m,
                self.key("T_air_out"): T_out, self.key("T_ambient"): T_amb, self.key("Q_to_air"): Q_pa,
                self.key("h_air"): h}

    @property
    def breakpoints(self):
        return tuple(getattr(self.ambient_T, "breakpoints", ()))
