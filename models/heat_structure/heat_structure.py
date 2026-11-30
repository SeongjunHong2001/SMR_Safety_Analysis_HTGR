"""1D 다층 열구조체: 원통 반경 방향 또는 평판, 축방향 셀마다 독립된 두께 방향 격자.

용도: HS-09 하부 플레넘 바닥(세라믹 타일 + MCSS)·RPV 하부헤드, HS-10 UPTPS·상부헤드, HS-11 hot duct 벽·단열층,
      HS-13 SG 용기, 다절점 RPV 측벽(HS-07, 단일 노드 ``Vessel``과 비교용).

상태  ``{name}.T`` (n_axial, n_nodes) differential [K]. 두께 방향 노드는 층별 등간격 유한체적 중심.
residual  C_ij Ṫ_ij − Σ 두께 방향 전도 − 축방향 전도(선택) − 표면 링크 열률 = 0     (C = ρ c_p(T) V)
표면  안쪽(노드 0)·바깥쪽(노드 n−1). ThermalLink 열률(context.heat_rates)만 받는다. 링크 전달함수는
      ``surface_temperature``(노드 온도)와 ``surface_conductance``(노드 중심 → 표면 반 셀 전도 컨덕턴스 W/K)로
      표면 온도를 직렬 저항으로 계산한다 (``FluidSurfaceLink``, ``RadiationToBoundaryLink``).
      단열 표면은 이유(``adiabatic_reason``)를 반드시 적는다 — 미구현 단열을 막는다.
기하
    cylinder  r_inner_m, 층 두께 → 노드 반지름, A_i = 2π r Δz,  G = 2π k Δz / ln(r_b/r_a)
    slab      area_m2 (축셀별 또는 하나), G = k A / Δx
축방향 셀: z_faces (n_axial+1) 또는 length_m 하나(n_axial = 1).
"""
from __future__ import annotations

import math

import numpy as np

from interfaces.component import Component
from models._inputs import ModelInputMissing
from models.thermal_link import ThermalLink
from models.vessel.vessel import axial_overlap_matrix
from physics.heat_transfer.radiation import STEFAN_BOLTZMANN

GEOMETRIES = ("cylinder", "slab")


class HeatStructure(Component):
    """``config``: dict(geometry, layers=[{material, thickness_m, nodes}], r_inner_m | area_m2, z_faces | length_m)."""

    def __init__(self, config=None, properties=None, *, name="hs", initial=None, inner_links=(), outer_links=(),
                 inner_adiabatic_reason=None, outer_adiabatic_reason=None, axial_conduction=True, source=""):
        self.config = dict(config or {})
        self.properties = properties
        self.name = name
        self.inner_links = tuple(inner_links)       # (링크 이름, "to_a"|"to_b")
        self.outer_links = tuple(outer_links)
        self.inner_reason, self.outer_reason = inner_adiabatic_reason, outer_adiabatic_reason
        self.axial_conduction = bool(axial_conduction)
        self.source = source
        self.initial = initial
        self._ready = False
        if self.config:
            self._setup()

    def _setup(self):
        c, where = self.config, f"heat structure {self.name}"
        self.geometry = c.get("geometry")
        if self.geometry not in GEOMETRIES:
            raise ValueError(f"{where}: geometry must be one of {GEOMETRIES}")
        layers = c.get("layers") or []
        if not layers:
            raise ModelInputMissing(f"{where}: missing layers")
        missing = [f"layers[{i}].{k}" for i, l in enumerate(layers) for k in ("material", "thickness_m", "nodes")
                   if l.get(k) is None]
        if missing:
            raise ModelInputMissing(f"{where} ({self.source}): missing {missing}")
        if c.get("z_faces") is not None:
            z = np.asarray(c["z_faces"], dtype=float)
        elif c.get("length_m") is not None:
            z = np.array([0.0, float(c["length_m"])])
        else:
            raise ModelInputMissing(f"{where}: missing z_faces or length_m")
        self.z_faces = z
        self.dz = np.abs(np.diff(z))
        if np.any(self.dz <= 0):
            raise ValueError(f"{where}: axial cells must have positive length")
        self.n_axial = self.dz.size
        # 두께 방향 노드 경계
        bounds, mats = [0.0], []
        for l in layers:
            n, d = int(l["nodes"]), float(l["thickness_m"])
            if n < 1 or not d > 0:
                raise ValueError(f"{where}: layer nodes ≥ 1 and thickness > 0")
            for _ in range(n):
                bounds.append(bounds[-1] + d / n)
                mats.append(l["material"])
        self.materials = tuple(mats)
        self.n_nodes = len(mats)
        x = np.asarray(bounds)
        if self.geometry == "cylinder":
            if c.get("r_inner_m") is None:
                raise ModelInputMissing(f"{where}: missing r_inner_m")
            r0 = float(c["r_inner_m"])
            self.r_faces = r0 + x
            self.r_nodes = 0.5 * (self.r_faces[:-1] + self.r_faces[1:])
            self.r_i, self.r_o = float(self.r_faces[0]), float(self.r_faces[-1])
            self.V = math.pi * np.multiply.outer(self.dz, self.r_faces[1:] ** 2 - self.r_faces[:-1] ** 2)
            self.area_inner = 2 * math.pi * self.r_i * self.dz
            self.area_outer = 2 * math.pi * self.r_o * self.dz
            self.A_axial = math.pi * (self.r_faces[1:] ** 2 - self.r_faces[:-1] ** 2)
        else:
            area = c.get("area_m2")
            if area is None:
                raise ModelInputMissing(f"{where}: missing area_m2")
            A = np.broadcast_to(np.asarray(area, dtype=float), (self.n_axial,)).copy()
            self.x_faces = x
            self.V = np.multiply.outer(A, np.diff(x))
            self.area_inner = self.area_outer = A
            self.A_axial = None
            self.axial_conduction = False
        if self.initial is None or "T" not in self.initial:
            raise ValueError(f"{where}: initial=dict(T=K) is required")
        T_init = self.initial["T"]
        if isinstance(T_init, dict):                        # {'inner': K, 'outer': K} → 정상 전도 분포 (고정 k)
            self.T0 = self.conduction_profile(float(T_init["inner"]), float(T_init["outer"]))
        else:
            self.T0 = np.broadcast_to(np.asarray(T_init, dtype=float), (self.n_axial, self.n_nodes)).copy()
        if not self.inner_links and not self.inner_reason:
            raise ValueError(f"{where}: inner surface has no link — give inner_adiabatic_reason to make it adiabatic")
        if not self.outer_links and not self.outer_reason:
            raise ValueError(f"{where}: outer surface has no link — give outer_adiabatic_reason to make it adiabatic")
        self._ready = True

    def conduction_profile(self, T_in, T_out):
        """양 표면 온도 T_in, T_out 사이 정상 전도 노드 온도 (층별 k는 두 온도 평균에서 평가)."""
        T_m = np.full((self.n_axial, self.n_nodes), 0.5 * (T_in + T_out))
        k = self._k(T_m) if self.properties is not None else np.ones_like(T_m)
        R = [self._half_resistance(k[:, 0], 0, 0)]
        for j in range(self.n_nodes - 1):
            R.append(R[-1] + self._half_resistance(k[:, j], j, 1) + self._half_resistance(k[:, j + 1], j + 1, 0))
        R_tot = R[-1] + self._half_resistance(k[:, -1], self.n_nodes - 1, 1)
        frac = np.stack(R, axis=1) / R_tot[:, None]
        return T_in + (T_out - T_in) * frac

    def _require(self):
        if not self._ready or self.properties is None:
            raise ModelInputMissing(f"HeatStructure '{self.name}': config (geometry, layers) and solid properties "
                                    "are required")

    @property
    def T_key(self):
        return self.key("T")

    # -------------------------------------------------------------- 등록
    def register(self, registry):
        self._require()
        registry.register(self.T_key, kind="differential", unit="K", shape=(self.n_axial, self.n_nodes),
                          initial=self.T0, scale=1000.0)

    # -------------------------------------------------------------- 물성
    def _k(self, T):
        """노드 온도 (n_axial, n_nodes) → k."""
        k = np.empty_like(T)
        for j, m in enumerate(self.materials):
            k[:, j] = np.asarray(self.properties.conductivity(m, T[:, j]), dtype=float)
        return k

    def heat_capacity(self, T):
        T = np.asarray(T, dtype=float).reshape(self.n_axial, self.n_nodes)
        C = np.empty_like(T)
        for j, m in enumerate(self.materials):
            C[:, j] = self.properties.density(m) * np.asarray(self.properties.cp(m, T[:, j]), dtype=float) * self.V[:, j]
        return C

    def _half_resistance(self, k, j, side):
        """노드 j 중심 → 그 노드의 안쪽(side=0) 또는 바깥쪽(side=1) 면 [K/W] (축셀별)."""
        if self.geometry == "cylinder":
            r_c = self.r_nodes[j]
            r_f = self.r_faces[j + side]
            return np.abs(np.log(r_f / r_c)) / (2 * math.pi * k * self.dz)
        dx = 0.5 * (self.x_faces[j + 1] - self.x_faces[j])
        return dx / (k * self.area_inner)

    def surface_temperature(self, y, context, side):
        T = np.asarray(context.get(y, self.T_key), dtype=float).reshape(self.n_axial, self.n_nodes)
        return T[:, 0] if side == "inner" else T[:, -1]

    def surface_conductance(self, y, context, side):
        """노드 중심 → 표면 반 셀 컨덕턴스 [W/K] (n_axial,)."""
        T = np.asarray(context.get(y, self.T_key), dtype=float).reshape(self.n_axial, self.n_nodes)
        k = self._k(T)
        j = 0 if side == "inner" else self.n_nodes - 1
        return 1.0 / self._half_resistance(k[:, j], j, 0 if side == "inner" else 1)

    def conduction_net(self, T):
        T = T.reshape(self.n_axial, self.n_nodes)
        net = np.zeros_like(T)
        k = self._k(T)
        for j in range(self.n_nodes - 1):
            R = self._half_resistance(k[:, j], j, 1) + self._half_resistance(k[:, j + 1], j + 1, 0)
            q = (T[:, j] - T[:, j + 1]) / R
            net[:, j] -= q
            net[:, j + 1] += q
        if self.axial_conduction and self.n_axial > 1:
            A = self.A_axial
            for j in range(self.n_nodes):
                G = 1.0 / (self.dz[:-1] / (2 * k[:-1, j] * A[j]) + self.dz[1:] / (2 * k[1:, j] * A[j]))
                q = G * (T[:-1, j] - T[1:, j])
                net[:-1, j] -= q
                net[1:, j] += q
        return net

    def link_heat(self, context):
        q = np.zeros((self.n_axial, self.n_nodes))
        rates = getattr(context, "heat_rates", None) or {}
        for links, j in ((self.inner_links, 0), (self.outer_links, self.n_nodes - 1)):
            for link, side in links:
                key = f"{link}.{side}"
                if key not in rates:
                    raise ModelInputMissing(f"HeatStructure '{self.name}': heat rate {key!r} is missing from the context")
                r = np.asarray(rates[key], dtype=float)
                if r.shape != (self.n_axial,):
                    raise ValueError(f"HeatStructure '{self.name}': link {key} must give shape ({self.n_axial},)")
                q[:, j] += r
        return q

    # -------------------------------------------------------------- residual
    def residual(self, t, y, ydot, context):
        self._require()
        T = np.asarray(context.get(y, self.T_key), dtype=float).reshape(self.n_axial, self.n_nodes)
        Td = np.asarray(context.get(ydot, self.T_key), dtype=float).reshape(self.n_axial, self.n_nodes)
        r = self.heat_capacity(T) * Td - self.conduction_net(T) - self.link_heat(context)
        return r.ravel()

    def residual_ids(self):
        if not self._ready:
            return None
        return tuple(self.key(f"energy[{i},{j}]") for i in range(self.n_axial) for j in range(self.n_nodes))

    def residual_scales(self):
        if not self._ready:
            return None
        return np.full(self.n_axial * self.n_nodes, 1.0e3)

    # -------------------------------------------------------------- 보존·출력
    def stored_energy_function(self):
        return self.heat_capacity

    def temperatures(self, y, context):
        return np.asarray(context.get(y, self.T_key), dtype=float).ravel()

    def outputs(self, t, y, context):
        T = np.asarray(context.get(y, self.T_key), dtype=float).reshape(self.n_axial, self.n_nodes)
        out = {self.key("T_inner"): T[:, 0].copy(), self.key("T_outer"): T[:, -1].copy(),
               self.key("T_max"): float(T.max())}
        rates = getattr(context, "heat_rates", None) or {}
        for link, side in self.inner_links + self.outer_links:
            key = f"{link}.{side}"
            if key in rates:
                out[self.key(f"Q_from_{link}")] = float(np.sum(rates[key]))
        return out

    def describe(self):
        return {"geometry": self.geometry, "materials": list(self.materials), "n_axial": self.n_axial,
                "n_nodes": self.n_nodes, "inner_links": [l for l, _ in self.inner_links],
                "outer_links": [l for l, _ in self.outer_links], "inner_adiabatic_reason": self.inner_reason,
                "outer_adiabatic_reason": self.outer_reason, "source": self.source}


# =====================================================================
# 표면 링크 전달함수
# =====================================================================
class FluidSurfaceLink:
    """열구조체 표면 ↔ 유체 (side a = 구조체, side b = 유체).

    fluid_T(t, y, context) → (n_f,) 유체 셀 온도, z_fluid (n_f+1,) 고도 (평판이면 None → 유체 셀 하나 평균),
    h: 상수 W/(m²K) 또는 함수 (구조체 표면 온도, 유체 온도, t, y, context) → (n_s,).
    Q_i = (T_node − T_f) / (1/G_half + 1/(h A)),  유체 셀 j 수열 = Σ_i W_ij Q_i (보존).
    """

    def __init__(self, name, structure, side, *, fluid_T, h, z_fluid=None, n_fluid=1):
        self.name, self.s, self.side = name, structure, side
        self.fluid_T = fluid_T
        self.h = h
        if z_fluid is None:
            self.W = np.ones((structure.n_axial, n_fluid)) / n_fluid
        else:
            self.W = axial_overlap_matrix(structure.z_faces, z_fluid)
            if not np.allclose(self.W.sum(axis=1), 1.0, atol=1e-9):
                raise ValueError(f"{name}: structure cells must lie within the fluid elevation range")
        self.area = structure.area_inner if side == "inner" else structure.area_outer

    def link(self):
        return ThermalLink(self.name, self.transfer)

    def transfer(self, t, y, context):
        T_s = self.s.surface_temperature(y, context, self.side)
        T_f = self.W @ np.atleast_1d(np.asarray(self.fluid_T(t, y, context), dtype=float))
        h = self.h(T_s, T_f, t, y, context) if callable(self.h) else float(self.h)
        G_h = np.asarray(h, dtype=float) * self.area
        G_half = self.s.surface_conductance(y, context, self.side)
        Q = (T_s - T_f) * G_h * G_half / (G_h + G_half)          # 구조체 → 유체 양수
        return -Q, self.W.T @ Q


class RadiationToBoundaryLink:
    """구조체 표면 → 고정 온도 경계 복사(+선형 대류) (side a = 구조체, side b = 경계 합계 1개).

    Q = (T_node − T_b) / (1/G_half + 1/G_ext),  G_ext = ε σ A (T_s² + T_b²)(T_s + T_b) + h_conv A, 표면온도 T_s는
    고정점 두 번으로 구한다 (반 셀 저항이 작으면 T_s ≈ T_node).
    """

    def __init__(self, name, structure, side, *, T_boundary, emissivity, h_conv=0.0):
        """T_boundary: 상수 또는 (t, y, context) → K (RCCS-0 경계 온도 또는 RCCS-1 패널 온도)."""
        self.name, self.s, self.side = name, structure, side
        self.T_b = T_boundary
        self.eps = float(emissivity)
        self.h_conv = float(h_conv)
        self.area = structure.area_inner if side == "inner" else structure.area_outer

    def link(self):
        return ThermalLink(self.name, self.transfer)

    def transfer(self, t, y, context):
        T_n = self.s.surface_temperature(y, context, self.side)
        G_half = self.s.surface_conductance(y, context, self.side)
        Tb = float(self.T_b(t, y, context)) if callable(self.T_b) else float(self.T_b)
        T_s = T_n
        for _ in range(2):
            G_ext = self.eps * STEFAN_BOLTZMANN * self.area * (T_s ** 2 + Tb ** 2) * (T_s + Tb) + self.h_conv * self.area
            Q = (T_n - Tb) * G_half * G_ext / (G_half + G_ext)
            T_s = T_n - Q / G_half
        return -Q, np.array([Q.sum()])
