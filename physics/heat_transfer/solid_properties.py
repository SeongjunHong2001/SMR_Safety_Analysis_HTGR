"""노심·구조 고체 재료 물성.

``R1SolidProperties``는 OECD/NEA MHTGR-350 벤치마크(R1) 물성을 ``data/properties/r1_benchmark_properties.yaml``에서 읽는다.

열전도도 (mode)
    "ex2b_fixed"          R1 Table AIV.1 고정값 (Ex. 2a·2b): 컴팩트 20, 균질 연료블록 37, H-451 66, 2020 35, Alloy 800H 17.8,
                          세라믹 0.91, 단열재 0.175, RPV 40 W/(m·K)
    "temperature_fluence" 온도·조사량 의존 (Ex. 2c 방식): H-451 Table AIV.2 (조사량 선형 보간, T 300–1800 K 제한),
                          2020 Table AIV.5 (구간별 다항·지수), 세라믹·단열재 AIV.10·11 다항식, 금속은 상수.
                          H-451 고온 상한은 경험식 유효범위 1800 K로 제한한다 (저온 300 K 하한은 기존 정의 유지).
                          조사량은 재료별 스칼라 fluence_n_m2 (R1 블록별 맵은 참가자 한정이라 영역 대표값으로 받는다)로 준다.
                          컴팩트·균질 연료블록 k는 AMEC 행렬(B 계수)이 필요해 고정값을 유지한다 [가정, 문서화].
비열 (R1 Table AIV.3): 흑연 cp = 4184 (c0 + c1 T + c2/T + c3/T² + c4/T³ + c5/T⁴), T 300–2000 K 제한.
    Alloy 800H 515, SA533B 580, 세라믹 1100, 단열재 1130 J/(kg·K).
연료 컴팩트 유효 밀도·비열 (fuel_compact_effective 절): TRISO 층(Table I.4)·기지 흑연(AIV.7)의 질량·에너지 가중.
    커널 UO2 Fink 식, SiC Snead 식, PyC·버퍼·기지는 H-451 cp. 이전 판의 [가정](H-451 값 대용)을 대체한다.
밀도: H-451 1850 (PCEA AG), 2020 1780, Alloy 800H 7800, SA533B 7500, 세라믹 1310, 단열재 128 kg/m³.
    균질 연료블록 노드(단위격자 흑연 웹)는 H-451 밀도·비열 (노드 체적이 흑연만이므로 [계산]).
방사율: 고체 공통 0.85 (R1 Table AIV.1).
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import yaml

DEFAULT_FILE = Path(__file__).resolve().parents[2] / "data" / "properties" / "r1_benchmark_properties.yaml"
MATERIALS = ("fuel_compact", "fuel_block", "graphite_H451", "graphite_2020", "alloy_800H", "pressure_vessel",
             "ceramic_tile", "thermal_insulation")
GRAPHITE_LIKE = ("fuel_compact", "fuel_block", "graphite_H451", "graphite_2020")
MODES = ("ex2b_fixed", "temperature_fluence")


class R1SolidProperties:
    """R1 고체 물성. ``conductivity(material, T)``, ``cp(material, T)``, ``density(material)``, ``emissivity(material)``."""

    def __init__(self, path=None, *, mode="ex2b_fixed", fluence=None):
        if mode not in MODES:
            raise ValueError(f"solid property mode must be one of {MODES}")
        self.mode = mode
        path = Path(path) if path is not None else DEFAULT_FILE
        with path.open(encoding="utf-8") as f:
            data = yaml.safe_load(f)
        fixed = data["fixed_properties_ex2ab"]
        self._k = {m: float(fixed["conductivity_W_mK"][m]) for m in MATERIALS}
        self._fixed_k = {key: float(v) for key, v in fixed["conductivity_W_mK"].items()}   # air, coolant 포함
        self._emissivity = float(fixed["emissivity"])
        h451 = data["graphite_H451"]
        self._cp_mult = float(h451["cp"]["multiplier"])
        self._cp_c = np.asarray(h451["cp"]["c"], dtype=float)
        self._rho = {"graphite_H451": float(h451["density_kg_m3"]),
                     "graphite_2020": float(data["graphite_2020"]["density_kg_m3"]),
                     "alloy_800H": float(data["alloy_800H"]["density_kg_m3"]),
                     "ceramic_tile": float(data["ceramic_tile"]["density_kg_m3"]),
                     "thermal_insulation": float(data["thermal_insulation"]["density_kg_m3"])}
        self._rho["fuel_block"] = self._rho["graphite_H451"]       # 단위격자 흑연 웹 [계산]
        self._cp_const = {"alloy_800H": float(data["alloy_800H"]["cp_J_kgK"]),
                          "ceramic_tile": float(data["ceramic_tile"]["cp_J_kgK"]),
                          "thermal_insulation": float(data["thermal_insulation"]["cp_J_kgK"])}
        rpv = data["pressure_vessel_SA533B"]                       # RPV (R1 Table AIV.12)
        self._rho["pressure_vessel"] = float(rpv["density_kg_m3"])
        self._cp_const["pressure_vessel"] = float(rpv["cp_J_kgK"])
        self._poly_k = {"ceramic_tile": np.asarray(data["ceramic_tile"]["conductivity_poly"], dtype=float),
                        "thermal_insulation": np.asarray(data["thermal_insulation"]["conductivity_poly"], dtype=float)}
        self._compact = data.get("fuel_compact_effective")
        if self._compact is None:
            raise ValueError(f"{path}: missing fuel_compact_effective (R1 Table I.4 / AIV-2·3)")
        self._setup_compact()
        self._h451_k = h451["conductivity"]
        self._g2020_k = data["graphite_2020"]["conductivity"]
        self.fluence = dict(fluence or {})
        if mode == "temperature_fluence":
            for mat in ("graphite_H451", "graphite_2020"):
                if self.fluence.get(mat) is None:
                    raise ValueError(f"temperature_fluence mode needs fluence['{mat}'] [n/m²] (R1 블록별 맵 대신 "
                                     "영역 대표값; 출처를 함께 기록)")
                if float(self.fluence[mat]) < 0:
                    raise ValueError("fluence must be ≥ 0")

    # -------------------------------------------------------------- 컴팩트 유효 물성
    def _setup_compact(self):
        c = self._compact
        r = c["layer_outer_radius_cm"]
        names = ("kernel", "buffer", "ipyc", "sic", "opyc")
        radii = np.array([float(r[n]) for n in names])
        shells = np.diff(np.concatenate(([0.0], radii)) ** 3) / radii[-1] ** 3          # 층 체적 비율
        self._layer_f = dict(zip(names, shells))
        self._layer_rho = {n: float(c["layer_density_kg_m3"][n]) for n in names}
        self._alpha = float(c["packing_fraction"])
        self._rho_m = float(c["matrix_density_kg_m3"])
        rho_p = sum(self._layer_f[n] * self._layer_rho[n] for n in names)
        self._rho["fuel_compact"] = self._alpha * rho_p + (1.0 - self._alpha) * self._rho_m
        self._sic_cp = np.asarray(c["sic_cp"], dtype=float)
        self._fink = c["uo2_cp_fink"]

    def _uo2_cp(self, T):
        f = self._fink
        T = np.asarray(T, dtype=float)
        th, Ea = float(f["theta_K"]), float(f["Ea_K"])
        C2 = float(f["C2"]) * (1.0 + 0.011 * float(f.get("burnup_atom_percent", 0.0)))
        x = th / T
        return (float(f["C1"]) * th ** 2 * np.exp(x) / (T ** 2 * (np.exp(x) - 1.0) ** 2) + 2.0 * C2 * T
                + float(f["C3"]) * Ea * np.exp(-Ea / T) / T ** 2)

    def _sic(self, T):
        c = self._sic_cp
        return c[0] + c[1] * T + c[2] * T * T + c[3] / (T * T)

    def _graphite_cp(self, T):
        Tc = np.clip(np.asarray(T, dtype=float), 300.0, 2000.0)
        c = self._cp_c
        return self._cp_mult * (c[0] + c[1] * Tc + c[2] / Tc + c[3] / Tc ** 2 + c[4] / Tc ** 3 + c[5] / Tc ** 4)

    def _compact_cp(self, T):
        T = np.clip(np.asarray(T, dtype=float), 298.15, 3000.0)
        layer_cp = {"kernel": self._uo2_cp(T), "sic": self._sic(T)}
        g = self._graphite_cp(T)
        num = (1.0 - self._alpha) * self._rho_m * g
        for n, f in self._layer_f.items():
            num = num + self._alpha * f * self._layer_rho[n] * layer_cp.get(n, g)
        return num / self._rho["fuel_compact"]

    # -------------------------------------------------------------- 열전도도
    @staticmethod
    def _check(material):
        if material not in MATERIALS:
            raise ValueError(f"unknown solid material {material!r}; known: {MATERIALS}")

    def _h451(self, T):
        tab = self._h451_k
        lo, hi = tab["temperature_clamp_K"]
        hi = min(hi, tab["empirical_range_K"][1])
        Tc = np.clip(np.asarray(T, dtype=float), lo, hi)
        phi = min(float(self.fluence["graphite_H451"]) / float(tab["fluence_unit_n_m2"]), float(tab["fluence_clamp"]))
        pts = [float(r["fluence"]) for r in tab["table"]]
        polys = [np.asarray(r["a"], dtype=float) for r in tab["table"]]
        vals = np.array([a[0] + a[1] * Tc + a[2] * Tc ** 2 + a[3] * Tc ** 3 for a in polys])
        return np.array([np.interp(phi, pts, vals[:, i]) for i in range(vals.shape[1])]) if vals.ndim > 1 \
            else float(np.interp(phi, pts, vals))

    def _g2020(self, T):
        tab = self._g2020_k
        Tc = np.clip(np.asarray(T, dtype=float), *tab["temperature_clamp_K"])
        phi = min(float(self.fluence["graphite_2020"]) / float(tab["fluence_unit_n_m2"]), float(tab["fluence_clamp"]))

        def k_at(row, T1):
            out = np.empty_like(T1)
            for seg in row["segments"]:
                lo, hi = seg["T_K"]
                mask = (T1 >= lo) & (T1 <= hi)
                if "poly" in seg:
                    a = seg["poly"]
                    out[mask] = a[0] + a[1] * T1[mask] + a[2] * T1[mask] ** 2 + a[3] * T1[mask] ** 3
                else:
                    A, B = seg["exp"]
                    out[mask] = A * np.exp(B * T1[mask])
            return out
        T1 = np.atleast_1d(Tc)
        pts = [float(r["fluence"]) for r in tab["table"]]
        vals = np.array([k_at(r, T1) for r in tab["table"]])
        k = np.array([np.interp(phi, pts, vals[:, i]) for i in range(T1.size)])
        return k.reshape(np.shape(Tc))[()]

    def conductivity(self, material, T=None):
        """k [W/(m·K)]. 고정 모드는 T를 쓰지 않는다 (T를 주면 같은 모양 배열)."""
        self._check(material)
        if self.mode == "temperature_fluence" and T is not None:
            if material == "graphite_H451":
                return self._h451(T)
            if material == "graphite_2020":
                return self._g2020(T)
            if material in self._poly_k:
                a = self._poly_k[material]
                Tc = np.asarray(T, dtype=float)
                return (a[0] + a[1] * Tc + a[2] * Tc ** 2 + a[3] * Tc ** 3)[()]
        value = self._k[material]
        return value if T is None else np.full(np.shape(T), value)[()]

    def cp(self, material, T):
        self._check(material)
        T = np.asarray(T, dtype=float)
        if material in self._cp_const:
            return np.full(T.shape, self._cp_const[material])[()]
        if material == "fuel_compact":
            return self._compact_cp(T)[()]
        return self._graphite_cp(T)[()]

    def fixed_conductivity(self, key):
        """R1 Table AIV.1 고정 열전도도 표의 임의 항목 (예: 'air' 0.068, 'coolant' 0.41) [W/(m·K)]."""
        if key not in self._fixed_k:
            raise ValueError(f"no fixed conductivity {key!r} in R1 Table AIV.1; known: {sorted(self._fixed_k)}")
        return self._fixed_k[key]

    def density(self, material):
        self._check(material)
        return self._rho[material]

    def emissivity(self, material):
        self._check(material)
        return self._emissivity

    def describe(self):
        return {"mode": self.mode, "fluence_n_m2": dict(self.fluence),
                "fuel_compact_density_kg_m3": self._rho["fuel_compact"],
                "fuel_compact_cp_1000K_J_kgK": float(self._compact_cp(1000.0)),
                "note": "컴팩트·균질 연료블록 k는 고정값 (AMEC 행렬 미구현)"}
