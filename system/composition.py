"""물 유입·혼합 기체: 전역 균일 조성 He–H2O–CO–H2 모델.

근사 (문서화): 1차계통 He 재고 전체를 조성 하나로 본다 (전역 균일, well-mixed). 루프 순환 시간(≈ 15 s, 재고
2,500 kg / 157 kg/s)이 물 유입·반응 시간 척도(분 이상)보다 짧다는 가정이다. 국부 조성 차이(유입 지점 근처의 고농도)는
계산하지 않는다. 그래서 각 체적의 질량식에 ∂ρ/∂w·ẇ 항이 들어가 조성 변화에 따른 밀도 변화를 국부 유량이 맞춘다.
엔탈피 h = c_p,mix(w) (T − T_ref)는 현열만이다. 조성이 바뀌면 같은 h에서 T가 조금 바뀐다 (희박 범위
Σw ≤ 0.1에서 수 K 수준 — 범위 검사 항목). 대체 EOS(실기체)는 쓰지 않는다.

상태 (PrimaryComposition, differential)   primary.w_H2O, primary.w_CO, primary.w_H2 (질량분율, He = 1 − Σ)
식    M_tot ẇ_k − (S_k − w_k Σ_j S_j) = 0      S_k: 성분 k 원천 [kg/s] (주입 ṁ·조성, 반응)
     방출(파단·릴리프)은 조성 w로 성분과 총질량을 같이 빼므로 ẇ에 나타나지 않는다 (성분 보존).
혼합 물성 (HeliumMixtureProperties, He 물성 provider를 감쌈)
     R_mix = Σ w_i R_i,  c_p,mix = Σ w_i c_p,i,  T = T_ref + h/c_p,mix,  ρ = p/(R_mix T)
     ∂ρ/∂p = 1/(R_mix T), ∂ρ/∂h = −ρ/(T c_p,mix), ∂ρ/∂w_k = ρ[−(R_k − R_He)/R_mix + (h/(c_p,mix² T))(c_p,k − c_p,He)]
     점성·열전도도는 He 값 [가정: 희박 혼합]. composition_rate = Σ_k ∂ρ/∂w_k ẇ_k (장치 질량식 항)
     현재 시도 상태의 조성은 SystemAssembly trial hook(bind)이 넣어 준다.
흑연–증기 반응 C + H2O → CO + H2 (GraphiteSteamReaction, 선택)
     r [mol/s] = A_eff k0 exp(−E_a/(R T_g)) p_H2O^n   (계수 입력, 출처 없으면 실행 전 MissingInput)
     T_g = 노심 감속재 대표온도 (출력 가중 블록 온도). 원천 S_H2O = −M_H2O r, S_CO = M_CO r, S_H2 = M_H2 r
     기체 질량 증가 M_C r 는 하부 플레넘 질량 원천(엔탈피 = 그 플레넘 He 엔탈피)으로 넣고, 그 엔탈피와 반응열
     ΔH_r r 는 노심 고체(연료 블록 노드, 출력 분포 가중)에서 뺀다 → 전체 에너지 보존.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import yaml

from interfaces.component import Component
from models._inputs import ModelInputMissing

SPECIES_FILE = Path(__file__).resolve().parents[1] / "data" / "properties" / "gas_species.yaml"
TRACKED = ("H2O", "CO", "H2")


class HeliumMixtureProperties:
    """He provider + 전역 조성. bind(y)로 현재 조성을 넣는다 (``HeliumProperties`` 계약 + 혼합 항)."""

    def __init__(self, helium, path=SPECIES_FILE, *, key_prefix="primary"):
        self.he = helium
        with Path(path).open(encoding="utf-8") as f:
            data = yaml.safe_load(f)
        Ru = float(data["universal_gas_constant_J_molK"])
        sp = data["species"]
        self.M = {k: float(sp[k]["molar_mass_kg_mol"]) for k in TRACKED}
        self.R_i = np.array([Ru / self.M[k] for k in TRACKED])
        cp = [sp[k].get("cp_J_kgK") for k in TRACKED]
        if any(v is None for v in cp):
            raise ModelInputMissing(f"{path}: species cp_J_kgK missing")
        self.cp_i = np.array(cp, dtype=float)
        self.M_C = float(data["carbon_molar_mass_kg_mol"])
        self.dH_reaction = float(data["reaction_C_H2O"]["enthalpy_J_mol"])
        self.dilute_limit = float(data["dilute_limit_mass_fraction"])
        self.keys = tuple(f"{key_prefix}.w_{k}" for k in TRACKED)
        self.w = np.zeros(len(TRACKED))
        self.w_dot = None
        self.T_ref = float(getattr(helium, "T_ref", 0.0))
        self.cp_const = float(helium.cp_const)          # 초기(순수 He) 값 — builder 초기 추정용
        self.R = float(helium.R)
        self.valid_T_K, self.valid_p_Pa = helium.valid_T_K, helium.valid_p_Pa
        self.source = f"{helium.source} + {path.name} (전역 균일 조성)"

    # 시도 상태 결합 -------------------------------------------------------
    def bind(self, t, y, context):
        self.w = np.array([float(context.get(y, k)) for k in self.keys])

    def _mix(self):
        w_he = 1.0 - self.w.sum()
        R = w_he * self.he.R + float(self.w @ self.R_i)
        cp = w_he * self.he.cp_const + float(self.w @ self.cp_i)
        return R, cp

    # HeliumProperties 계약 -----------------------------------------------
    def temperature(self, p, h):
        _, cp = self._mix()
        return self.T_ref + np.asarray(h, dtype=float) / cp + 0.0 * np.asarray(p, dtype=float)

    def enthalpy(self, p, T):
        _, cp = self._mix()
        return cp * (np.asarray(T, dtype=float) - self.T_ref) + 0.0 * np.asarray(p, dtype=float)

    def density(self, p, h):
        R, _ = self._mix()
        return np.asarray(p, dtype=float) / (R * self.temperature(p, h))

    def viscosity(self, p, T):
        return self.he.viscosity(p, T)

    def conductivity(self, p, T):
        return self.he.conductivity(p, T)

    def cp(self, p, T):
        _, cp = self._mix()
        return np.full(np.broadcast(np.asarray(p), np.asarray(T)).shape, cp)[()]

    def cv(self, p, T):
        R, cp = self._mix()
        return np.full(np.broadcast(np.asarray(p), np.asarray(T)).shape, cp - R)[()]

    def drho_dp(self, p, h):
        R, _ = self._mix()
        return 1.0 / (R * self.temperature(p, h))

    def drho_dh(self, p, h):
        _, cp = self._mix()
        T = self.temperature(p, h)
        return -self.density(p, h) / (T * cp)

    def drho_dw(self, p, h):
        """(n_tracked, …) ∂ρ/∂w_k (p, h 고정)."""
        R, cp = self._mix()
        T = self.temperature(p, h)
        rho = self.density(p, h)
        h = np.asarray(h, dtype=float)
        out = []
        for k in range(len(TRACKED)):
            dR = self.R_i[k] - self.he.R
            dcp = self.cp_i[k] - self.he.cp_const
            out.append(rho * (-dR / R + (h / (cp * cp * T)) * dcp))
        return out

    def composition_rate(self, p, h, ydot, context):
        """Σ_k ∂ρ/∂w_k ẇ_k [kg/(m³ s)] — 장치 질량식 항."""
        w_dot = np.array([float(context.get(ydot, k)) for k in self.keys])
        if not np.any(w_dot):
            return 0.0 * np.asarray(h, dtype=float)
        terms = self.drho_dw(p, h)
        return sum(terms[k] * w_dot[k] for k in range(len(TRACKED)))

    def species_enthalpy(self, species, T):
        """순수 성분의 현열 엔탈피 h = c_p,i (T − T_ref) [J/kg] (주입 유체)."""
        if species == "He":
            return self.he.cp_const * (float(T) - self.T_ref)
        return float(self.cp_i[TRACKED.index(species)]) * (float(T) - self.T_ref)

    def in_valid_range(self, p, T):
        return self.he.in_valid_range(p, T)


class PrimaryComposition(Component):
    """전역 조성 상태와 성분 보존식."""

    name = "primary"

    def __init__(self, props, *, inventory_fn, sources, steady=False, initial=None):
        """inventory_fn(t, y, context) → M_tot [kg], sources: 이름 → f(t, y, context) → (n_tracked,) kg/s.

        정상 계(steady)는 조성을 초기값(기본 순수 He)으로 고정한다 (원천이 0이면 성분식이 0 ≡ 0이 되어 특이).
        """
        self.props = props
        self.inventory_fn = inventory_fn
        self.sources = dict(sources)
        self.steady = bool(steady)
        self.w0 = np.zeros(len(TRACKED)) if initial is None else np.asarray(initial, dtype=float)

    def register(self, registry):
        for k, w0 in zip(self.props.keys, self.w0):
            registry.register(k, kind="differential", unit="-", initial=float(w0), scale=1.0e-3)

    def source_vector(self, t, y, context):
        S = np.zeros(len(TRACKED))
        for f in self.sources.values():
            S = S + np.asarray(f(t, y, context), dtype=float)
        return S

    def total_added_mass(self, t, y, context):
        """원천의 총질량률 Σ_k S_k (He 원천 없음)."""
        return float(self.source_vector(t, y, context).sum())

    def rates(self, t, y, context):
        """Composition rates implied by the species balance, also used by diagnostics."""
        w = np.array([float(context.get(y, key)) for key in self.props.keys])
        S = self.source_vector(t, y, context)
        return (S - w * S.sum()) / float(self.inventory_fn(t, y, context))

    def residual(self, t, y, ydot, context):
        w = np.array([float(context.get(y, k)) for k in self.props.keys])
        if self.steady:
            return w - self.w0
        wd = np.array([float(context.get(ydot, k)) for k in self.props.keys])
        S = self.source_vector(t, y, context)
        M = float(self.inventory_fn(t, y, context))
        return M * wd - (S - w * S.sum())

    def residual_ids(self):
        return tuple(f"{k}.species_balance" for k in self.props.keys)

    def residual_scales(self):
        return np.full(len(TRACKED), 1.0e-3)

    def outputs(self, t, y, context):
        out = {k: float(context.get(y, k)) for k in self.props.keys}
        out["primary.w_He"] = 1.0 - sum(out.values())
        return out


class GraphiteSteamReaction:
    """흑연–증기 반응 속도 (입력 계수). rate(t, y, context) → mol/s."""

    def __init__(self, props, power, *, k0, Ea_J_mol, order, area_m2):
        for label, v in (("k0_mol_m2_s_Pa_n", k0), ("activation_energy_J_mol", Ea_J_mol), ("pressure_order", order),
                         ("effective_area_m2", area_m2)):
            if v is None:
                raise ModelInputMissing(f"water_ingress.reaction.{label} (흑연–증기 반응 속도식 계수, 출처 필요)")
        self.props, self.power = props, power
        self.k0, self.Ea, self.n, self.A = float(k0), float(Ea_J_mol), float(order), float(area_m2)

    def rate(self, t, y, context):
        p_h2o, _ = self.partial_pressures(y, context)
        T_g = self.power.representative_temperatures(y, context)["moderator"]
        # p^n (n < 1)은 0에서 기울기가 무한 → 1 Pa 정규화 ((p + 1)^n − 1), p ≫ 1 Pa에서 차이 무시 [문서화]
        return self.A * self.k0 * np.exp(-self.Ea / (8.314462618 * T_g)) * ((p_h2o + 1.0) ** self.n - 1.0)

    def partial_pressures(self, y, context):
        """Global-mixture steam and hydrogen partial pressures [Pa]."""
        props = self.props
        w = np.maximum(np.asarray(props.w, dtype=float), 0.0)
        n_i = np.concatenate(([max(1.0 - w.sum(), 0.0) / 0.004002],
                              w / np.array([props.M[k] for k in TRACKED])))
        p = max(float(context.get(y, "p_sys")), 0.0)
        return p * n_i[1] / n_i.sum(), p * n_i[3] / n_i.sum()

    def species_source(self, t, y, context):
        r = self.rate(t, y, context)
        M = self.props.M
        return np.array([-M["H2O"] * r, M["CO"] * r, M["H2"] * r])

    def carbon_mass_rate(self, t, y, context):
        return self.props.M_C * self.rate(t, y, context)

    def heat_from_solid(self, t, y, context):
        """반응 흡열 [W] (고체에서 빠짐, 양수)."""
        return self.props.dH_reaction * self.rate(t, y, context)


class LangmuirHinshelwoodReaction(GraphiteSteamReaction):
    """H-451 kinetic mass-fraction rate, DOE-HTGR-88111 §4.3.2.1/Table 4.3-1.

    f_dot = K1*p_H2O/(1 + K2*p_H2**n + K3*p_H2O)*Fb*Fc [1/s],
    Kj = kj*exp(-Ea_j/(R*T)); molar rate = f_dot*M_graphite/M_C.
    Coefficients use Pa and J/mol, not the handbook's OXIDE percent/hour units.
    Fixed reacting mass and modifiers are short-time approximations; graphite
    depletion, transport limitation and the Grade-2114 BLH model are excluded.
    """

    REQUIRED = ("k1_per_s_Pa", "k2_per_Pa_n", "k3_per_Pa", "Ea1_J_mol", "Ea2_J_mol", "Ea3_J_mol",
                "hydrogen_order", "burnoff_factor", "catalyst_factor", "gas_constant_J_molK")

    def __init__(self, props, power, *, coefficients, graphite_mass_kg):
        self.props, self.power = props, power
        for key in self.REQUIRED:
            if coefficients.get(key) is None:
                raise ModelInputMissing(f"water_ingress.reaction.{key} (H-451 LH coefficient)")
        self.c = {key: float(coefficients[key]) for key in self.REQUIRED}
        self.graphite_mass_kg = float(graphite_mass_kg)
        if (not all(np.isfinite(v) and v > 0 for v in self.c.values())
                or not np.isfinite(self.graphite_mass_kg) or self.graphite_mass_kg <= 0
                or self.c["hydrogen_order"] > 1):
            raise ValueError("LH coefficients and reacting graphite mass must be finite and positive; 0 < n <= 1")

    def fractional_rate(self, T, p_h2o, p_h2):
        """Local carbon mass fraction consumed per second, independently evaluable."""
        if not np.isfinite(T) or T <= 0 or not all(np.isfinite(p) and p >= 0 for p in (p_h2o, p_h2)):
            raise ValueError("LH needs T > 0 K and finite nonnegative partial pressures")
        c = self.c
        RT = c["gas_constant_J_molK"] * T
        K1 = c["k1_per_s_Pa"] * np.exp(-c["Ea1_J_mol"] / RT)
        K2 = c["k2_per_Pa_n"] * np.exp(-c["Ea2_J_mol"] / RT)
        K3 = c["k3_per_Pa"] * np.exp(-c["Ea3_J_mol"] / RT)
        return K1 * p_h2o / (1.0 + K2 * p_h2 ** c["hydrogen_order"] + K3 * p_h2o) \
            * c["burnoff_factor"] * c["catalyst_factor"]

    def rate(self, t, y, context):
        T = self.power.representative_temperatures(y, context)["moderator"]
        return self.fractional_rate(T, *self.partial_pressures(y, context)) * self.graphite_mass_kg / self.props.M_C
