"""노심 출력 provider.

``CorePower``(상태 없는 provider)와 ``StatefulCorePower``(점동특성·붕괴열 상태 소유) 계약과 구현 두 가지.

출력 분포 (``PowerShape``)
    P_i(t) = P_total(t) · f_channel[유로] · f_axial[셀] → 고체 격자의 컴팩트(연료) 노드에만 W로 넣는다.
    operation.yaml ``reactor.power_distribution``: axial_fraction (17셀, 합 1), channel_fraction (합 1) 또는
    hot_channel_peaking_factor F (고온 유로 분율 = F · 고온 기둥 수 / 전체 기둥 수, 평균 유로 = 나머지).
    둘 다 주면 일치해야 한다. type: uniform이면 builder가 [가정]으로 기록한다.
    핵분열·붕괴열 모두 같은 공간 분포를 쓴다 [가정: 점동특성 — 분포 고정, 붕괴열은 정상 출력 분포를 따름 (R1 §I.8.8과 같음)].

모드 (mode_core_power)
    "specified_total"     ``SpecifiedCorePower``. P_total(t) 지정 이력(붕괴열 포함, 상태 없음). S0–S3 기본.
    "fission_plus_decay"  ``FissionDecayCorePower``. P_total = P_fission + P_decay를 따로 계산한다 (이중 계산 없음):
        fission  "point_kinetics": n, ĉ_i 상태와 ρ = ρ_ext(t) + ρ_scram(t) + ρ_fb(T)
                 "specified":      n(t) = 지정 신호 (예: 스크램 시 1 → 0), 상태 없음
        decay    "groups":          d̂_k 상태 (핵분열 출력 n이 구동, PSID Table 4.2-15 맞춤 군 또는 입력 군)
                 "external_history": P_decay(t) = P_total,0 · f_d(t) 지정 표. 정상 핵분열 = P_total,0 (1 − f_d(0))
        정상 분할  P_total,0 = P_f0 (1 + Σ E_k d̂_k(0)) (groups) — 운전 이력으로 d̂_k(0)을 정한다.
정상 임계 초기화
    정상 계(steady=True)에서는 n = 1, ĉ = 1, d̂ = 이력 계수로 고정하고, 정상해의 대표온도를 반응도 기준온도로 넘긴다
    (``critical_reference``). 과도 계는 이 기준온도로 ρ_fb(T0) = 0, ρ_ext(0) = 0을 요구한다 — 정상해가 임계.
    기준온도를 따로 주면(config reference_temperatures_K) ρ_fb(T0)만큼을 임계 보상 반응도로 기록하고 빼 준다.
대표온도 [가정: 1차 섭동 가중 대신 출력 가중]
    fuel       연료 컴팩트 노드의 출력 가중 평균
    moderator  가열 셀 연료블록 흑연 노드의 출력 가중 평균
    reflector  활성노심 높이의 내측·외측 반사체 링 노드 체적 가중 평균
"""
from __future__ import annotations

import math
from typing import Protocol

import numpy as np

from models._inputs import ModelInputMissing
from physics import neutronics as nk

MODES = ("specified_total", "fission_plus_decay")
FISSION_SOURCES = ("point_kinetics", "specified")
DECAY_SOURCES = ("groups", "external_history")


class CorePower(Protocol):
    def evaluate(self, t, y, context):
        """Return a finite 1-D W array on the solid grid for this trial."""
        ...


class StatefulCorePower(CorePower, Protocol):
    """Optional point-kinetics state owner, with its own residual ledger."""

    def register(self, registry): ...
    def residual(self, t, y, ydot, context): ...
    def residual_ids(self): ...
    def residual_scales(self): ...


# =====================================================================
# 출력 분포
# =====================================================================
class PowerShape:
    """고체 격자 위 출력 분포 (합 1)."""

    def __init__(self, solid, distribution, *, column_counts=None):
        if distribution is None:
            raise ModelInputMissing("config/operation.yaml: missing reactor.power_distribution")
        self.type = distribution.get("type")
        axial = distribution.get("axial_fraction")
        if axial is None:
            raise ModelInputMissing("config/operation.yaml: missing reactor.power_distribution.axial_fraction")
        axial = np.asarray(axial, dtype=float)
        if (axial.shape != (solid.n,) or not np.all(np.isfinite(axial)) or np.any(axial < 0)
                or not np.isclose(axial.sum(), 1.0, atol=1e-9, rtol=0)):
            raise ValueError("power_distribution.axial_fraction must be nonnegative, sum to 1 and match the axial grid")
        channel = distribution.get("channel_fraction")
        F = distribution.get("hot_channel_peaking_factor")
        heated = {col.label for col in solid.columns}
        if F is not None:
            F = float(F)
            if not 0.5 <= F <= 3.0:
                raise ValueError(f"hot_channel_peaking_factor {F} outside the checked range [0.5, 3.0]")
            counts = column_counts or {}
            if "hot" in heated and counts:
                n_total = sum(counts.values())
                hot = F * counts["hot"] / n_total
                derived = {"average": 1.0 - hot, "hot": hot}
                if channel is None:
                    channel = dict(derived, bypass=0.0)
                elif not np.isclose(float(channel.get("hot", 0.0)), hot, rtol=1e-6, atol=1e-9):
                    raise ValueError(f"channel_fraction.hot {channel.get('hot')} disagrees with "
                                     f"hot_channel_peaking_factor {F} × {counts['hot']}/{n_total} = {hot:.8f}")
        if channel is None:
            raise ModelInputMissing("config/operation.yaml: give reactor.power_distribution.channel_fraction "
                                    "or hot_channel_peaking_factor")
        channel = dict(channel)
        fractions = np.asarray(list(channel.values()), dtype=float)
        if (not np.all(np.isfinite(fractions)) or np.any(fractions < 0)
                or not np.isclose(fractions.sum(), 1.0, atol=1e-6, rtol=0)):
            raise ValueError("power_distribution.channel_fraction must be finite, nonnegative and sum to 1")
        for label, frac in channel.items():
            if frac > 0 and label not in heated:
                raise ValueError(f"power fraction {frac} given to channel {label!r} that has no fuel in the solid model")
        self.channel_fraction = channel
        self.axial_fraction = axial
        self.peaking_factor = F
        self.weights = np.zeros(solid.grid_size)
        for col in solid.columns:
            if np.any(axial[~col.fuel] > 0):
                raise ValueError("axial power fraction on a non-fuel cell is not supported")
            self.weights[solid.slices[(col.label, "fuel")]] = channel.get(col.label, 0.0) * axial[col.fuel]
        if not np.isclose(self.weights.sum(), 1.0, atol=1e-6):
            raise ValueError("power fractions of the modeled heated channels must sum to 1")
        self.solid = solid

    @property
    def uniform(self):
        return self.type == "uniform"


# =====================================================================
# 지정 총출력
# =====================================================================
class SpecifiedCorePower:
    """지정 총열출력을 고체 격자의 컴팩트에 배분한다. DAE 상태는 등록하지 않는다."""

    def __init__(self, solid, distribution, total_power, *, mode="specified_total", column_counts=None,
                 shutdown_history=None):
        if mode not in MODES:
            raise ValueError(f"mode_core_power must be one of {MODES}")
        if mode != "specified_total":
            raise ModelInputMissing(f"mode_core_power {mode!r} is provided by FissionDecayCorePower "
                                    "(kinetics/decay inputs, D7); SpecifiedCorePower is specified_total only")
        self.mode = mode
        self.solid = solid
        if shutdown_history is not None and callable(total_power):
            raise ValueError("shutdown power history needs a constant initial power")
        self.total_power = total_power
        self.shutdown_history = shutdown_history
        self.shutdown_at = None
        self.power_shape = PowerShape(solid, distribution, column_counts=column_counts)
        self.shape = self.power_shape.weights

    def start_shutdown(self, t):
        if self.shutdown_history is None:
            raise ValueError("core.power.shutdown needs a shutdown power history")
        if self.shutdown_at is None:
            self.shutdown_at = float(t)
        return tuple(self.shutdown_at + knot for knot in self.shutdown_history.breakpoints if knot > 0)

    def total(self, t, y=None, context=None):
        if self.shutdown_at is not None and t >= self.shutdown_at:
            value = float(self.total_power) * self.shutdown_history(t - self.shutdown_at)
        else:
            value = float(self.total_power(t) if callable(self.total_power) else self.total_power)
        if not np.isfinite(value) or value < 0:
            raise ValueError("total core power must be finite and nonnegative")
        return value

    def evaluate(self, t, y, context):
        return self.total(t) * self.shape

    def breakpoints(self):
        return tuple(getattr(self.total_power, "breakpoints", ()))

    def outputs(self, t, y, context):
        return {"core.power.P_total": self.total(t)}


# =====================================================================
# 핵분열 + 붕괴열
# =====================================================================
class FissionDecayCorePower:
    """P_total = P_fission + P_decay (``StatefulCorePower``).

    kinetics   physics.neutronics.DelayedNeutronData (fission = point_kinetics일 때)
    feedback   physics.neutronics.TemperatureFeedback (fission = point_kinetics일 때)
    decay      physics.neutronics.DecayHeatGroups (decay = groups) 또는 신호 t → f_d(t) (external_history)
    external_reactivity  신호 t → ρ [Δk/k] (ρ_ext(0) = 0이어야 정상 임계)
    fission_signal       신호 t → n(t) (fission = specified)
    scram      dict(worth_dk_k, insertion_time_s, shape) — 사건 'scram'으로 시작
    reference  대표온도 기준 {'fuel', 'moderator', 'reflector'} [K] (과도). None이면 steady=True여야 한다
    """

    def __init__(self, solid, distribution, *, P_total0, fission="point_kinetics", decay="groups", kinetics=None,
                 feedback=None, decay_groups=None, decay_fraction_signal=None, history=None,
                 external_reactivity=None, fission_signal=None, scram=None, steady=False, reference=None,
                 critical_offset=None, column_counts=None, name="core.power"):
        if fission not in FISSION_SOURCES:
            raise ValueError(f"fission source must be one of {FISSION_SOURCES}")
        if decay not in DECAY_SOURCES:
            raise ValueError(f"decay source must be one of {DECAY_SOURCES}")
        self.mode = "fission_plus_decay"
        self.name = name
        self.solid = solid
        self.power_shape = PowerShape(solid, distribution, column_counts=column_counts)
        self.shape = self.power_shape.weights
        self.fission, self.decay = fission, decay
        self.steady = bool(steady)
        self.P_total0 = float(P_total0)
        if not self.P_total0 > 0:
            raise ValueError("P_total0 must be > 0")
        if fission == "point_kinetics":
            if kinetics is None or feedback is None:
                raise ModelInputMissing("point_kinetics needs delayed-neutron data (β, groups, Λ) and temperature "
                                        "coefficients (config/operation.yaml reactor.kinetics)")
            if not self.steady and reference is None:
                raise ValueError("transient point kinetics needs the steady-state reference temperatures")
        else:
            if fission_signal is None:
                raise ModelInputMissing("fission source 'specified' needs a fission power signal n(t)")
        self.kinetics, self.feedback = kinetics, feedback
        self.external_reactivity = external_reactivity
        self.fission_signal = fission_signal
        self.reference = None if reference is None else {k: float(v) for k, v in reference.items()}
        self.critical_offset = 0.0 if critical_offset is None else float(critical_offset)
        self.scram = None if scram is None else dict(scram)
        self.scram_time = None
        if decay == "groups":
            if decay_groups is None:
                raise ModelInputMissing("decay source 'groups' needs decay heat groups (PSID Table 4.2-15 fit, D7)")
            self.groups = decay_groups
            self.d0 = self.groups.history_factors(history)
            self.P_f0 = self.P_total0 / (1.0 + float(self.groups.E @ self.d0))
        else:
            if decay_fraction_signal is None:
                raise ModelInputMissing("decay source 'external_history' needs a decay heat fraction signal f_d(t)")
            self.groups = None
            self.decay_signal = decay_fraction_signal
            f0 = float(decay_fraction_signal(0.0))
            if not 0.0 <= f0 < 0.2:
                raise ValueError(f"external decay fraction at t=0 ({f0}) must be in [0, 0.2)")
            self.P_f0 = self.P_total0 * (1.0 - f0)
            self.d0 = np.empty(0)
        if fission == "specified" and abs(float(fission_signal(0.0)) - 1.0) > 1e-9:
            raise ValueError("specified fission signal must be 1 at t = 0 (normalized to the steady fission power)")
        if fission == "point_kinetics" and external_reactivity is not None and abs(external_reactivity(0.0)) > 1e-12:
            raise ValueError("external reactivity must be 0 at t = 0 for a critical steady initialization")

    # -------------------------------------------------------------- 키·사건
    def key(self, var):
        return f"{self.name}.{var}"

    @property
    def has_kinetics(self):
        return self.fission == "point_kinetics"

    def event_actions(self):
        return {"scram": self.trigger_scram}

    def trigger_scram(self, t):
        if self.scram is None or self.scram.get("worth_dk_k") is None or self.scram.get("insertion_time_s") is None:
            raise ModelInputMissing("scram needs reactor.kinetics.scram.worth_dk_k and insertion_time_s "
                                    "(config/operation.yaml)")
        if self.fission != "point_kinetics":
            raise ValueError("scram event applies to point kinetics; with fission 'specified' put the scram in n(t)")
        if self.scram_time is None:
            self.scram_time = float(t)
        return (self.scram_time + float(self.scram["insertion_time_s"]),)

    def breakpoints(self):
        pts = []
        for sig in (self.external_reactivity, self.fission_signal, getattr(self, "decay_signal", None)):
            pts += list(getattr(sig, "breakpoints", ()) if sig is not None else ())
        return tuple(pts)

    # -------------------------------------------------------------- 등록
    def register(self, registry):
        if self.has_kinetics:
            G = self.kinetics.groups
            registry.register(self.key("n"), kind="differential", unit="-", initial=1.0, scale=1.0)
            registry.register(self.key("c_hat"), kind="differential", unit="-", shape=(G,), initial=1.0, scale=1.0)
        if self.groups is not None:
            registry.register(self.key("d_hat"), kind="differential", unit="-", shape=(self.groups.lam.size,),
                              initial=self.d0, scale=1.0)

    # -------------------------------------------------------------- 계산
    def representative_temperatures(self, y, context):
        solid = self.solid
        T = solid.temperatures(y, context)
        w_f = self.shape
        T_fuel = float(w_f @ T)
        num = den = 0.0
        refl_num = refl_den = 0.0
        for col in solid.columns:
            fs, bs = solid.slices[(col.label, "fuel")], solid.slices[(col.label, "block")]
            w = w_f[fs]
            num += float(w @ T[bs][col.fuel])
            den += float(w.sum())
        T_mod = num / den if den > 0 else T_fuel
        fuel_cells = solid.columns[0].fuel
        if getattr(solid, "rings", False):
            for ring in ("inner_reflector", "outer_reflector"):
                lo, hi = solid.ring_bounds[ring]
                vol = math.pi * (hi ** 2 - lo ** 2) * solid.dz[fuel_cells]
                refl_num += float(vol @ T[solid.slices[(ring,)]][fuel_cells])
                refl_den += float(vol.sum())
        T_refl = refl_num / refl_den if refl_den > 0 else T_mod
        return {"fuel": T_fuel, "moderator": T_mod, "reflector": T_refl}

    def critical_reference(self, y, context):
        """정상해 → 과도 반응도 기준온도 (정상 임계 초기화)."""
        return self.representative_temperatures(y, context)

    def reactivity(self, t, y, context):
        """(ρ_total, 구성 dict)."""
        parts = {"external": 0.0 if self.external_reactivity is None else float(self.external_reactivity(t)),
                 "scram": 0.0, "feedback": 0.0}
        if self.scram_time is not None:
            frac = float(nk.scram_insertion_fraction(t - self.scram_time, float(self.scram["insertion_time_s"]),
                                                     self.scram.get("shape", "linear")))
            parts["scram"] = -float(self.scram["worth_dk_k"]) * frac
        if self.reference is not None:
            Trep = self.representative_temperatures(y, context)
            comps = self.feedback.components(Trep, self.reference)
            parts.update({f"feedback.{k}": v for k, v in comps.items()})
            parts["feedback"] = sum(comps.values()) - self.critical_offset
        return sum(parts[k] for k in ("external", "scram", "feedback")), parts

    def n(self, t, y, context):
        if self.has_kinetics:
            return float(context.get(y, self.key("n")))
        return float(self.fission_signal(t))

    def split(self, t, y, context):
        """(P_fission, P_decay) [W]."""
        Pf = self.P_f0 * self.n(t, y, context)
        if self.groups is not None:
            d = np.asarray(context.get(y, self.key("d_hat")), dtype=float)
            Pd = self.P_f0 * float(self.groups.E @ d)
        else:
            Pd = self.P_total0 * float(self.decay_signal(t))
        return Pf, Pd

    def total(self, t, y, context):
        Pf, Pd = self.split(t, y, context)
        return Pf + Pd

    def evaluate(self, t, y, context):
        P = self.total(t, y, context)
        if not np.isfinite(P):
            raise FloatingPointError("core power is not finite")
        return P * self.shape

    # -------------------------------------------------------------- residual
    def residual(self, t, y, ydot, context):
        parts = []
        if self.has_kinetics:
            n = float(context.get(y, self.key("n")))
            c = np.asarray(context.get(y, self.key("c_hat")), dtype=float)
            if self.steady:
                parts += [n - 1.0, *(c - 1.0)]
            else:
                # Λ ṅ − [(ρ − β) n + β Σ a_i ĉ_i] = 0 (반응도 단위),  ĉ̇_i/λ_i − (n − ĉ_i) = 0 (무차원)
                rho, _ = self.reactivity(t, y, context)
                kin = self.kinetics
                n_dot = float(context.get(ydot, self.key("n")))
                c_dot = np.asarray(context.get(ydot, self.key("c_hat")), dtype=float)
                parts.append(kin.generation_time_s * n_dot - ((rho - kin.beta) * n + kin.beta * float(kin.a @ c)))
                parts += list(c_dot / kin.lam - (n - c))
        if self.groups is not None:
            d = np.asarray(context.get(y, self.key("d_hat")), dtype=float)
            if self.steady:
                parts += list(d - self.d0)
            else:
                d_dot = np.asarray(context.get(ydot, self.key("d_hat")), dtype=float)
                parts += list(d_dot / self.groups.lam - (self.n(t, y, context) - d))
        return np.asarray(parts, dtype=float)

    def residual_ids(self):
        ids = []
        if self.has_kinetics:
            ids += [self.key("kinetics.n")] + [self.key(f"kinetics.c_hat[{i}]") for i in range(self.kinetics.groups)]
        if self.groups is not None:
            ids += [self.key(f"decay.d_hat[{k}]") for k in range(self.groups.lam.size)]
        return tuple(ids)

    def residual_scales(self):
        # 반응도 식 1e-5 (0.1 pcm × n 수준 → 1 % β), 정규화 선행핵·붕괴열 군 1e-4 (상대)
        s = []
        if self.has_kinetics:
            s += [1.0e-5 if not self.steady else 1.0e-4] + [1.0e-4] * self.kinetics.groups
        if self.groups is not None:
            s += [1.0e-4] * self.groups.lam.size
        return np.asarray(s, dtype=float)

    def outputs(self, t, y, context):
        Pf, Pd = self.split(t, y, context)
        out = {"core.power.P_total": Pf + Pd, "core.power.P_fission": Pf, "core.power.P_decay": Pd,
               "core.power.n": self.n(t, y, context)}
        if self.has_kinetics:
            rho, parts = self.reactivity(t, y, context)
            out["core.power.rho_total"] = rho
            out.update({f"core.power.rho_{k.replace('.', '_')}": v for k, v in parts.items()})
            for k, v in self.representative_temperatures(y, context).items():
                out[f"core.power.T_rep_{k}"] = v
        return out

    def describe(self):
        d = {"mode": self.mode, "fission": self.fission, "decay": self.decay, "P_total0_W": self.P_total0,
             "P_fission0_W": self.P_f0, "steady": self.steady,
             "distribution_type": self.power_shape.type, "hot_channel_peaking_factor": self.power_shape.peaking_factor}
        if self.has_kinetics:
            d["kinetics"] = {"beta": self.kinetics.beta, "generation_time_s": self.kinetics.generation_time_s,
                             "groups": self.kinetics.groups, "source": self.kinetics.source}
            d["reference_temperatures_K"] = self.reference
            d["critical_offset_dk_k"] = self.critical_offset
        if self.groups is not None:
            d["decay_groups"] = self.groups.describe()
            d["decay_history_factors"] = list(map(float, self.d0))
        return d
