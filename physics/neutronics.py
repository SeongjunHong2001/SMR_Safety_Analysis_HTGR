"""점동특성·지발중성자·붕괴열·반응도 피드백 (Role 3 물리 함수).

입력·출력·단위 (docs/interface_spec.md §7과 같은 정의)

점동특성 (정규화 선행핵 ĉ_i = λ_i Λ C_i / β_i, 정상상태에서 ĉ_i = n)
    dn/dt   = [(ρ − β) n + β Σ_i a_i ĉ_i] / Λ          n: 핵분열 출력 / 정상 핵분열 출력 [-]
    dĉ_i/dt = λ_i (n − ĉ_i)                             a_i = β_i/β (상대 존재비, 합 1), λ_i [1/s]
    ρ [Δk/k], β [-], Λ 중성자 생성시간 [s]
붕괴열 (군 모델, 정규화 d̂_k: 무한 운전 정상상태에서 d̂_k = n)
    dd̂_k/dt = λ_k (n − d̂_k),   P_decay = P_f0 Σ_k E_k d̂_k,   E_k = a_k / (1 − Σ a)
    a_k, λ_k는 '정지 후 붕괴열 / 정지 전 총출력' 곡선 F(t) = Σ a_k exp(−λ_k t)의 계수다 (무한 운전 기준).
    P_total,0 = P_f0 (1 + Σ E_k d̂_k(0)). 유한 운전 이력은 d̂_k(0) = Σ_j f_j [e^{−λ_k s_j} − e^{−λ_k (s_j + τ_j)}]
    (j: 과거 일정 출력 구간, f_j 핵분열 출력 비, τ_j 길이, s_j 그 구간 끝에서 t = 0까지 시간).
반응도 피드백 (대표온도 x = 연료, 감속재(연료블록 흑연), 반사체)
    ρ_fb = Σ_x ∫_{T_x,ref}^{T_x} α_x(T) dT        α_x 상수 또는 온도표(구간 선형) [Δk/k/K]

출처 (config/operation.yaml reactor.kinetics에 같은 내용을 적는다)
    β 0.0065 (BOC 초기노심) ~ 0.005 (EOC 평형) — PSID Vol.1 §4.2.5.2.1.2 (HTGR-86-024 p.4.2-21)
    지발중성자 6군 λ_i, a_i — Keepin (1965) U-235 열중성자 핵분열 (초기노심 생성률 100 % U-235, PSID 같은 절)
    등온 온도계수 −7.0e-5 (BOC-IC) / −3.7e-5 (EOC-EQ) 1/°C at 700 °C, 감속재 −4.0e-5 / −1.1e-5 at 800 °C,
    반사체 +2e-5 / +3e-5 1/°C — PSID Vol.1 §4.2.5.2.1.1 (p.4.2-18–20)
    붕괴열 — PSID Vol.1 Table 4.2-15 (LEU/Th 연료 추정 잔열률, 정격 출력 대비 %) (보고서 [1] D7)
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

# ---------------------------------------------------------------------------------------------
# 지발중성자 자료
# ---------------------------------------------------------------------------------------------
KEEPIN_U235_THERMAL = {
    "decay_constants_per_s": (0.0124, 0.0305, 0.111, 0.301, 1.14, 3.01),
    "relative_abundance": (0.033, 0.219, 0.196, 0.395, 0.115, 0.042),
    "source": "G.R. Keepin, Physics of Nuclear Kinetics (1965), U-235 thermal fission 6-group",
}

BETA_RANGE = (1.0e-3, 1.0e-2)            # 입력 범위 검사 (열중성자로 β)
GENERATION_TIME_RANGE_S = (1.0e-5, 5.0e-3)


class KineticsInputError(ValueError):
    """점동특성 입력 오류."""


@dataclass(frozen=True)
class DelayedNeutronData:
    beta: float
    relative_abundance: tuple
    decay_constants: tuple
    generation_time_s: float
    source: str = ""

    def __post_init__(self):
        a = np.asarray(self.relative_abundance, dtype=float)
        lam = np.asarray(self.decay_constants, dtype=float)
        if a.ndim != 1 or a.shape != lam.shape or a.size < 1:
            raise KineticsInputError("relative_abundance and decay_constants must be 1-D arrays of the same length")
        if np.any(a < 0) or not np.isclose(a.sum(), 1.0, atol=2e-3):
            raise KineticsInputError(f"relative abundances must be nonnegative and sum to 1 (got {a.sum():.4f})")
        if np.any(lam <= 0):
            raise KineticsInputError("decay constants must be positive")
        if not BETA_RANGE[0] <= self.beta <= BETA_RANGE[1]:
            raise KineticsInputError(f"beta {self.beta} outside the checked range {BETA_RANGE}")
        if not GENERATION_TIME_RANGE_S[0] <= self.generation_time_s <= GENERATION_TIME_RANGE_S[1]:
            raise KineticsInputError(f"generation time {self.generation_time_s} s outside {GENERATION_TIME_RANGE_S}")

    @property
    def a(self):
        a = np.asarray(self.relative_abundance, dtype=float)
        return a / a.sum()

    @property
    def lam(self):
        return np.asarray(self.decay_constants, dtype=float)

    @property
    def groups(self):
        return self.lam.size


def kinetics_rates(n, c_hat, rho, data: DelayedNeutronData):
    """(dn/dt, dĉ/dt) — 정규화 선행핵 형식."""
    c_hat = np.asarray(c_hat, dtype=float)
    dn = ((rho - data.beta) * n + data.beta * float(data.a @ c_hat)) / data.generation_time_s
    dc = data.lam * (n - c_hat)
    return dn, dc


def prompt_jump_ratio(rho, data: DelayedNeutronData):
    """계단 반응도 ρ < β 직후 출력비 n(0+)/n(0−) = β/(β − ρ) (즉발 도약 근사)."""
    if rho >= data.beta:
        raise KineticsInputError("prompt jump approximation needs rho < beta")
    return data.beta / (data.beta - rho)


def inhour_reactivity(omega, data: DelayedNeutronData):
    """역시간 방정식 ρ(ω) = ω Λ + β Σ a_i ω/(ω + λ_i)."""
    return omega * data.generation_time_s + data.beta * float(np.sum(data.a * omega / (omega + data.lam)))


def stable_inverse_period(rho, data: DelayedNeutronData):
    """계단 반응도 ρ에 대한 안정 역주기 ω (가장 큰 근, 1/s). 검증 시험용."""
    lam_min = float(data.lam.min())
    if rho == 0.0:
        return 0.0
    lo, hi = (1e-12, 1e3) if rho > 0 else (-lam_min + 1e-12, -1e-12)
    f = lambda w: inhour_reactivity(w, data) - rho  # noqa: E731
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        raise KineticsInputError("inhour root not bracketed")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if flo * fm <= 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------------------------
# 붕괴열
# ---------------------------------------------------------------------------------------------
PSID_TABLE_4_2_15 = {
    "t_s": (10.0, 100.0, 3600.0, 5 * 3600.0, 10 * 3600.0, 20 * 3600.0, 30 * 3600.0, 240 * 3600.0,
            2400 * 3600.0, 3.2 * 365.25 * 86400.0),
    "percent_of_operating_power": (6.5, 3.8, 1.5, 0.85, 0.77, 0.66, 0.56, 0.37, 0.097, 0.004),
    "source": "PSID Vol.1 (HTGR-86-024) Table 4.2-15 Estimated afterheat rates with LEU/Th fuel",
}
# 군 붕괴상수: 표 범위(10 s – 3.2 yr)를 덮는 로그 등간격 시간상수 [s]. 최단 20 s — 표 첫 점(10 s)보다 짧은 군은
# 자료가 없어 맞춤이 발산한다(3 s 군을 넣으면 Σa = 0.76). 10 s 미만은 표 밖 외삽이며 F(0) ≈ 8.1 %가 된다
# (표의 10 s 6.5 %에는 정지 직후 잔류 핵분열이 섞였을 수 있다 — 점동특성과 함께 쓸 때 초기 수십 초 중복 가능, 문서화).
DEFAULT_DECAY_TIME_CONSTANTS_S = (20.0, 100.0, 500.0, 3.0e3, 1.5e4, 6.0e4, 2.5e5, 1.0e6, 4.0e6, 1.5e7, 6.0e7)


@dataclass(frozen=True)
class DecayHeatGroups:
    """F(t) = Σ a_k exp(−λ_k t) — 무한 운전 후 정지 시 붕괴열 / 정지 전 총출력."""

    amplitudes: tuple
    decay_constants: tuple
    source: str = ""
    fit_max_relative_error: float | None = None

    def __post_init__(self):
        a, lam = np.asarray(self.amplitudes, dtype=float), np.asarray(self.decay_constants, dtype=float)
        if a.shape != lam.shape or a.ndim != 1 or a.size < 1 or np.any(a < 0) or np.any(lam <= 0):
            raise KineticsInputError("decay heat amplitudes must be nonnegative and constants positive (same length)")
        if not 0.0 < a.sum() < 0.2:
            raise KineticsInputError(f"decay heat fraction at shutdown Σa = {a.sum():.4f} is outside (0, 0.2)")

    @property
    def a(self):
        return np.asarray(self.amplitudes, dtype=float)

    @property
    def lam(self):
        return np.asarray(self.decay_constants, dtype=float)

    @property
    def E(self):
        """핵분열 출력 1 W당 군별 정상 붕괴열 [W/W]."""
        return self.a / (1.0 - self.a.sum())

    def afterheat_fraction(self, t, operating_time_s=math.inf):
        """정지 후 t초 붕괴열 / 정지 전 총출력 (일정 출력으로 operating_time_s 운전)."""
        t = np.asarray(t, dtype=float)
        hist = 1.0 if math.isinf(operating_time_s) else (1.0 - np.exp(-self.lam * operating_time_s))
        d = np.exp(-np.multiply.outer(t, self.lam)) * hist
        total0 = 1.0 + float(self.E @ np.broadcast_to(hist, self.lam.shape))
        return (d @ self.E) / total0

    def history_factors(self, history=None):
        """운전 이력 → d̂_k(0). history=None 또는 {'type': 'infinite'}이면 1.

        {'type': 'constant', 'duration_s': T}              일정 출력 T초
        {'type': 'piecewise', 'duration_s': [...], 'power_fraction': [...]}  과거→현재 순서, 마지막 구간이 t=0 직전
        power_fraction은 현재 정상 핵분열 출력 대비 비다.
        """
        lam = self.lam
        if history is None or history.get("type", "infinite") == "infinite":
            return np.ones_like(lam)
        kind = history.get("type")
        if kind == "constant":
            T = float(history["duration_s"])
            if not T > 0:
                raise KineticsInputError("operating history duration_s must be > 0")
            return 1.0 - np.exp(-lam * T)
        if kind == "piecewise":
            tau = np.asarray(history["duration_s"], dtype=float)
            f = np.asarray(history["power_fraction"], dtype=float)
            if tau.shape != f.shape or tau.ndim != 1 or np.any(tau <= 0) or np.any(f < 0):
                raise KineticsInputError("piecewise history needs matching positive durations and nonnegative fractions")
            ends = np.concatenate((np.cumsum(tau[::-1])[::-1][1:], [0.0]))     # 각 구간 끝 → t=0 시간
            out = np.zeros_like(lam)
            for tj, fj, sj in zip(tau, f, ends):
                out += fj * (np.exp(-lam * sj) - np.exp(-lam * (sj + tj)))
            return out
        raise KineticsInputError(f"unknown operating history type {kind!r}")

    def describe(self):
        return {"amplitudes": list(map(float, self.a)), "decay_constants_per_s": list(map(float, self.lam)),
                "source": self.source, "fit_max_relative_error": self.fit_max_relative_error}


def fit_decay_groups(t_s, fraction, time_constants_s=DEFAULT_DECAY_TIME_CONSTANTS_S, *, source=""):
    """표 F(t_j) (정지 전 총출력 대비 비)에 F(t) = Σ a_k e^{−t/τ_k}를 상대오차 가중 비음 최소제곱으로 맞춘다."""
    from scipy.optimize import nnls

    t = np.asarray(t_s, dtype=float)
    F = np.asarray(fraction, dtype=float)
    if t.shape != F.shape or t.ndim != 1 or np.any(F <= 0) or np.any(t < 0):
        raise KineticsInputError("decay table must be positive 1-D arrays of equal length")
    lam = 1.0 / np.asarray(time_constants_s, dtype=float)
    A = np.exp(-np.multiply.outer(t, lam)) / F[:, None]
    a, _ = nnls(A, np.ones_like(F))
    fit = np.exp(-np.multiply.outer(t, lam)) @ a
    err = float(np.max(np.abs(fit / F - 1.0)))
    keep = a > 0
    return DecayHeatGroups(tuple(a[keep]), tuple(lam[keep]), source=source, fit_max_relative_error=err)


def psid_decay_groups(scale=1.0):
    """PSID Table 4.2-15 맞춤 군 (scale: 보고서 D7 ±30 % 민감도 배율)."""
    tab = PSID_TABLE_4_2_15
    groups = fit_decay_groups(tab["t_s"], np.asarray(tab["percent_of_operating_power"]) / 100.0,
                              source=tab["source"])
    if scale != 1.0:
        if not 0.0 < scale < 2.0:
            raise KineticsInputError("decay heat scale must be in (0, 2)")
        groups = DecayHeatGroups(tuple(groups.a * scale), tuple(groups.lam),
                                 source=f"{groups.source} × {scale:g}", fit_max_relative_error=groups.fit_max_relative_error)
    return groups


# ---------------------------------------------------------------------------------------------
# 반응도 피드백
# ---------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class ReactivityCoefficient:
    """α(T) [Δk/k/K]: 상수(value) 또는 온도표(T_K, alpha, 구간 선형, 범위 밖 끝값 유지)."""

    value: float | None = None
    T_K: tuple | None = None
    alpha: tuple | None = None
    source: str = ""

    def __post_init__(self):
        if (self.value is None) == (self.T_K is None):
            raise KineticsInputError("give a constant value or a (T_K, alpha) table")
        if self.T_K is not None:
            T, a = np.asarray(self.T_K, dtype=float), np.asarray(self.alpha, dtype=float)
            if T.shape != a.shape or T.ndim != 1 or T.size < 2 or np.any(np.diff(T) <= 0):
                raise KineticsInputError("coefficient table T_K must be increasing and match alpha")
        for v in ((self.value,) if self.value is not None else self.alpha):
            if not abs(float(v)) < 1e-3:
                raise KineticsInputError(f"temperature coefficient {v} 1/K is outside |α| < 1e-3")

    def at(self, T):
        if self.value is not None:
            return np.full(np.shape(T), float(self.value))[()]
        return np.interp(T, self.T_K, self.alpha)

    def integral(self, T_ref, T):
        """∫_{T_ref}^{T} α dT (구간 선형 표는 사다리꼴로 정확)."""
        if self.value is not None:
            return float(self.value) * (np.asarray(T, dtype=float) - T_ref)
        k = np.asarray(self.T_K, dtype=float)
        a = np.asarray(self.alpha, dtype=float)
        cum = np.concatenate(([0.0], np.cumsum(0.5 * (a[1:] + a[:-1]) * np.diff(k))))

        def prim(x):                          # ∫_{k0}^{x} α dT, 범위 밖은 끝값 α로 연장
            if x <= k[0]:
                return a[0] * (x - k[0])
            if x >= k[-1]:
                return cum[-1] + a[-1] * (x - k[-1])
            i = int(np.searchsorted(k, x, side="right")) - 1
            ax = a[i] + (a[i + 1] - a[i]) * (x - k[i]) / (k[i + 1] - k[i])
            return cum[i] + 0.5 * (a[i] + ax) * (x - k[i])
        T = np.asarray(T, dtype=float)
        return np.vectorize(lambda v: prim(float(v)) - prim(float(T_ref)))(T)[()]


@dataclass(frozen=True)
class TemperatureFeedback:
    """ρ_fb = Σ_x ∫ α_x dT, x ∈ coefficients. 기준온도는 정상 임계 초기화에서 정한다."""

    coefficients: dict = field(default_factory=dict)       # 이름 → ReactivityCoefficient

    def reactivity(self, T, T_ref):
        total = 0.0
        for name, coef in self.coefficients.items():
            total += float(coef.integral(float(T_ref[name]), float(T[name])))
        return total

    def components(self, T, T_ref):
        return {name: float(coef.integral(float(T_ref[name]), float(T[name])))
                for name, coef in self.coefficients.items()}


def scram_insertion_fraction(t_since, insertion_time_s, shape="linear"):
    """스크램 후 삽입 반응도 분율 (0 → 1). linear: 삽입시간 동안 선형."""
    if insertion_time_s <= 0:
        raise KineticsInputError("scram insertion_time_s must be > 0")
    x = np.clip(np.asarray(t_since, dtype=float) / insertion_time_s, 0.0, 1.0)
    if shape == "linear":
        return x[()]
    if shape == "cosine":                   # 등가속 낙하 근사: 끝에서 기울기 0
        return (0.5 * (1.0 - np.cos(np.pi * x)))[()]
    raise KineticsInputError(f"unknown scram shape {shape!r}")
