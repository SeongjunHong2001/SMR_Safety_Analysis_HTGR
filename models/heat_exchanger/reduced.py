"""SG 축약 모델 SG-R: 헬륨 → 전열관 외면 열전달만 계산한다.

이번 구현에서는 헬륨 관군 cross flow 상관식을 제외한다.
헬륨에서 전열관으로의 열전달은 관벽 온도와 유효 열전달계수를 사용하는 축약 모델로 계산한다.
SG 2차측 물·증기 유동과 상변화는 계산 범위에 포함하지 않는다.

식 (He 셀 i, 관 외면 면적 A_i = geometry heat_exchanger.heat_transfer_area_m2)
    Q_i = h_eff,i A_i (T_He,i − T_wall,i)                      He에서 빠지는 열 [W]
    h_eff,i = h_ref (|ṁ_i|_s / ṁ_ref)^n                         He 측 유효 계수 [W/(m²K)] (He–물 총괄 U가 아니다)
    지정 관벽 모드 (wall_mode = "specified")
        T_wall,i(t) = 관벽 온도 경계조건 (고도·시간 함수). 관벽 축열 없음 → 외부 경계로 가는 열 = Q_i (같은 값)
    관벽 계산 모드 (wall_mode = "computed", 선택)
        C_w,i Ṫ_w,i = Q_i − G_ext,i (T_w,i − T_ext,i(t))           관벽 축열을 이 모드에서만 둔다
        G_ext = 외면 → 외부 경계 컨덕턴스 입력 [W/(m²K) × A_i]. T_ext는 고도·시간 함수 경계
        2차측 격리 후 외부 경계 열전달은 0이며 헬륨과 관벽 사이의 열전달은 계속 계산한다.
h_ref
    정상 계에서 He 출구 온도 목표를 맞추는 보정 미지수 ``{name}.h_ref`` (calibrate) 또는 입력값 (fixed).
    과도 계는 정상 보정값을 고정해 쓴다. 이 값은 He 측 유효 계수이며 SG-0의 He–물 U를 이름만 바꿔 쓰지 않는다
    (기준 온도가 물 온도가 아니라 관벽 온도이고, 유량 의존 지수 n을 가진다).
조립: HeatExchanger(helium_side, wall, secondary_side=None, coupling) — 2차측 객체 없이 조립한다.
"""
from __future__ import annotations

import numpy as np

from models._inputs import ModelInputMissing
from physics import pressure_loss as pl

WALL_MODES = ("specified", "computed")


class WallTemperatureBoundary:
    """관벽(또는 외부) 온도 경계: 고도 분포 T(z) × 시간 함수.

    profile: dict(z_m=[...], T_K=[...]) 고도 오름차순 보간, 또는 dict(cell_T_K=[n개]) 셀 값.
    offset: 신호 t → ΔT [K] (더함), scale: 신호 t → [-] ((T − T_ref_scale) 배율, T_ref_scale 기준), 둘 다 선택.
    """

    def __init__(self, profile, z_cells, *, offset=None, scale=None, scale_reference_K=None, source=""):
        if profile is None:
            raise ModelInputMissing("SG-R wall temperature profile is missing (operation.yaml "
                                    "boundaries.sg_reduced.wall_temperature)")
        z_cells = np.asarray(z_cells, dtype=float)
        if profile.get("cell_T_K") is not None:
            T = np.asarray(profile["cell_T_K"], dtype=float)
            if T.shape != z_cells.shape:
                raise ValueError(f"wall cell_T_K must have {z_cells.size} entries")
        else:
            z, Tp = profile.get("z_m"), profile.get("T_K")
            if z is None or Tp is None:
                raise ModelInputMissing("SG-R wall temperature profile needs z_m and T_K (or cell_T_K)")
            z, Tp = np.asarray(z, dtype=float), np.asarray(Tp, dtype=float)
            if z.shape != Tp.shape or z.size < 2 or np.any(np.diff(z) <= 0):
                raise ValueError("wall profile z_m must be increasing and match T_K")
            T = np.interp(z_cells, z, Tp)
        if np.any(T <= 0) or not np.all(np.isfinite(T)):
            raise ValueError("wall temperatures must be positive")
        self.T_cells = T
        self.offset, self.scale = offset, scale
        self.T_scale_ref = None if scale_reference_K is None else float(scale_reference_K)
        if scale is not None and self.T_scale_ref is None:
            raise ValueError("a wall temperature scale signal needs scale_reference_K")
        self.source = source

    def __call__(self, t):
        T = self.T_cells.copy()
        if self.scale is not None:
            T = self.T_scale_ref + (T - self.T_scale_ref) * float(self.scale(t))
        if self.offset is not None:
            T = T + float(self.offset(t))
        return T

    @property
    def breakpoints(self):
        return tuple(b for s in (self.offset, self.scale) if s is not None for b in getattr(s, "breakpoints", ()))


class SpecifiedWall:
    """지정 관벽 모드의 벽: 상태 없음. 결합이 He → 벽, 벽 → 외부 열률을 같은 크기로 주므로 순열률 0만 확인."""

    def __init__(self, name="sg.wall", n_cells=None):
        self.name, self.n_cells = name, n_cells

    def register(self, registry):
        pass

    def residual(self, t, y, ydot, context, *, heat_rate):
        q = np.asarray(heat_rate, dtype=float)
        scale = max(float(np.max(np.abs(q))) if q.size else 0.0, 1.0)
        if np.any(np.abs(q) > 1e-9 * scale + 1e-6):
            raise ValueError(f"{self.name}: specified-temperature wall stores no heat but received net {q.sum():.3e} W")
        return np.empty(0)

    def residual_ids(self):
        return ()

    def residual_scales(self):
        return np.empty(0)

    def outputs(self, t, y, context):
        return {}


class StoredWall:
    """관벽 계산 모드의 벽: T_w (n,) differential, C_w = 관벽 열용량 [J/K] (셀별 입력)."""

    def __init__(self, heat_capacity_J_K, *, initial_T, name="sg.wall"):
        C = np.asarray(heat_capacity_J_K, dtype=float)
        if C.ndim != 1 or not np.all(np.isfinite(C) & (C > 0)):
            raise ValueError("wall heat capacity must be a positive 1-D array (J/K per cell)")
        self.C, self.name = C, name
        self.T0 = np.broadcast_to(np.asarray(initial_T, dtype=float), C.shape).copy()

    @property
    def T_key(self):
        return f"{self.name}.T"

    def register(self, registry):
        registry.register(self.T_key, kind="differential", unit="K", shape=self.C.shape, initial=self.T0, scale=1000.0)

    def temperatures(self, y, context):
        return np.asarray(context.get(y, self.T_key), dtype=float)

    def residual(self, t, y, ydot, context, *, heat_rate):
        return self.C * np.asarray(context.get(ydot, self.T_key), dtype=float) - np.asarray(heat_rate, dtype=float)

    def residual_ids(self):
        return tuple(f"{self.name}.energy[{i}]" for i in range(self.C.size))

    def residual_scales(self):
        return np.full(self.C.size, 1.0e3)

    def heat_capacity(self, T):
        return self.C

    def outputs(self, t, y, context):
        T = self.temperatures(y, context)
        return {f"{self.name}.T": T.copy(), f"{self.name}.T_max": float(T.max())}


class RetainedSecondary(StoredWall):
    """Fixed water and steam inventory with cellwise sensible-energy storage after isolation."""

    def __init__(self, mass_kg, cv_J_kgK, *, initial_T, steady=False):
        self.mass_kg = np.asarray(mass_kg, dtype=float)
        cv = np.asarray(cv_J_kgK, dtype=float)
        if (self.mass_kg.shape != np.shape(initial_T) or not np.all(np.isfinite(self.mass_kg) & (self.mass_kg > 0))
                or not np.all(np.isfinite(cv) & (cv > 0))):
            raise ValueError("SG-R retained inventory needs positive mass, heat capacity and matching temperature cells")
        super().__init__(self.mass_kg * cv, initial_T=initial_T,
                         name="sg.retained_secondary")
        self.isolated_at = None
        self.steady = steady

    def ports(self):
        return {}

    def isolated(self, t):
        return self.isolated_at is not None and t >= self.isolated_at

    def residual(self, t, y, ydot, context, *, heat_rate):
        if self.steady:
            return self.temperatures(y, context) - self.T0
        return super().residual(t, y, ydot, context, heat_rate=heat_rate if self.isolated(t) else 0.0)

    def residual_scales(self):
        return np.full(self.C.size, 100.0) if self.steady else super().residual_scales()

    def outputs(self, t, y, context):
        return {**super().outputs(t, y, context), f"{self.name}.mass_kg": float(self.mass_kg.sum())}


class ReducedSGCoupling:
    """SG-R 열 결합. HeatExchanger 계약대로 (to_helium, to_wall_from_helium, to_wall_from_external, to_external)."""

    def __init__(self, helium_side, *, wall_mode, wall_T=None, wall=None, external_T=None, external_G_W_m2K=None,
                 h_ref=None, calibrate_outlet_K=None, h_initial=None, flow_exponent=None, m_ref=None,
                 retained_secondary=None,
                 name="sg.reduced"):
        if wall_mode not in WALL_MODES:
            raise ValueError(f"SG-R wall_mode must be one of {WALL_MODES}")
        if flow_exponent is None:
            raise ModelInputMissing("SG-R needs boundaries.sg_reduced.flow_exponent (h_eff ∝ |ṁ|^n, 0 ≤ n ≤ 1)")
        if not 0.0 <= float(flow_exponent) <= 1.0:
            raise ValueError("SG-R flow_exponent must be in [0, 1]")
        if (h_ref is None) == (calibrate_outlet_K is None):
            raise ValueError("SG-R: give exactly one of h_ref (fixed) or calibrate_outlet_K (steady calibration)")
        if m_ref is None or not m_ref > 0:
            raise ValueError("SG-R needs the reference He mass flow m_ref > 0")
        if wall_mode == "specified" and wall_T is None:
            raise ModelInputMissing("SG-R specified-wall mode needs the wall temperature boundary")
        if wall_mode == "computed" and (wall is None or external_T is None or external_G_W_m2K is None):
            raise ModelInputMissing("SG-R computed-wall mode needs wall heat capacity, external temperature and "
                                    "external conductance (external_G_W_m2K)")
        if retained_secondary is not None and wall_mode != "computed":
            raise ValueError("SG-R retained inventory requires computed wall temperatures")
        self.helium_side = helium_side
        self.wall_mode, self.wall_T, self.wall = wall_mode, wall_T, wall
        self.external_T = external_T
        self.G_ext = None if external_G_W_m2K is None else float(external_G_W_m2K) * helium_side.area_heat
        self.isolated_at = None
        self.retained_secondary = retained_secondary
        self.h_fixed = None if h_ref is None else float(h_ref)
        self.target = None if calibrate_outlet_K is None else float(calibrate_outlet_K)
        self.h0 = float(h_initial) if h_initial is not None else 1000.0
        self.n = float(flow_exponent)
        self.m_ref = float(m_ref)
        self.m_eps = pl.mdot_epsilon(self.m_ref, 1e-4)
        self.name = name

    # 정상 보정 미지수 (HeatExchanger의 secondary 자리에 두지 않고, 이 결합 객체가 소유한다)
    @property
    def calibrating(self):
        return self.target is not None

    @property
    def h_key(self):
        return f"{self.name}.h_ref"

    def register(self, registry):
        if self.calibrating:
            registry.register(self.h_key, kind="algebraic", unit="W/(m2*K)", initial=self.h0, scale=100.0)

    def residual(self, t, y, ydot, context):
        if not self.calibrating:
            return np.empty(0)
        fs = self.helium_side.coupling_state(t, y, context)
        return np.array([fs["T_bulk"][-1] - self.target])

    def residual_ids(self):
        return (f"{self.name}.h_calibration",) if self.calibrating else ()

    def residual_scales(self):
        return np.array([1.0]) if self.calibrating else np.empty(0)

    def h_ref(self, y, context):
        return float(context.get(y, self.h_key)) if self.calibrating else self.h_fixed

    def h_eff(self, t, y, context):
        fs = self.helium_side.coupling_state(t, y, context)
        m = np.asarray(fs["m_dot"], dtype=float)
        m_abs = np.sqrt(m * m + self.m_eps * self.m_eps)
        return self.h_ref(y, context) * (m_abs / self.m_ref) ** self.n, fs

    def wall_temperature(self, t, y, context):
        return self.wall_T(t) if self.wall_mode == "specified" else self.wall.temperatures(y, context)

    def heat_from_helium(self, t, y, context):
        h, fs = self.h_eff(t, y, context)
        return h * self.helium_side.area_heat * (fs["T_bulk"] - self.wall_temperature(t, y, context))

    def isolate(self, t):
        """Close the secondary heat boundary while the tube wall continues to store heat."""
        if self.wall_mode != "computed":
            raise ValueError("SG-R isolation requires computed wall temperatures")
        if self.isolated_at is None:
            self.isolated_at = t
            if self.retained_secondary is not None:
                self.retained_secondary.isolated_at = t

    def _heat_to_secondary(self, t, y, context, Q_he=None):
        if self.wall_mode == "specified":
            return self.heat_from_helium(t, y, context) if Q_he is None else Q_he
        if self.isolated_at is not None and t >= self.isolated_at:
            if self.retained_secondary is None:
                return np.zeros_like(self.G_ext)
            sink_T = self.retained_secondary.temperatures(y, context)
        else:
            sink_T = self.external_T(t)
        return self.G_ext * (self.wall.temperatures(y, context) - sink_T)

    def heat_to_external(self, t, y, context, Q_he=None):
        if self.isolated_at is not None and t >= self.isolated_at:
            return np.zeros_like(self.G_ext)
        return self._heat_to_secondary(t, y, context, Q_he)

    def evaluate(self, t, y, context):
        Q = self.heat_from_helium(t, y, context)
        Q_secondary = self._heat_to_secondary(t, y, context, Q)
        return -Q, Q.copy(), -Q_secondary, Q_secondary.copy()

    def jacobian_dependencies(self):
        if self.retained_secondary is None:
            return {}
        inventory = self.retained_secondary
        return {
            **{row: ((inventory.T_key, i),) for i, row in enumerate(self.wall.residual_ids())},
            **{row: ((self.wall.T_key, i),) for i, row in enumerate(inventory.residual_ids())},
        }

    def steady_parameters(self, y, context):
        return {"h_ref": self.h_ref(y, context)} if self.calibrating else {}

    def outputs(self, t, y, context):
        h, _ = self.h_eff(t, y, context)
        Q = self.heat_from_helium(t, y, context)
        out = {f"{self.name}.h_ref": self.h_ref(y, context), f"{self.name}.h_eff": h,
               f"{self.name}.Q_from_helium": float(Q.sum()),
               f"{self.name}.Q_removed": float(self.heat_to_external(t, y, context, Q).sum()),
               f"{self.name}.T_wall": np.asarray(self.wall_temperature(t, y, context), dtype=float)}
        if self.retained_secondary is not None:
            out[f"{self.name}.Q_to_retained_secondary"] = (
                float(self._heat_to_secondary(t, y, context).sum()) if self.retained_secondary.isolated(t) else 0.0)
        return out

    @property
    def breakpoints(self):
        return tuple(b for s in (self.wall_T, self.external_T) if s is not None for b in getattr(s, "breakpoints", ()))
