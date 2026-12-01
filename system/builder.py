"""시스템 조립용 builder: config YAML → SystemAssembly.

입력 (모두 명시적. 코드 안에 숨은 기본 수치를 두지 않는다)
    config/geometry.yaml, config/operation.yaml, config/scenarios/<scenario>.yaml 의 conditions.<condition>
    과도 시나리오 조건은 ``initial_condition: <S0 시나리오>/<조건>``과 ``overrides``(모델 선택·경계 신호)로
    S0 조건을 이어받는다. 보정 파일 지문·정상해 기준은 이 S0 조건이다.
    선택: config/assumptions/*.yaml — geometry/operation의 null(미확보) 입력을 [가정]값으로 채운다.
          넘긴 경우에만 쓰고, null인 키만 채울 수 있다(원문 값 덮어쓰기는 오류). 적용 항목은 BuiltSystem에 남는다.

조립 규칙
    계산 영역      conditions.<c>.domain.nodes (노드 ID). flow_network.nodes(주 루프) + scs.nodes(SCS 분기)
    노드 → 장치    core.channels.*.node_id (200·210·220) → Core (fluid·solid·power·coupling 주입)
                   heat_exchanger.helium_side.{fsh,ees}_node_id (310·320) → HeatExchanger (SG-0 또는 SG-R)
                   pipe → Piping, branch → Plenum, pump → Compressor (주순환기 / SCS 순환기),
                   valve: 체적이 있으면 Plenum + 출구 밸브(mlsv: check_valve), 없으면 Valve 하나 (SLSV)
                   mlsv: open이면 밸브 없는 플레넘 (기존 S0 [가정], 비교용)
    유체 연결      geometry.junctions 중 양 끝이 영역 안이고 closed_junctions가 아닌 것.
                   같은 장치 쌍 사이의 병렬 연결(J06–J08)은 StreamJunction 하나, 장치 내부 연결(J15)은 생략.
                   플레넘은 연결 수만큼 포트를 가진다 (다중 포트). 주 연결은 노드 z_inlet_m/z_outlet_m,
                   그 밖(SCS 분기 J20·J23 등)은 연결부 z_from_m/z_to_m 고도를 쓴다.
    개방 영역 경계 inlet_boundary.junction(유량·온도), outlet_boundary.junction(압력) → PortBoundary,
                   p_sys는 FixedSystemPressure (하부 플레넘이 소유하지 않음). 값은 상수 또는 시간 신호
    폐루프 기준압  pressure_closure.location 플레넘이 p_sys를 단일 소유. 정상(mode="steady")에서는 그 플레넘의
                   질량식(``<location>.mass``)을 p_sys − p0 = 0 (type pressure) 또는 M_total − M_target = 0
                   (type inventory, 재고량 기반 정상 초기화)으로 바꾼다.
    열경계         노심 배럴(HS-06) → riser, riser → RPV(HS-07, He 간극), RPV → RCCS-0/RCCS-1,
                   그 밖 열구조체(HS-09·10·11·13)는 heat_structure_treatment(model | adiabatic+이유+근거)대로.
                   미구현 단열은 없다 — 단열은 이유와 근거(physical | benchmark_definition | missing_data)를 적는다.
    재고량         He 체적을 가진 장치(Core는 fluid, SG는 He 측, 상태 모드 정체 공간)를 한 번씩
                   → system.inventory.total_helium_inventory (보존 재고). 비교 전용 재고(상태 없는 정체 공간)는 따로.
    SG-R 조립      이번 구현에서는 헬륨 관군 cross flow 상관식을 제외한다.
                   헬륨에서 전열관으로의 열전달은 지정 관벽 온도와 유효 열전달계수를 사용하는 축약 모델로 계산한다.
                   SG 2차측 물·증기 유동과 상변화는 계산 범위에 포함하지 않는다.
정상 → 과도    build_system(mode="steady")의 보정 미지수(SG-0 U, SG-R h_ref, 순환기 speed0·drive_torque0, 노심 반응도
               기준온도, 우회 K_cal)를 ``steady_parameters``가 모아 mode="transient"의 ``calibrated``로 넘긴다.
제외·문서화    대체 상태방정식(실기체), 다중 상관식 선택, 해법 대체(pseudo-transient 등)는 이번 구현에서 제외한다
               (BuiltSystem.exclusions, docs/model.md).

시험용 조립(tests/fixtures)과 분리된 실제 해석의 진입점이다. 실행 흐름은 system/simulation.py·system/transient.py가 묶는다.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import yaml

from interfaces.ports import FluidStreamPort
from models._inputs import ModelInputMissing
from models.core import Core
from models.core.coupling import UnitCellCoreCoupling
from models.core.fluid import ParallelChannelCoreFluid
from models.core.solid import UnitCellCoreSolid
from models.heat_exchanger.helium_side import SGHeliumSide
from models.heat_structure import HeatStructure
from models.piping import Piping
from models.plenum import Plenum
from models.vessel import Vessel
from models.vessel.vessel import SurfaceFluidConvection
from physics.heat_transfer.correlations import make_convection_correlation
from physics.heat_transfer.solid_properties import R1SolidProperties
from physics.properties import make_helium_properties
from system import build_parts as bp
from system.assembly import SystemAssembly
from system.boundaries import FixedSystemPressure, PortBoundary
from system.connections import StreamJunction
from system.inventory import total_helium_inventory
from system.signals import SignalBank
from system.scenarios import resolve_scenario_path, scenario_key

ROOT = Path(__file__).resolve().parents[1]
MODES = ("steady", "transient")
MODELED_HEAT_STRUCTURES = {"HS-01", "HS-02", "HS-03", "HS-04", "HS-05", "HS-06", "HS-08",   # Core solid
                           "HS-07",                                                         # Vessel
                           "HS-12"}                                                         # SG 관 (SG-0/SG-R 결합)
PLENUM_INLET = ("plenum", 0.5, 1.0)     # 플레넘 → 유로: 급축소 K 0.5 (역류 급확대 1.0) + 베르누이
PLENUM_OUTLET = ("plenum", 1.0, 0.5)    # 유로 → 플레넘: 급확대 K 1.0 (역류 급축소 0.5) + 베르누이
PIPE_END = ("pipe", 0.0, 0.0)           # 유로 ↔ 유로/장치: 형상손실은 연결부 K (미보정 = 0)
EXCLUDED = ("대체 상태방정식(실기체 He EOS) — 이상기체 R1 물성만", "열전달·마찰 상관식 다중 선택 — McEligot·Churchill만",
            "해법 대체(pseudo-transient·선탐색 실패 시 대체 해법) — 희소 Newton·DASSL만")


# =====================================================================
# 입력 읽기와 검사
# =====================================================================
@dataclass(frozen=True)
class Assumption:
    """assumptions 파일이 채운 null 입력 한 개."""

    source: str
    key: str
    value: object


@dataclass(frozen=True)
class MissingInput:
    file: str
    key: str
    note: str = ""


class MissingInputsError(ModelInputMissing):
    """실행 전 입력 검사에서 찾은 미정(null) 입력 목록. 파일·키·시나리오·조건을 모두 적는다."""

    def __init__(self, scenario, condition, items):
        self.scenario, self.condition, self.items = scenario, condition, tuple(items)
        lines = [f"scenario '{scenario}' condition '{condition}': {len(self.items)} required input(s) missing"]
        lines += [f"  - {m.file}: {m.key}" + (f"  ({m.note})" if m.note else "") for m in self.items]
        lines.append("  원문 값을 config에 넣거나, [가정]값을 config/assumptions/*.yaml로 명시해 --assumptions로 넘긴다.")
        super().__init__("\n".join(lines))


@dataclass(frozen=True)
class ScenarioInputs:
    scenario_name: str
    condition_name: str
    geometry: dict
    operation: dict
    scenario: dict
    condition: dict
    files: dict                       # 역할 → ROOT 기준 상대 경로 문자열
    assumptions: tuple = ()           # (Assumption, ...)
    calibrated_junctions: tuple = ()   # only these fitted K values are excluded from the input fingerprint
    base_condition: dict | None = None      # 과도 조건이 이어받은 S0 조건 (지문·보정 기준)
    base_name: str | None = None            # "<S0 시나리오>/<조건>"

    @property
    def closed_loop(self) -> bool:
        return "pressure_closure" in self.condition

    @property
    def fingerprint_condition(self) -> dict:
        return self.base_condition if self.base_condition is not None else self.condition

    @property
    def basis_condition_name(self) -> str:
        return self.base_name.rsplit("/", 1)[1] if self.base_name else self.condition_name


def _rel(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return path.resolve().as_posix()


def _load_yaml(path: Path):
    if not path.is_file():
        raise FileNotFoundError(f"config file not found: {path}")
    with path.open(encoding="utf-8") as f:
        return yaml.safe_load(f)


def _fill_nulls(base: dict, override: dict, prefix: str, source: str, applied: list):
    for k, v in override.items():
        path = f"{prefix}.{k}"
        current = base.get(k)
        if isinstance(v, dict):
            if current is None:
                base[k] = current = {}
            elif not isinstance(current, dict):
                raise ValueError(f"{source}: {path} is a mapping but the config value is {current!r}")
            _fill_nulls(current, v, path, source, applied)
        elif isinstance(v, list) and isinstance(current, list) and len(v) == len(current) and all(
                isinstance(c, dict) for c in current) and all(isinstance(x, dict) for x in v):
            for i, (c, x) in enumerate(zip(current, v)):
                _fill_nulls(c, x, f"{path}[{i}]", source, applied)
        elif current is None:
            base[k] = v
            applied.append(Assumption(source, path, v))
        elif current != v:
            raise ValueError(f"{source}: {path} = {v!r} would replace the sourced value {current!r}; "
                             "assumptions may only fill null inputs")


def _deep_merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def load_inputs(scenario="steady_state", condition=None, *, config_dir=None, assumptions=()) -> ScenarioInputs:
    """시나리오·조건과 config를 읽고, 넘긴 assumptions 파일로 null 입력만 채운다."""
    config_dir = Path(config_dir) if config_dir is not None else ROOT / "config"
    scenario_path = resolve_scenario_path(scenario, config_dir)
    scenario = scenario_key(scenario_path, config_dir)
    paths = {"geometry": config_dir / "geometry.yaml", "operation": config_dir / "operation.yaml",
             "scenario": scenario_path}
    geometry = copy.deepcopy(_load_yaml(paths["geometry"]))
    operation = copy.deepcopy(_load_yaml(paths["operation"]))
    scen = _load_yaml(paths["scenario"])
    conditions = scen.get("conditions") or {}
    condition = condition or scen.get("default_condition")
    if condition not in conditions:
        raise KeyError(f"{_rel(paths['scenario'])}: condition {condition!r} not in {sorted(conditions)}")
    cond = copy.deepcopy(conditions[condition])
    base_cond = base_name = None
    if cond.get("initial_condition"):
        base_name = str(cond["initial_condition"])
        b_scen, b_cond = base_name.rsplit("/", 1)
        b_path = resolve_scenario_path(b_scen, config_dir)
        b_conds = (_load_yaml(b_path).get("conditions") or {})
        if b_cond not in b_conds:
            raise KeyError(f"{_rel(paths['scenario'])}: initial_condition {base_name!r} not found")
        base_cond = copy.deepcopy(b_conds[b_cond])
        transient_keys = {k: v for k, v in cond.items() if k not in ("initial_condition", "overrides")}
        inherited = base_cond
        if (scen.get("solution") or {}).get("method") == "transient":
            inherited = {k: v for k, v in base_cond.items() if k != "acceptance"}
        cond = _deep_merge(_deep_merge(inherited, cond.get("overrides") or {}), transient_keys)
        paths["initial_condition"] = b_path
    applied: list[Assumption] = []
    files = {k: _rel(p) for k, p in paths.items()}
    calibrations, fingerprints, calibrated_junctions = [], [], set()
    for i, a in enumerate(assumptions or ()):
        a = Path(a)
        a = a if a.is_absolute() else ROOT / a
        data = _load_yaml(a) or {}
        unknown = set(data) - {"meta", "geometry", "operation"}
        if unknown:
            raise ValueError(f"{_rel(a)}: unsupported top-level keys {sorted(unknown)} (meta, geometry, operation)")
        source = _rel(a)
        _fill_nulls(geometry, data.get("geometry") or {}, "geometry", source, applied)
        _fill_nulls(operation, data.get("operation") or {}, "operation", source, applied)
        meta = data.get("meta") or {}
        if meta.get("kind") == "calibration":           # 보정 결과 파일 (system/calibration.py가 씀)
            extra = set(data.get("geometry") or {}) - {"junctions"}
            extra |= {f"junctions.{j}.{k}" for j, d in ((data.get("geometry") or {}).get("junctions") or {}).items()
                      for k in (d or {}) if k != "K_form"}
            if extra or data.get("operation"):
                raise ValueError(f"{source}: a calibration file may only set geometry.junctions.<J>.K_form "
                                 f"(found {sorted(extra) or ['operation']})")
            files[f"calibration[{i}]"] = source
            calibrations.append((source, tuple(meta.get("depends_on_assumptions") or ())))
            fingerprints.append((source, meta.get("input_fingerprint")))
            calibrated_junctions.update((data.get("geometry") or {}).get("junctions") or {})
            basis = (meta.get("basis") or {}).get("condition")
            basis_cond = base_name.rsplit("/", 1)[1] if base_name else condition
            if basis is not None and basis != basis_cond:
                raise ValueError(f"{source} was calibrated for condition '{basis}', not '{basis_cond}'")
        else:
            files[f"assumptions[{i}]"] = source
    loaded = {v for k, v in files.items() if k.startswith("assumptions[")}
    for source, deps in calibrations:
        missing = [d for d in deps if d not in loaded]
        if missing:
            raise ValueError(f"{source} was calibrated with {missing}; load those assumption files too")
    inputs = ScenarioInputs(scenario, condition, geometry, operation, scen, cond, files, tuple(applied),
                            tuple(sorted(calibrated_junctions)), base_condition=base_cond, base_name=base_name)
    if calibrations:
        # 보정 K는 그 K를 만든 입력에서만 유효하다. 적용 전에 유효 입력값 지문을 대조한다
        current = input_fingerprint(geometry, operation, inputs.fingerprint_condition,
                                    calibrated_junctions=calibrated_junctions)
        for source, expected in fingerprints:
            _check_calibration_fingerprint(source, expected, current)
    return inputs


# =====================================================================
# 유효 입력값 지문 (K 보정 파일 검증)
# =====================================================================
FINGERPRINT_VERSION = 3
_CONDITION_DOC_KEYS = ("description", "outputs", "comparison", "acceptance")   # 풀이에 쓰지 않는 설명·비교 항목


def _selected_model_inputs(geometry, operation, condition):
    """조건에서 선택하지 않은 모델의 입력을 제외한 형상·운전 입력 사본을 반환한다."""
    geo, op = copy.deepcopy(geometry), copy.deepcopy(operation)
    circ = condition.get("circulator") or {}
    comp_g, comp_o = geo.get("compressor") or {}, op.get("compressor") or {}
    if circ.get("boundary_type", "prescribed_mass_flow") == "prescribed_mass_flow":
        for k in ("rotational_inertia_kg_m2", "performance_curve"):
            comp_g.pop(k, None)
        for k in ("performance_curve", "torque_model", "torque_curve", "loss_torque_coefficient_N_m_s"):
            comp_o.pop(k, None)
        if circ.get("heat_model", "cubic_similarity") != "shaft_power":
            comp_o.pop("rated_efficiency", None)
    reactor = condition.get("reactor") or {}
    if reactor.get("power_mode", "specified_total") != "fission_plus_decay":
        for k in ("kinetics", "decay_heat"):
            (op.get("reactor") or {}).pop(k, None)
    bnd = op.get("boundaries") or {}
    if _get(condition, "sg_heat_sink.model_level") != "SG-R":
        bnd.pop("sg_reduced", None)
    if _get(condition, "rccs.model_level") != "RCCS-1":
        (geo.get("rccs") or {}).pop("rccs1", None)
        (bnd.get("rccs") or {}).pop("ambient_temperature_K", None)
    domain = {int(n) for n in _get(condition, "domain.nodes") or ()}
    scs_ids = {int(c["node_id"]) for c in (_get(geo, "scs.nodes") or {}).values()
               if isinstance(c, dict) and c.get("node_id") is not None}
    if not (domain & scs_ids):
        geo.pop("scs", None)
        op.pop("scs_circulator", None)
        bnd.pop("scs_water", None)
        for j in (geo.get("junctions") or {}).values():
            if isinstance(j, dict):
                j.pop("z_from_m", None)
                j.pop("z_to_m", None)
    if condition.get("mlsv", "open") != "check_valve":
        for node in (_get(geo, "flow_network.nodes") or {}).values():
            if isinstance(node, dict) and node.get("type") == "valve":
                node.pop("valve", None)
    treat = condition.get("heat_structure_treatment") or {}
    modeled = {hs for hs, t in treat.items() if (t or {}).get("treatment") == "model"}
    models = geo.get("heat_structure_models") or {}
    for mk in list(models):
        if not any(mk == hs or mk.startswith(f"{hs}_") for hs in modeled):
            models.pop(mk)
        else:
            treatment = next(treat[hs] for hs in modeled if mk == hs or mk.startswith(f"{hs}_"))
            for side in ("inner", "outer"):
                if treatment.get(f"{side}_adiabatic_reason"):
                    # This boundary is overridden; its unused estimates must not invalidate S0 K.
                    models[mk][side] = {"adiabatic": None}
    if (condition.get("stagnant_volumes") or "comparison_only") != "state":
        for v in (_get(geo, "flow_network.stagnant_volumes") or {}).values():
            if isinstance(v, dict):
                v.pop("connected_node", None)
    return geo, op


class CalibrationInputMismatch(ValueError):
    """보정 파일을 만든 입력과 현재 입력이 다르다 (다시 보정해야 함)."""


def _normalize(obj):
    if isinstance(obj, dict):
        return {str(k): _normalize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_normalize(v) for v in obj]
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return obj
    if isinstance(obj, (int, float)):
        return float(obj)
    return str(obj)


def _digest(obj) -> str:
    text = json.dumps(_normalize(obj), sort_keys=True, ensure_ascii=False, separators=(",", ":"), allow_nan=True)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def input_fingerprint(geometry, operation, condition, *, calibrated_junctions=()) -> dict:
    """주석·개행·수 표기에 영향받지 않는 유효 입력값 지문.

    부분: geometry(보정 대상 K_form과 meta 제외), operation(meta·reference 제외), condition(설명·비교 항목 제외),
    helium_properties(참조 파일의 helium 절), solid_properties(참조 파일 전체). 가정 파일로 채운 값은 이미
    geometry·operation에 들어 있으므로 함께 들어간다. 보정 대상 밖 K_form은 입력으로 포함한다.
    geometry·operation에는 기준(정상) 조건에서 선택한 모델의 입력만 남긴다 (판 3).
    부분별 SHA-256과 전체 SHA-256을 돌려준다.
    """
    geo, operation = _selected_model_inputs(geometry, operation, condition)
    (operation.get("reactor") or {}).pop("shutdown_power_history", None)
    geo.pop("meta", None)
    for name, j in (geo.get("junctions") or {}).items():
        if isinstance(j, dict) and (name in calibrated_junctions or j.get("K_form") is None):
            j.pop("K_form", None)
    op = {k: v for k, v in operation.items() if k not in ("meta", "reference")}
    cond = {k: v for k, v in condition.items()
            if k not in _CONDITION_DOC_KEYS and k not in ("helium_properties", "solid_properties")}
    he_ref = str(condition.get("helium_properties") or "")
    he_file, _, section = he_ref.partition("#")
    he_data = _load_yaml(ROOT / he_file) if he_file else {}
    he_part = (he_data or {}).get(section or "helium") if isinstance(he_data, dict) else None
    solid_file = condition.get("solid_properties") or he_file
    solid_part = _load_yaml(ROOT / solid_file) if solid_file else None
    parts = {"geometry": _digest(geo), "operation": _digest(op), "condition": _digest(cond),
             "helium_properties": _digest(he_part), "solid_properties": _digest(solid_part)}
    return {"version": FINGERPRINT_VERSION, "sha256": _digest(parts), "parts": parts}


def _check_calibration_fingerprint(source, expected, current):
    hint = "입력이 바뀌었으면 `python main.py --calibrate`로 보정 파일을 다시 만든다."
    if not isinstance(expected, dict) or "sha256" not in expected:
        raise CalibrationInputMismatch(f"{source}: meta.input_fingerprint가 없다 (이전 형식). {hint}")
    if expected.get("version") != current["version"]:
        raise CalibrationInputMismatch(f"{source}: 지문 형식 {expected.get('version')} ≠ {current['version']}. {hint}")
    if expected["sha256"] != current["sha256"]:
        differ = sorted(k for k, v in current["parts"].items() if (expected.get("parts") or {}).get(k) != v)
        raise CalibrationInputMismatch(f"{source}: 보정 K를 만든 입력과 현재 입력이 다르다 (다른 부분: "
                                       f"{', '.join(differ) or '알 수 없음'}). {hint}")


def fingerprint_of(inputs: "ScenarioInputs") -> dict:
    return input_fingerprint(inputs.geometry, inputs.operation, inputs.fingerprint_condition,
                             calibrated_junctions=inputs.calibrated_junctions)


def _get(mapping, dotted):
    node = mapping
    for part in dotted.split("."):
        if not isinstance(node, dict) or part not in node:
            return None
        node = node[part]
    return node


# =====================================================================
# 영역 → 장치 단위 (Unit)
# =====================================================================
@dataclass
class _Unit:
    key: str
    kind: str                   # pipe | branch | pump | valve | core | sg
    node_ids: tuple
    config: dict | None = None
    inlets: list = field(default_factory=list)      # 들어오는 연결 이름들
    outlets: list = field(default_factory=list)
    group: str = "main"         # main | scs

    @property
    def inlet(self):
        return self.inlets[0] if self.inlets else None

    @property
    def outlet(self):
        return self.outlets[0] if self.outlets else None

    @property
    def has_volume(self):
        return self.kind == "branch" or (self.kind == "valve" and (self.config or {}).get("volume_m3") is not None)


@dataclass(frozen=True)
class _Connection:
    name: str
    upstream: str | None
    downstream: str | None
    junctions: tuple


def _node_configs(geo):
    out = {}
    for group, nodes in (("main", _get(geo, "flow_network.nodes") or {}), ("scs", _get(geo, "scs.nodes") or {})):
        for name, c in nodes.items():
            if isinstance(c, dict) and c.get("node_id") is not None:
                out[int(c["node_id"])] = (name, c, group)
    return out


def _units(inputs: ScenarioInputs):
    geo, cond = inputs.geometry, inputs.condition
    gfile = inputs.files["geometry"]
    domain = [int(n) for n in _get(cond, "domain.nodes") or ()]
    if not domain:
        raise ModelInputMissing(f"{inputs.files['scenario']}: conditions.{inputs.condition_name}.domain.nodes")
    core_ids = {int(ch["node_id"]): name for name, ch in (_get(geo, "core.channels") or {}).items()
                if isinstance(ch, dict) and ch.get("node_id") is not None}
    hs = _get(geo, "heat_exchanger.helium_side") or {}
    sg_ids = {int(hs[k]) for k in ("fsh_node_id", "ees_node_id") if hs.get(k) is not None}
    node_cfg = _node_configs(geo)
    unit_of, units = {}, {}
    for nid in domain:
        group = "main"
        if nid in core_ids:
            key, kind, cfg = "core", "core", None
        elif nid in sg_ids:
            key, kind, cfg = "sg", "sg", None
        elif nid in node_cfg:
            key, cfg, group = node_cfg[nid]
            kind = cfg.get("type")
            if kind not in ("pipe", "branch", "pump", "valve"):
                raise ValueError(f"{gfile}: node {key}.type {kind!r} is not supported by the builder")
        else:
            raise ValueError(f"{inputs.files['scenario']}: domain node {nid} is not defined in {gfile}")
        unit_of[nid] = key
        if key in units:
            units[key].node_ids += (nid,)
        else:
            units[key] = _Unit(key, kind, (nid,), cfg, group=group)
    for group, ids in (("core", set(core_ids)), ("sg", sg_ids)):
        present = ids & set(domain)
        if present and present != ids:
            raise ValueError(f"{inputs.files['scenario']}: domain must contain all {group} nodes {sorted(ids)} "
                             f"or none (got {sorted(present)})")
    return units, unit_of


SINGLE_PORT_KINDS = ("pipe", "core", "sg", "pump")


def _connections(inputs: ScenarioInputs, units, unit_of):
    """영역 안 연결부를 장치 쌍으로 묶고, 잘린 연결부는 경계로 표시한다. 플레넘은 여러 연결을 가질 수 있다."""
    cond = inputs.condition
    closed = set(_get(cond, "domain.closed_junctions") or ())
    boundary_j = {}
    for side in ("inlet_boundary", "outlet_boundary"):
        j = _get(cond, f"{side}.junction")
        if j is not None:
            boundary_j[j] = side
    grouped: dict[tuple, list] = {}
    for jname, j in (inputs.geometry.get("junctions") or {}).items():
        if jname in closed:
            continue
        a, b = unit_of.get(int(j["from"])), unit_of.get(int(j["to"]))
        if a is None and b is None:
            continue
        if a is not None and a == b:
            continue                                      # 장치 내부 (예: J15 FSH → EES)
        if a is None or b is None:
            if jname not in boundary_j:
                raise ValueError(f"{inputs.files['scenario']}: junction {jname} ({j['from']} → {j['to']}) "
                                 f"crosses the domain of '{inputs.condition_name}' but is neither closed nor a boundary")
        grouped.setdefault((a, b), []).append(jname)
    conns = []
    for u in units.values():
        u.inlets, u.outlets = [], []
    for (a, b), js in grouped.items():
        name = js[0] if len(js) == 1 else f"{js[0]}_{js[-1]}"
        conns.append(_Connection(name, a, b, tuple(js)))
        for key, attr in ((a, "outlets"), (b, "inlets")):
            if key is None:
                continue
            getattr(units[key], attr).append(name)
    for unit in units.values():
        if not unit.inlets or not unit.outlets:
            raise ValueError(f"{inputs.files['scenario']}: node group '{unit.key}' in '{inputs.condition_name}' "
                             f"has no {'inlet' if not unit.inlets else 'outlet'} connection")
        single = unit.kind in SINGLE_PORT_KINDS or (unit.kind == "valve" and not unit.has_volume)
        if single and (len(unit.inlets) > 1 or len(unit.outlets) > 1):
            raise ValueError(f"node group '{unit.key}' ({unit.kind}) must have one inlet and one outlet "
                             f"(got {unit.inlets} / {unit.outlets})")
        if unit.kind == "valve" and unit.has_volume and len(unit.outlets) > 1:
            raise ValueError(f"valve node '{unit.key}' with volume must have one outlet (the valve)")
    missing_bc = set(boundary_j) - {c.junctions[0] for c in conns if c.upstream is None or c.downstream is None}
    if missing_bc:
        raise ValueError(f"{inputs.files['scenario']}: boundary junction(s) {sorted(missing_bc)} do not cut the domain")
    return conns


FLOW_KINDS = ("pipe", "core", "sg")


def core_channel_nodes(geometry) -> dict:
    return {int(ch["node_id"]): name for name, ch in (_get(geometry, "core.channels") or {}).items()
            if isinstance(ch, dict) and ch.get("node_id") is not None}


def junction_face(inputs, units, unit_of, jname):
    """연결부 J의 형상손실 K를 실을 면: (장치, "inlet"|"outlet", 노심 유로|None) 또는 None(영역 밖)."""
    j = inputs.geometry["junctions"][jname]
    a, b = unit_of.get(int(j["from"])), unit_of.get(int(j["to"]))
    if a is not None and a == b:
        raise NotImplementedError(f"junction {jname} is internal to '{a}'; internal face K is not supported")
    core_nodes = core_channel_nodes(inputs.geometry)
    if b is not None and units[b].kind in FLOW_KINDS:
        return (b, "inlet", core_nodes.get(int(j["to"])) if b == "core" else None)
    if a is not None and units[a].kind in FLOW_KINDS:
        return (a, "outlet", core_nodes.get(int(j["from"])) if a == "core" else None)
    if a is None or b is None:
        return None
    raise ValueError(f"{inputs.files['geometry']}: junction {jname} ({j['from']} → {j['to']}) has no pipe/core/SG "
                     "face to carry K_form")


def _junction_k(inputs, units, unit_of):
    closed = set(_get(inputs.condition, "domain.closed_junctions") or ())
    faces, used = {}, []
    for jname, j in (inputs.geometry.get("junctions") or {}).items():
        K = j.get("K_form") if isinstance(j, dict) else None
        if K is None or jname in closed:
            continue
        K = float(K)
        if not np.isfinite(K):
            raise ValueError(f"junctions.{jname}.K_form must be finite (got {K})")
        face = junction_face(inputs, units, unit_of, jname)
        if face is None:
            continue
        faces[face] = faces.get(face, 0.0) + K
        used.append(jname)
    return faces, tuple(used)


def _with_k(boundary, K):
    kind, kf, kr = boundary
    if kf + K < 0 or kr + K < 0:
        raise ValueError(f"junction K_form {K:+.4g} makes the face loss negative (base {kf:g}/{kr:g})")
    return (kind, kf + K, kr + K)


def _flow_order(units, conns):
    """주 루프: 기준 장치부터 주(main) 출구를 따라 한 바퀴. 분기(scs): 주 루프 다음에 분기 입구부터."""
    by_name = {c.name: c for c in conns}

    def next_main(key):
        outs = [by_name[o] for o in units[key].outlets]
        mains = [c for c in outs if c.downstream is None or units[c.downstream].group == "main"]
        return (mains or outs)[0].downstream

    start = next((c.downstream for c in conns if c.upstream is None), None)
    if start is None:
        start = next(k for k, u in units.items() if u.group == "main")
    order, key, seen = [], start, set()
    while key is not None and key not in seen:
        seen.add(key)
        order.append(key)
        key = next_main(key)
    for c in conns:                                   # 분기: 주 루프 장치에서 나가는 scs 연결
        if c.upstream in seen and c.downstream is not None and c.downstream not in seen:
            key = c.downstream
            while key is not None and key not in seen:
                seen.add(key)
                order.append(key)
                key = by_name[units[key].outlets[0]].downstream
    if len(order) != len(units):
        raise ValueError(f"flow path does not visit every node group: {sorted(set(units) - set(order))}")
    return order


# =====================================================================
# 필수 입력 검사
# =====================================================================
def validate_project_scope(inputs: ScenarioInputs) -> None:
    """Check the scope of the public runners before assembly."""
    condition, scenario = inputs.condition, inputs.scenario
    for key in ("water_ingress", "air_ingress"):
        if condition.get(key) is not None or scenario.get(key) is not None:
            raise ValueError(f"{inputs.condition_name}: {key} is outside the supported accident scope")
    reactor = condition.get("reactor") or {}
    if reactor.get("power_mode", "specified_total") != "specified_total":
        raise ValueError(f"{inputs.condition_name}: the project runner requires reactor.power_mode: specified_total")
    unsupported = set(reactor) & {
        "external_reactivity", "fission_source", "fission_fraction", "decay_source", "decay_fraction",
        "decay_heat_scale", "operating_history", "kinetics_core_state", "feedback_excluded",
    }
    if unsupported:
        raise ValueError(f"{inputs.condition_name}: use a specified total power history instead of {sorted(unsupported)}")
    if any(event.get("action") == "core.power.scram"
           for event in condition.get("events") or () if isinstance(event, dict)):
        raise ValueError(f"{inputs.condition_name}: use core.power.shutdown for a specified-power shutdown")


def check_inputs(inputs: ScenarioInputs) -> list:
    """조건 실행에 필요한 입력 중 null/누락인 것을 모두 모은다 (생성 전에 한 번에 보고)."""
    geo, op, cond = inputs.geometry, inputs.operation, inputs.condition
    gf, of, sf = inputs.files["geometry"], inputs.files["operation"], inputs.files["scenario"]
    cpath = f"conditions.{inputs.condition_name}"
    missing = []

    def need(mapping, dotted, file, prefix="", note=""):
        if _get(mapping, dotted) is None:
            missing.append(MissingInput(file, f"{prefix}{dotted}", note))

    units, unit_of = _units(inputs)
    try:
        conns = _connections(inputs, units, unit_of)
    except ValueError:
        conns = []
    for unit in units.values():
        base = (f"scs.nodes.{unit.key}." if unit.group == "scs" else f"flow_network.nodes.{unit.key}.")
        if unit.kind == "pipe":
            for k in ("flow_area_m2", "hydraulic_diameter_m", "length_m", "z_inlet_m", "z_outlet_m"):
                need(unit.config, k, gf, base, "M11" if "area" in k or "diameter" in k else "")
        elif unit.kind == "branch":
            for k in ("volume_m3", "z_inlet_m", "z_outlet_m"):
                need(unit.config, k, gf, base, "M10" if k == "volume_m3" else "")
        elif unit.kind == "valve":
            if unit.has_volume:
                for k in ("volume_m3", "z_inlet_m", "z_outlet_m"):
                    need(unit.config, k, gf, base)
            if not unit.has_volume or cond.get("mlsv", "open") == "check_valve":
                v = (unit.config or {}).get("valve") or {}
                from models.valve.valve import REQUIRED
                for k in REQUIRED.get(v.get("type"), ()):
                    need(v, k, gf, base + "valve.")
        elif unit.kind == "pump":
            need(unit.config, "z_inlet_m", gf, base)
        elif unit.kind == "core":
            for name, ch in (_get(geo, "core.channels") or {}).items():
                if isinstance(ch, dict) and "node_id" in ch:
                    need(ch, "flow_area_m2", gf, f"core.channels.{name}.")
                    if ch.get("cell_hydraulic_diameter_m") is None:
                        need(ch, "hydraulic_diameter_m", gf, f"core.channels.{name}.")
            need(geo, "core.elevation_profile_m", gf)
            need(op, "reactor.power_distribution", of)
        elif unit.kind == "sg":
            for k in ("elevation_profile_m", "hydraulic_diameter_m"):
                need(geo, f"heat_exchanger.helium_side.{k}", gf, note="M11" if "diameter" in k else "")
            need(geo, "heat_exchanger.heat_transfer_area_m2", gf)
            level = _get(cond, "sg_heat_sink.model_level")
            if level == "SG-0":
                need(op, "boundaries.sg_heat_sink.water_temperature_K", of)
                need(cond, "sg_heat_sink.calibration_target_helium_outlet_K", sf, f"{cpath}.")
            elif level == "SG-R":
                red = _bp_merge(op["boundaries"].get("sg_reduced") or {}, cond.get("sg_reduced") or {})
                need(red, "flow_exponent", of, "boundaries.sg_reduced.", "SG-R 유효 h 유량 지수")
                if red.get("wall_mode", "specified") == "specified":
                    for k in ("wall_temperature.z_m", "wall_temperature.T_K"):
                        if _get(red, "wall_temperature.cell_T_K") is None:
                            need(red, k, of, "boundaries.sg_reduced.", "관벽 온도 경계")
                else:
                    for k in ("computed_wall.heat_capacity_J_K", "computed_wall.external_conductance_W_m2K"):
                        need(red, k, of, "boundaries.sg_reduced.")
                    if _get(red, "computed_wall.external_temperature.cell_T_K") is None:
                        for k in ("computed_wall.external_temperature.z_m", "computed_wall.external_temperature.T_K"):
                            need(red, k, of, "boundaries.sg_reduced.")
                if red.get("retained_secondary") is not None:
                    for k in ("retained_secondary.mass_kg", "retained_secondary.cv_J_kgK"):
                        need(red, k, of, "boundaries.sg_reduced.")
                if red.get("h_ref_W_m2K") is None:
                    need(red, "calibration_target_helium_outlet_K", of, "boundaries.sg_reduced.")
    # 다중 포트 고도 (주 연결 외)
    for c in conns:
        for key, side in ((c.upstream, "z_from_m"), (c.downstream, "z_to_m")):
            if key is None or not units[key].has_volume:
                continue
            u = units[key]
            other = c.downstream if side == "z_from_m" else c.upstream
            if other is not None and units[other].group != u.group:
                j = geo["junctions"][c.junctions[0]]
                need(j, side, gf, f"junctions.{c.junctions[0]}.", "다중 포트 플레넘 분기 고도")
    need(cond, "reactor.thermal_power_W", sf, f"{cpath}.")
    reactor = cond.get("reactor") or {}
    if reactor.get("power_mode") == "fission_plus_decay":
        if reactor.get("fission_source", "point_kinetics") == "point_kinetics":
            need(op, "reactor.kinetics.generation_time_s", of, note="중성자 생성시간 Λ")
            need(cond, "reactor.kinetics_core_state", sf, f"{cpath}.")
        if reactor.get("decay_source", "groups") == "external_history":
            need(cond, "reactor.decay_fraction", sf, f"{cpath}.")
        for ev in cond.get("events") or ():
            if ev.get("action") == "core.power.scram":
                need(op, "reactor.kinetics.scram.insertion_time_s", of, note="제어봉 삽입 시간")
                need(op, "reactor.kinetics.scram.worth_dk_k", of)
    elif any(event.get("action") == "core.power.shutdown"
             for event in cond.get("events") or () if isinstance(event, dict)):
        if "shutdown_power_history" in reactor:
            need(cond, "reactor.shutdown_power_history", sf, f"{cpath}.")
        else:
            need(op, "reactor.shutdown_power_history", of)
    level = _get(cond, "rccs.model_level")
    if level == "RCCS-0":
        need(cond, "rccs.boundary_temperature_K", sf, f"{cpath}.")
    elif level == "RCCS-1":
        from models.rccs.rccs import RCCS1_REQUIRED
        for k in RCCS1_REQUIRED:
            need(geo, f"rccs.rccs1.{k}", gf)
    need(op, "helium_inventory.stagnant_volume_temperature_K", of, note="정체 공간 He 온도")
    for k in ("rccs.boundary.radius_m", "rccs.boundary.emissivity", "core.radial_m.core_barrel_outer",
              "core.radial_m.core_barrel_inner", "core.radial_m.riser_outer", "core.radial_m.rpv_inner"):
        need(geo, k, gf)
    circ = cond.get("circulator") or {}
    if inputs.closed_loop:
        ptype = _get(cond, "pressure_closure.type") or "pressure"
        need(cond, "pressure_closure.pressure_Pa", sf, f"{cpath}.")
        if ptype == "inventory":
            need(cond, "pressure_closure.inventory_kg", sf, f"{cpath}.", "재고량 기반 정상 초기화 목표")
        need(cond, "circulator.mass_flow_kg_s", sf, f"{cpath}.")
        if circ.get("boundary_type") in ("speed", "inertia"):
            for k in ("c0", "c1", "c2"):
                need(op, f"compressor.performance_curve.{k}", of, note="M09 성능곡선")
        if circ.get("boundary_type") == "inertia":
            need(geo, "compressor.rotational_inertia_kg_m2", gf, note="M09 회전자 관성")
            if op["compressor"].get("torque_model") == "homologous":
                for k in ("b0", "b1", "b2"):
                    need(op, f"compressor.torque_curve.{k}", of, note="M09 토크 곡선")
    else:
        for k in ("inlet_boundary.mass_flow_kg_s", "inlet_boundary.temperature_K", "outlet_boundary.pressure_Pa"):
            need(cond, k, sf, f"{cpath}.")
    if "sche_shell" in units:
        need(geo, "scs.sche.flow_exponent", gf, note="SCHE UA 유량 지수")
        need(op, "scs_circulator.rated_heat_to_helium_W", of)
        need(op, "boundaries.scs_water.cp_J_kgK", of)
    treat = cond.get("heat_structure_treatment") or {}
    models = geo.get("heat_structure_models") or {}
    for hs, t in treat.items():
        if (t or {}).get("treatment") != "model":
            continue
        for mk, m in models.items():
            if mk != hs and not mk.startswith(f"{hs}_"):
                continue
            pre = f"heat_structure_models.{mk}."
            for i, layer in enumerate(m.get("layers") or ()):
                need(layer, "thickness_m", gf, f"{pre}layers[{i}].")
            if m.get("geometry") == "slab":
                need(m, "area_m2", gf, pre)
            for side in ("inner", "outer"):
                s = m.get(side) or {}
                if s.get("node") is not None and s.get("correlation") != "pipe":
                    need(s, "h_W_m2K", gf, f"{pre}{side}.", "플레넘 대류 계수")
                if s.get("temperature_K") is not None and not t.get(f"{side}_adiabatic_reason"):
                    for key in ("h_W_m2K", "emissivity", "enclosure_emissivity"):
                        need(s, key, gf, f"{pre}{side}.", "고정 공동 경계")
                if ("adiabatic" in s and not s.get("adiabatic") and s.get("temperature_K") is None
                        and not t.get(f"{side}_adiabatic_reason")):
                    missing.append(MissingInput(sf, f"{cpath}.heat_structure_treatment.{hs}.{side}_adiabatic_reason",
                                                "단열 이유"))
    if cond.get("break"):
        for k in ("node", "area_m2", "discharge_coefficient", "back_pressure_Pa"):
            need(cond, f"break.{k}", sf, f"{cpath}.")
    if cond.get("water_ingress"):
        for k in ("node", "mass_flow_kg_s", "temperature_K"):
            need(cond, f"water_ingress.{k}", sf, f"{cpath}.")
        rx = cond["water_ingress"].get("reaction")
        if rx:
            reaction_model = rx.get("model", "power_law")
            if reaction_model == "langmuir_hinshelwood":
                from system.composition import LangmuirHinshelwoodReaction
                keys = LangmuirHinshelwoodReaction.REQUIRED + ("mass_basis", "graphite_density_kg_m3")
            elif reaction_model == "power_law":
                keys = ("k0_mol_m2_s_Pa_n", "activation_energy_J_mol", "pressure_order", "effective_area_m2")
            else:
                raise ValueError(f"unknown water_ingress.reaction.model {reaction_model!r}")
            for key in keys:
                need(rx, key, sf, f"{cpath}.water_ingress.reaction.", "흑연–증기 반응식 입력")
    return missing


def _bp_merge(a, b):
    return _deep_merge(a, b)


# =====================================================================
# 조립 결과
# =====================================================================
@dataclass
class BalanceTerms:
    """전역 보존 진단 항 (진단값, residual식에 들어가지 않음).

    energy_sources  이름 → f(t, y) [W], 계통 밖 → 안 양수 (노심 출력, 순환기 축일, SG·RCCS·SCHE 제거(음수) 등)
    mass_sources    이름 → f(t, y) [kg/s], 계통 안으로 양수 (개방 경계, 파단(음수), 주입)
    storage         이름 → (heat_capacity(T) [J/K], T(y, context) [K]) 고체 현열 (∫C dT)
    """

    energy_sources: dict = field(default_factory=dict)
    mass_sources: dict = field(default_factory=dict)
    storage: dict = field(default_factory=dict)


@dataclass
class BuiltSystem:
    system: SystemAssembly
    inputs: ScenarioInputs
    mode: str
    parts: dict
    inventory: tuple
    flow_order: tuple
    connections: tuple
    model_assumptions: tuple = ()
    p_sys_owner: str = ""
    replaced_residual_id: str | None = None      # 정상 조건 설정에서 바뀐 질량식 ID
    assumptions_used: tuple = ()                 # 조립 영역과 선택 모델에 해당하는 Assumption
    k_form: dict = field(default_factory=dict)   # 적용한 연결부 K_form 증분
    signals: SignalBank = field(default_factory=SignalBank)
    actions: dict = field(default_factory=dict)
    balance: BalanceTerms = field(default_factory=BalanceTerms)
    steady_sources: tuple = ()
    active_models: dict = field(default_factory=dict)
    adiabatic: dict = field(default_factory=dict)
    exclusions: tuple = ()
    comparison_only_inventory: tuple = ()          # 상태 없는 정체 공간 (이름, 체적) — 비교 전용

    def total_inventory(self, t, y) -> float:
        self.system.bind(t, y)
        return total_helium_inventory(self.inventory, t, y, self.system.context)

    def breakpoints(self, t0=-math.inf, t1=math.inf):
        pts = set(self.signals.breakpoints(t0, t1))
        for comp in list(self.system.components) + [c for c in self.parts.values() if hasattr(c, "breakpoints")]:
            fn = getattr(comp, "breakpoints", None)
            vals = fn() if callable(fn) else (fn or ())
            pts |= {float(b) for b in vals if t0 < b < t1}
        return tuple(sorted(pts))

    def describe(self) -> dict:
        cal_files = {v for k, v in self.inputs.files.items() if k.startswith("calibration[")}
        return {"scenario": self.inputs.scenario_name, "condition": self.inputs.condition_name, "mode": self.mode,
                "initial_condition": self.inputs.base_name,
                "unknowns": self.system.registry.size, "flow_order": list(self.flow_order),
                "connections": [dict(name=c[0], upstream=c[1], downstream=c[2], junctions=list(c[3]))
                                for c in self.connections],
                "p_sys_owner": self.p_sys_owner, "replaced_residual_id": self.replaced_residual_id,
                "input_files": dict(self.inputs.files),
                "assumptions": [dict(source=a.source, key=a.key, value=a.value) for a in self.assumptions_used
                                if a.source not in cal_files],
                "calibration": [dict(source=a.source, key=a.key, value=a.value) for a in self.assumptions_used
                                if a.source in cal_files],
                "assumptions_outside_domain": [a.key for a in self.inputs.assumptions if a not in self.assumptions_used],
                "junction_K_form": dict(self.k_form),
                "model_assumptions": list(self.model_assumptions),
                "active_models": self.active_models,
                "adiabatic_heat_structures": dict(self.adiabatic),
                "exclusions": list(self.exclusions),
                "signals": self.signals.describe(),
                "events_available": sorted(self.actions)}


def _assumption_in_domain(a: Assumption, units, junctions) -> bool:
    parts = a.key.split(".")
    if len(parts) > 2 and parts[:2] == ["geometry", "junctions"]:
        return parts[2] in junctions
    if parts[:3] in (["geometry", "flow_network", "nodes"], ["geometry", "scs", "nodes"]) and len(parts) > 3:
        return parts[3] in units
    if parts[:2] == ["geometry", "heat_exchanger"] or parts[:3] == ["operation", "boundaries", "sg_heat_sink"]:
        return "sg" in units
    if parts[:2] == ["geometry", "core"]:
        return "core" in units
    return True


def _selected_assumptions(inputs, units, junctions, actions):
    if not inputs.assumptions:
        return ()
    geo, op = _selected_model_inputs(inputs.geometry, inputs.operation, inputs.condition)
    if "core.power.shutdown" not in actions or _get(inputs.condition, "reactor.shutdown_power_history") is not None:
        (op.get("reactor") or {}).pop("shutdown_power_history", None)
    selected = {"geometry": geo, "operation": op}

    def has_input(key):
        # Assumption keys in YAML layer lists use paths like layers[0].thickness_m.
        node = selected
        for part in key.replace("[", ".").replace("]", "").split("."):
            if isinstance(node, dict):
                node = node.get(part)
            elif isinstance(node, list) and part.isdigit() and int(part) < len(node):
                node = node[int(part)]
            else:
                return False
        return node is not None

    return tuple(a for a in inputs.assumptions if _assumption_in_domain(a, units, junctions) and has_input(a.key))


def _properties(inputs):
    cond, sf = inputs.condition, inputs.files["scenario"]
    he_ref = cond.get("helium_properties")
    if not he_ref:
        raise ModelInputMissing(f"{sf}: conditions.{inputs.condition_name}.helium_properties")
    he_file, _, section = str(he_ref).partition("#")
    if section not in ("", "helium"):
        raise ValueError(f"{sf}: helium_properties section must be '#helium' (got {he_ref!r})")
    he = make_helium_properties("ideal_gas", path=ROOT / he_file)
    solid_file = cond.get("solid_properties") or he_file
    subcase = cond.get("default_subcase")
    mode = cond.get("solid_properties_mode", "ex2b_fixed")
    if subcase is not None:
        props = _get(cond, f"benchmark_subcases.{subcase}.properties")
        if props == "variable":
            mode = "temperature_fluence"
        elif props != "fixed":
            raise NotImplementedError(f"{sf}: subcase {subcase} properties {props!r}")
    fluence = cond.get("fluence_n_m2")
    if mode == "temperature_fluence" and fluence is None:
        raise ModelInputMissing(f"{sf}: conditions.{inputs.condition_name}.fluence_n_m2 (graphite_H451, graphite_2020 "
                                "영역 대표 조사량 — R1 블록별 맵은 참가자 한정)")
    return he, R1SolidProperties(ROOT / solid_file, mode=mode, fluence=fluence)


def _station_temperatures(op):
    return {int(s["node"]): float(s["T_K"]) for s in (_get(op, "initial_distribution.stations") or ())
            if s.get("node") is not None and s.get("T_K") is not None}


def _require_mode_values(cond, key, expected, sf, cpath):
    value = _get(cond, key)
    if value not in expected:
        raise NotImplementedError(f"{sf}: {cpath}.{key} = {value!r}; builder supports {expected}")


class _Ctx:
    """조립 중간 상태 (build_parts 함수들이 공유)."""

    def __init__(self, inputs, mode, he, sp, calibrated):
        self.inputs, self.mode, self.steady = inputs, mode, mode == "steady"
        self.geo, self.op, self.cond = inputs.geometry, inputs.operation, inputs.condition
        self.where = f"conditions.{inputs.condition_name}"
        self.he, self.sp = he, sp
        self.corr = make_convection_correlation("mceligot")
        self.calibrated = dict(calibrated or {})
        self.signals = SignalBank()
        self.actions, self.active, self.adiabatic = {}, {}, {}
        self.model_assumptions, self.exclusions, self.steady_sources = [], list(EXCLUDED), []
        self.balance = BalanceTerms()
        self.comps, self.parts, self.inventory = {}, {}, []
        self.pipe_heat, self.plenum_heat = {}, {}
        self.core_modeled = MODELED_HEAT_STRUCTURES
        self._system = None
        self.units = self.unit_of = None
        self.T_guess = {}
        self.valve_parts = {}

    def system(self):
        if self._system is None:
            raise RuntimeError("system is not assembled yet")
        return self._system

    def plenum_of(self, key):
        comp = self.comps[key]
        return comp if isinstance(comp, Plenum) else self.valve_parts[key][0]


def _rate_sum(keys):
    """context.heat_rates 키들의 합 (배열 또는 스칼라) 함수."""
    def heat(t, y, context, *args):
        rates = context.heat_rates
        total = 0.0
        for k in keys:
            total = total + np.asarray(rates[k], dtype=float)
        return total
    return heat


def build_system(inputs: ScenarioInputs, *, mode="steady", U_sg=None, power=None, calibrated=None,
                 control_inputs=None) -> BuiltSystem:
    """``inputs``의 조건을 Component로 조립한다.

    mode="steady"     정상 초기화용: 폐루프 기준압(또는 재고량) 폐합, 보정 미지수 (SG U·h_ref, 순환기, 우회 K)
    mode="transient"  과도용: 원래 질량식, ``calibrated``(steady_parameters 결과)로 보정값 고정
    U_sg              (호환) SG-0 U — calibrated['sg.secondary.U_overall']와 같다
    power             (호환) specified_total 총출력 [W] 상수 또는 t → W 함수
    control_inputs    사건 실행기(system/events.py) 입력: 'core.power' → power,
                      'main_circulator.mass_flow' → 유량 지정 순환기의 유량 신호
    """
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}")
    control_inputs = control_inputs or {}
    unknown = set(control_inputs) - {'core.power', 'main_circulator.mass_flow'}
    if unknown:
        raise ValueError(f'Unsupported control inputs: {sorted(unknown)}')
    if power is not None and 'core.power' in control_inputs:
        raise ValueError('Conflicting power and control_inputs.core.power')
    power = control_inputs.get('core.power', power)
    calibrated = dict(calibrated or {})
    if U_sg is not None:
        calibrated["sg.secondary.U_overall"] = float(U_sg)
    missing = check_inputs(inputs)
    if missing:
        raise MissingInputsError(inputs.scenario_name, inputs.condition_name, missing)
    geo, op, cond = inputs.geometry, inputs.operation, inputs.condition
    sf, cpath = inputs.files["scenario"], f"conditions.{inputs.condition_name}"
    _require_mode_values(cond, "reactor.power_mode", ("specified_total", "fission_plus_decay"), sf, cpath)
    _require_mode_values(cond, "shutdown_cooling_operating", (False, True), sf, cpath)
    steady = mode == "steady"
    closed = inputs.closed_loop
    units, unit_of = _units(inputs)
    if cond.get("shutdown_cooling_operating") and not any(u.group == "scs" for u in units.values()):
        raise NotImplementedError(f"{sf}: {cpath}.shutdown_cooling_operating = True needs the SCS nodes "
                                  "(geometry scs.nodes) in domain.nodes")
    conns = _connections(inputs, units, unit_of)
    he, sp = _properties(inputs)
    if cond.get("water_ingress"):
        from system.composition import HeliumMixtureProperties
        he = HeliumMixtureProperties(he)          # 전역 균일 조성 He–H2O–CO–H2 (system/composition.py)
    ctx = _Ctx(inputs, mode, he, sp, calibrated)
    ctx.units, ctx.unit_of = units, unit_of
    cp = float(he.cp_const)
    if ctx.sp.mode != "ex2b_fixed":
        ctx.active["solid_properties"] = ctx.sp.describe()
    if int(cond.get("grid_refinement", 1) or 1) != 1:
        ctx.active["grid_refinement"] = int(cond["grid_refinement"])

    # ---- 운전점과 초기 추정값 ------------------------------------------------------------
    reactor = cond.get("reactor") or {}
    Q0 = float(reactor["thermal_power_W"]) if power is None else (float(power(0.0)) if callable(power) else float(power))
    if closed:
        _require_mode_values(cond, "pressure_closure.type", ("pressure", "inventory"), sf, cpath)
        m = float(cond["circulator"]["mass_flow_kg_s"])
        p0 = float(cond["pressure_closure"]["pressure_Pa"])
        # S0 uses the prescribed operating flow as the heat-law reference.
        # Duplicate operating heat declarations must agree, never be ignored.
        q_circ = float(cond["circulator"].get("heat_to_helium_W", op["compressor"]["rated_heat_to_helium_W"]))
        if not np.isfinite(q_circ) or q_circ < 0:
            raise ValueError(f"{sf}: {cpath}.circulator.heat_to_helium_W must be finite and nonnegative")
        if q_circ != float(op["compressor"]["rated_heat_to_helium_W"]):
            raise ValueError(f"{sf}: {cpath}.circulator.heat_to_helium_W differs from "
                             f"{inputs.files['operation']} compressor.rated_heat_to_helium_W")
    else:
        m = float(_signal0(cond["inlet_boundary"]["mass_flow_kg_s"]))
        p0 = float(_signal0(cond["outlet_boundary"]["pressure_Pa"]))
    if not np.isfinite(m) or m <= 0 or not np.isfinite(p0) or p0 <= 0:
        raise ValueError(f"{sf}: S0 mass flow and absolute pressure must be positive and finite")
    order = _flow_order(units, conns)
    stations = _station_temperatures(op)
    if not closed:
        stations[units[order[0]].node_ids[0]] = float(_signal0(cond["inlet_boundary"]["temperature_K"]))
    by_name = {c.name: c for c in conns}
    T_guess, T_prev, m_unit = {}, None, {}
    scs_flow0 = 0.0
    if any(u.group == "scs" for u in units.values()):
        f = _get(cond, "scs.helium_flow_kg_s")
        scs_flow0 = float(_signal0(f)) if f is not None else 0.0
    for key in order:
        unit = units[key]
        if unit.group == "scs":
            up = by_name[unit.inlets[0]].upstream
            T = T_guess.get(up)
            T = T[1] if isinstance(T, tuple) else T
            m_unit[key] = scs_flow0
        else:
            T = stations.get(unit.node_ids[0], T_prev)
            m_unit[key] = m
        if T is None:
            raise ModelInputMissing(f"{inputs.files['operation']}: initial_distribution.stations has no temperature "
                                    f"for the first node group '{key}' of {cpath}")
        if unit.kind == "core":
            T = (T, T + Q0 / (m * cp))
            T_prev = T[1]
        elif unit.group == "main":
            T_prev = T
        T_guess[key] = T
    for i, key in enumerate(order):
        if units[key].kind == "sg":
            nxt = by_name[units[key].outlets[0]].downstream
            T_out = T_guess[nxt]
            T_guess[key] = 0.5 * (T_guess[key] + (T_out[0] if isinstance(T_out, tuple) else T_out))
    ctx.T_guess = T_guess
    T_cold = min(t[0] if isinstance(t, tuple) else t for t in T_guess.values())
    scs_nominal = float((op.get("scs_circulator") or {}).get("rated_mass_flow_kg_s") or m)

    def ini(key):
        d = dict(m_dot=m_unit[key], T=T_guess[key] if not isinstance(T_guess[key], tuple) else T_guess[key][0], p=p0)
        if units[key].group == "scs":
            d["m_nominal"] = scs_nominal          # 대기 중 유량 0 → 척도는 SCS 설계 유량
        return d
    k_faces, k_junctions = _junction_k(inputs, units, unit_of)

    def end(key, side):
        conn = by_name[units[key].inlets[0] if side == "inlet" else units[key].outlets[0]]
        other = conn.upstream if side == "inlet" else conn.downstream
        if other is not None and units[other].has_volume and not (side == "inlet" and units[other].kind == "valve"
                                                                     and cond.get("mlsv", "open") == "check_valve"):
            base = PLENUM_INLET if side == "inlet" else PLENUM_OUTLET
        else:
            base = PIPE_END
        return _with_k(base, k_faces.get((key, side, None), 0.0))

    # ---- 정체 공간·추가 포트 ----------------------------------------------------------------
    stagnant = bp.stagnant_specs(ctx)
    extra_ports = {}                                       # 플레넘 key → [(label, z)]
    for name, V, node in stagnant:
        extra_ports.setdefault(unit_of[node], []).append((f"stagnant_{name}", None))
    for feature in ("break", "relief_valve", "water_ingress"):
        spec = cond.get(feature)
        if spec:
            key = unit_of.get(int(spec["node"]))
            if key is None or not units[key].has_volume:
                raise ValueError(f"{cpath}.{feature}.node must be a plenum in the domain")
            extra_ports.setdefault(key, []).append((feature, spec.get("z_m")))

    # ---- 장치 생성 --------------------------------------------------------------------------
    owner = cond["pressure_closure"]["location"] if closed else None
    replaced = None
    inv_closure = None
    if closed:
        if owner not in units or units[owner].kind != "branch":
            raise ValueError(f"{sf}: {cpath}.pressure_closure.location {owner!r} must be a plenum in the domain")
        if steady:
            replaced = f"{owner}.mass"
            declared = _get(cond, "pressure_closure.replaced_residual_id")
            if declared is not None and declared != replaced:
                raise ValueError(f"{sf}: {cpath}.pressure_closure.replaced_residual_id {declared!r} "
                                 f"but the p_sys-owning plenum replaces {replaced!r}")
            if (_get(cond, "pressure_closure.type") or "pressure") == "inventory":
                M_target = float(cond["pressure_closure"]["inventory_kg"])

                def inv_closure(t, y, context, _M=M_target):
                    return total_helium_inventory(ctx.inventory, t, y, context) - _M
                ctx.model_assumptions.append(f"정상 초기화 재고량 폐합: M_total = {M_target:g} kg "
                                             "(보존 재고 = 유로 + 상태 정체 공간)")
    riser_node = _get(geo, "heat_structures.HS-06.outer")
    riser_key = unit_of.get(int(riser_node)) if riser_node is not None else None
    if riser_key is None or units[riser_key].kind != "pipe":
        raise ValueError(f"{inputs.files['geometry']}: heat_structures.HS-06.outer must be a pipe node in the domain")
    comps, parts = ctx.comps, ctx.parts
    parts.update(he=he, sp=sp)
    pending_heat = {}                                      # 배관 key → heat_source를 나중에 채울 상자

    for key in order:
        unit = units[key]
        if unit.has_volume:
            labels = list(unit.inlets) + list(unit.outlets)
            zs = []
            for c_name in unit.inlets:
                zs.append(_port_z(inputs, units, by_name[c_name], key, "in"))
            for c_name in unit.outlets:
                zs.append(_port_z(inputs, units, by_name[c_name], key, "out"))
            for label, z in extra_ports.get(key, []):
                labels.append(label)
                zs.append(z if z is not None else _plenum_ref_z(unit.config))
            heat_keys = []
            ctx.plenum_heat.setdefault(key, heat_keys)
            plen = Plenum(unit.config, he, name=key, initial=ini(key), owns_p_sys=key == owner,
                          steady_pressure_closure=p0 if (key == owner and steady and inv_closure is None) else None,
                          steady_inventory_closure=inv_closure if key == owner else None,
                          port_elevations=zs, port_labels=labels,
                          port_aliases={"inlet": unit.inlets[0], "outlet": unit.outlets[0]},
                          heat_rate=_deferred_heat(ctx.plenum_heat, key))
            ctx.inventory.append(plen)
            if unit.kind == "valve":
                mlsv = cond.get("mlsv", "open")
                if mlsv == "open":
                    ctx.model_assumptions.append(f"{key} (밸브 {unit.node_ids[0]}): 열린 무손실 플레넘 "
                                                 "(mlsv: open, 체크밸브 비교용)")
                    comps[key] = plen
                elif mlsv == "check_valve":
                    v = bp.make_valve(ctx, f"{key}_valve", unit.config.get("valve"), ini(key), m_nominal=m)
                    comps[key] = plen
                    ctx.valve_parts[key] = (plen, v)
                    parts[f"{key}_valve"] = v
                else:
                    raise ValueError(f"{cpath}.mlsv must be open or check_valve")
            else:
                comps[key] = plen
        elif unit.kind == "valve":
            demand = None
            vcfg = (unit.config or {}).get("valve") or {}
            if vcfg.get("type") != "check":
                spec = _get(cond, f"scs.{key}_demand") if unit.group == "scs" else _get(cond, f"valves.{key}.demand")
                default = 1.0 if (unit.group == "scs" and (cond.get("shutdown_cooling_operating"))) else 0.0
                demand = bp.signal(ctx, spec, f"{key}.demand", default=default)
            comps[key] = bp.make_valve(ctx, key, vcfg, ini(key), demand=demand,
                                       m_nominal=scs_nominal if unit.group == "scs" else max(m_unit[key], 1.0))
        elif unit.kind == "pipe":
            box = []
            pending_heat[key] = box
            pcfg = unit.config
            refine = int(cond.get("grid_refinement", 1) or 1)
            if refine != 1:                     # 격자 민감도: 배관 셀 수 × refine (노심·SG 축셀은 고정)
                if refine < 1:
                    raise ValueError(f"{cpath}.grid_refinement must be a positive integer")
                pcfg = dict(unit.config, cells=int(unit.config["cells"]) * refine)
            comps[key] = Piping(pcfg, he, name=key, initial=ini(key), inlet=end(key, "inlet"),
                                outlet=end(key, "outlet"), heat_source=_box_heat(box))
            ctx.inventory.append(comps[key])
        elif unit.kind == "pump":
            if unit.group == "scs":
                comps[key] = bp.make_scs_circulator(ctx, key, ini(key))
            else:
                comps[key] = bp.make_main_circulator(ctx, key, ini(key), m,
                                                     m_dot_set=control_inputs.get('main_circulator.mass_flow'))
            ctx.balance.energy_sources[f"{key}_heat_W"] = (
                lambda t, y, k=key: float(ctx.system().outputs(t, y)[f"{k}.Q_to_helium"]))
        elif unit.kind == "core":
            T_in, T_out = T_guess[key]
            power_cfg = op["reactor"]["power_distribution"]
            declared = _get(cond, "reactor.power_distribution")
            if declared is not None and declared != power_cfg.get("type"):
                raise ValueError(f"{sf}: {cpath}.reactor.power_distribution {declared!r} differs from "
                                 f"{inputs.files['operation']} reactor.power_distribution.type {power_cfg.get('type')!r}")
            n_z = len(geo["core"]["elevation_profile_m"]) - 1
            core_face_K = {}
            for (ukey, side, label), K in k_faces.items():
                if ukey == "core":
                    arr = core_face_K.setdefault(label, np.zeros(n_z + 1))
                    arr[0 if side == "inlet" else -1] += K
            bypass = cond["bypass_model"]
            mode_bp, K_cal = bypass, None
            if bypass == "calibrated_parallel":
                K_cal = cond.get("bypass_K_cal")
                if K_cal is None and not steady:
                    K_cal = ctx.calibrated.get("core.fluid.bypass_K_cal")
                    if K_cal is None:
                        raise ValueError("transient calibrated_parallel bypass needs calibrated['core.fluid.bypass_K_cal']")
                if K_cal is None:
                    mode_bp = "type_I_fixed_fraction"          # 정상: 목표 분율로 K를 보정
            fluid = ParallelChannelCoreFluid(geo, he, initial=dict(m_dot=m, T_inlet=T_in, T_outlet=T_out, p_inlet=p0),
                                             mode_bypass=mode_bp, bypass_K_cal=K_cal, face_K=core_face_K or None)
            solid = UnitCellCoreSolid(geo, sp, helium=he, initial=dict(T=np.linspace(T_in, T_out, n_z)),
                                      outer_link="barrel_riser")
            pw = bp.make_power(ctx, solid, power_override=power)
            coupling = UnitCellCoreCoupling(fluid, solid, make_convection_correlation("mceligot"),
                                            bypass_regions=geo["core"]["channels"]["bypass"]["type_I_fraction"])
            comps[key] = Core(fluid=fluid, solid=solid, power=pw, coupling=coupling)
            parts.update(fluid=fluid, solid=solid, power=pw, coupling=coupling)
            ctx.inventory.append(fluid)
            ctx.steady_sources.append(_CoreParams(fluid, pw, bypass, mode_bp))
            ctx.active["bypass"] = {"model": bypass, "steady_mode": mode_bp, "K_cal": K_cal}
            ctx.balance.energy_sources["core_power_W"] = lambda t, y: float(
                pw.total(t, y, ctx.system().context) if hasattr(pw, "total") else pw.total(t))
            ctx.balance.storage["core_solid_J"] = (solid.heat_capacity, lambda y, c: solid.temperatures(y, c))
            if bypass == "type_I_fixed_fraction":
                ctx.model_assumptions.append("우회 유량 Type I 고정 분율 11 % (R1 Table I.11, calibrated_parallel과 비교용)")
        elif unit.kind == "sg":
            level = _get(cond, "sg_heat_sink.model_level")
            _require_mode_values(cond, "sg_heat_sink.model_level", ("SG-0", "SG-R"), sf, cpath)
            if level == "SG-0":
                _require_mode_values(cond, "sg_heat_sink.mode", ("fixed_temperature_liquid_water",), sf, cpath)
                _require_mode_values(cond, "sg_heat_sink.calibrate", ("overall_U_W_m2K",), sf, cpath)
            if set(cond["sg_heat_sink"].get("nodes") or ()) != set(unit.node_ids):
                raise NotImplementedError(f"{sf}: {cpath}.sg_heat_sink.nodes must include all SG helium cells")
            sg_he = SGHeliumSide(geo, he, initial=ini(key), name="sg.helium", inlet=end(key, "inlet"),
                                 outlet=end(key, "outlet"))
            comps[key] = bp.make_sg(ctx, sg_he, m)
            parts.update(sg_he=sg_he)
            ctx.inventory.append(sg_he)
    parts.update(comps)

    # ---- RPV, RCCS, 열구조체 ------------------------------------------------------------------
    riser = comps[riser_key]
    rpv_mode = cond.get("rpv_model", "single_node")
    rad = geo["core"]["radial_m"]
    r_bo, r_bi = float(rad["core_barrel_outer"]), float(rad["core_barrel_inner"])
    r_ro, r_vi = float(rad["riser_outer"]), float(rad["rpv_inner"])
    if rpv_mode == "single_node":
        rpv = Vessel(geo["rpv"], sp, name="rpv", z_faces=riser.z_faces, initial=dict(T=T_cold - 50.0),
                     links=(("riser_rpv", "to_a"), ("rpv_rccs", "to_a")))
        ctx.balance.storage["rpv_J"] = (rpv.heat_capacity, lambda y, c: np.asarray(c.get(y, rpv.T_key), dtype=float))
    elif rpv_mode == "multi_radial":
        n_r = int(cond.get("rpv_radial_nodes") or 0)
        if n_r < 2:
            raise ModelInputMissing(f"{cpath}.rpv_radial_nodes (≥ 2) for rpv_model multi_radial")
        r_i = 0.5 * float(geo["rpv"]["inner_diameter_m"])
        r_o = 0.5 * float(geo["rpv"]["outer_diameter_m"])
        rpv = HeatStructure({"geometry": "cylinder", "r_inner_m": r_i, "z_faces": list(riser.z_faces),
                             "layers": [{"material": "pressure_vessel", "thickness_m": r_o - r_i, "nodes": n_r}]},
                            sp, name="rpv", initial=dict(T=T_cold - 50.0), inner_links=[("riser_rpv", "to_a")],
                            outer_links=[("rpv_rccs", "to_a")], source="geometry.yaml rpv (multi_radial)")
        rpv.n, rpv.r_o = rpv.n_axial, rpv.r_o
        ctx.balance.storage["rpv_J"] = (rpv.heat_capacity, lambda y, c: rpv.temperatures(y, c))
    else:
        raise ValueError(f"{cpath}.rpv_model must be single_node or multi_radial")
    ctx.active["rpv"] = {"model": rpv_mode, "radial_nodes": 1 if rpv_mode == "single_node" else rpv.n_nodes}
    z_core = np.asarray(geo["core"]["elevation_profile_m"], dtype=float)
    dz_core = np.abs(np.diff(z_core))
    barrel_half = 2 * math.pi * sp.conductivity("alloy_800H") * dz_core / math.log(r_bo / (0.5 * (r_bi + r_bo)))
    barrel_key = parts["solid"]._state_key(("core_barrel",))
    rccs, rccs_link, rccs1 = bp.make_rccs(ctx, rpv)
    solid_T, series = bp.rpv_link_helpers(ctx, rpv, he, r_ro, r_vi, sp.emissivity("alloy_800H"),
                                          sp.emissivity("pressure_vessel"))
    links = [
        SurfaceFluidConvection("barrel_riser", solid_T=lambda y, c: c.get(y, barrel_key), z_solid=z_core,
                               area=2 * math.pi * r_bo * dz_core, pipe=riser, correlation=ctx.corr,
                               series=lambda Ts, Tf, p: barrel_half).link(),
        SurfaceFluidConvection("riser_rpv", solid_T=solid_T, z_solid=rpv.z_faces, area=2 * math.pi * r_ro * rpv.dz,
                               pipe=riser, correlation=ctx.corr, series=series).link(),
        rccs_link,
    ]
    ctx.pipe_heat.setdefault(riser_key, []).extend(["barrel_riser.to_b", "riser_rpv.to_b"])
    parts.update(rpv=rpv, rccs=rccs)
    if rccs1 is None:
        rccs_T = lambda t, y, c, s=rccs: s.sink_temperature(t)  # noqa: E731
    else:
        rccs_T = lambda t, y, c, r=rccs1: float(c.get(y, r.key("T_panel")))  # noqa: E731
    structures = bp.make_heat_structures(ctx, rccs_T)
    hs_comps = []
    for hs, hs_links in structures:
        hs_comps.append(hs)
        links += hs_links
        parts[hs.name] = hs
        if rccs1 is not None:
            for l in hs_links:
                if l.name.endswith("_outer") and any(n == l.name for n, _ in hs.outer_links) and \
                        (geo["heat_structure_models"].get(hs.source.rsplit(".", 1)[-1], {}).get("outer") or {}).get(
                            "radiation_to") == "rccs":
                    ctx.balance.energy_sources.pop(f"{l.name}_W", None)
                    rccs1.extra_link_keys.append(f"{l.name}.to_b")
    sche = None
    if "sche_shell" in comps:
        sche = bp.make_sche(ctx, comps["sche_shell"])
        links.append(sche.link())
        parts["sche"] = sche
    for key, box in pending_heat.items():
        keys = ctx.pipe_heat.get(key, [])
        if keys:
            box.append(_rate_sum(keys))
    if ctx.adiabatic:
        txt = "; ".join(f"{k}: {v['reason']} [{v['basis']}]" for k, v in ctx.adiabatic.items())
        ctx.model_assumptions.append(f"단열 열구조체 — {txt}")

    # ---- 유체 연결과 경계 -----------------------------------------------------------------
    def port(key, side, conn_name):
        unit, comp = units[key], comps[key]
        if unit.has_volume:
            if unit.kind == "valve" and key in ctx.valve_parts and side == "outlet":
                return ctx.valve_parts[key][1].ports()["helium_outlet"]
            return comp.port(conn_name)
        if unit.kind == "core":
            return parts["fluid"].ports()[f"helium_{side}"]
        return comp.ports()[f"helium_{side}"]

    junctions, boundaries = [], []
    if not closed:
        boundaries.append(FixedSystemPressure(_sig_or_const(ctx, cond["outlet_boundary"]["pressure_Pa"],
                                                            "outlet_boundary.pressure_Pa")))
        ctx.model_assumptions.append("개방 영역 p_sys: 출구 압력으로 이완 고정 (τ = 1 s)")
    for key, (plen, v) in ctx.valve_parts.items():
        out_conn = units[key].outlets[0]
        junctions.append(StreamJunction(f"{key}_to_valve", (plen.port(out_conn), v.ports()["helium_inlet"]),
                                        mass_flow_epsilon=1e-2, pressure_scale=1e3, flow_scale=m, enthalpy_scale=5e5))
    for c in conns:
        if c.upstream is not None and c.downstream is not None:
            if units[c.upstream].kind == "core" and isinstance(comps[c.downstream], Plenum):
                core_side, plenum = "outlet", comps[c.downstream]
            elif (units[c.downstream].kind == "core" and isinstance(comps[c.upstream], Plenum)
                  and c.upstream not in ctx.valve_parts):
                core_side, plenum = "inlet", comps[c.upstream]
            else:
                core_side, plenum = None, None
            if plenum is not None:
                fluid = parts["fluid"]
                plenum.set_port_energy_flow(c.name, lambda y, ctx, h, f=fluid, side=core_side:
                                           -f.boundary_energy_flux(y, ctx, side, reference_enthalpy=h),
                                           fluid.boundary_energy_dependencies(core_side))
            junctions.append(StreamJunction(c.name, (port(c.upstream, "outlet", c.name),
                                                     port(c.downstream, "inlet", c.name)),
                                            mass_flow_epsilon=1e-2, pressure_scale=1e3, flow_scale=m,
                                            enthalpy_scale=5e5))
        elif c.upstream is None:
            T_in = _sig_or_const(ctx, cond["inlet_boundary"]["temperature_K"], "inlet_boundary.temperature_K")
            m_in = _sig_or_const(ctx, cond["inlet_boundary"]["mass_flow_kg_s"], "inlet_boundary.mass_flow_kg_s")
            boundaries.append(PortBoundary(f"bc_{c.name}", port(c.downstream, "inlet", c.name), m_dot=m_in,
                                           h_in=lambda t, T=T_in: float(he.enthalpy(p0, T(t)))))
        else:
            T_up = T_guess[c.upstream]
            T_up = T_up[1] if isinstance(T_up, tuple) else T_up
            p_out = _sig_or_const(ctx, cond["outlet_boundary"]["pressure_Pa"], "outlet_boundary.pressure_Pa")
            boundaries.append(PortBoundary(f"bc_{c.name}", port(c.upstream, "outlet", c.name), p=p_out,
                                           h_in=he.enthalpy(p0, T_up)))
    for comp in boundaries:
        if isinstance(comp, PortBoundary):
            ctx.balance.mass_sources[f"{comp.name}_kg_s"] = (
                lambda t, y, b=comp: float(ctx.system().context.get(y, b.port.m_dot)))
            ctx.balance.energy_sources[f"{comp.name}_enthalpy_W"] = (lambda t, y, b=comp: _port_enthalpy_flux(
                ctx.system().context, y, b.port))
    extra_comps = []
    for name, V, node in stagnant:
        pkey = unit_of[node]
        stagnant_volume = bp.make_stagnant(ctx, name, V, p0)
        extra_comps.append(stagnant_volume)
        ctx.inventory.append(stagnant_volume)
        plenum, port_label = comps[pkey], f"stagnant_{name}"
        stagnant_port = stagnant_volume.ports()["helium_port"]
        plenum.set_port_energy_flow(
            port_label,
            lambda y, ctx, h, volume=stagnant_volume: -volume.boundary_energy_flux(y, ctx, reference_enthalpy=h),
            (stagnant_port.m_dot, stagnant_port.h_instream, stagnant_port.h_outflow),
        )
        junctions.append(StreamJunction(f"J_stagnant_{name}", (plenum.port(port_label), stagnant_port),
                                        mass_flow_epsilon=1e-3, pressure_scale=1e3, flow_scale=1.0,
                                        enthalpy_scale=5e5))
    comparison_only = ()
    if not stagnant:
        vols = _get(geo, "flow_network.stagnant_volumes") or {}
        comparison_only = tuple((n, float(v["volume_m3"])) for n, v in vols.items() if v.get("volume_m3") is not None)
    for feature, maker in (("break", bp.make_break), ("relief_valve", bp.make_relief)):
        if cond.get(feature):
            pkey = unit_of[int(cond[feature]["node"])]
            boundaries.append(maker(ctx, comps[pkey].port(feature)))
    if cond.get("water_ingress"):
        pkey = unit_of[int(cond["water_ingress"]["node"])]
        boundaries.append(bp.make_injection(ctx, comps[pkey].port("water_ingress"), _injection_enthalpy(ctx)))
    if k_junctions:
        sources = sorted({a.source for a in inputs.assumptions if a.key.startswith("geometry.junctions.")})
        ctx.model_assumptions.append(f"연결부 K_form {len(k_junctions)}개 적용 ({', '.join(k_junctions)}; 출처 "
                                     f"{', '.join(sources) or inputs.files['geometry']}) — 정·역 대칭 [가정], "
                                     "플레넘–유로 경계 급축소 0.5 / 급확대 1.0에 더함")
    else:
        ctx.model_assumptions.append("연결부 K_form 미보정 (0). 플레넘–유로 경계는 급축소 0.5 / 급확대 1.0")

    controllers = _make_controllers(ctx, comps, parts)
    inertia_comp = None
    if cond.get("fluid_inertia"):
        from system.inertia import attach_inertia

        def flow_guess(key, label):
            if key == "core":
                fl = parts["fluid"]
                return float(fl.m_nominal[[c.label for c in fl.channels].index(label)])
            return float(m_unit.get(key.removesuffix("_valve"), m))
        inertia_comp, edges = attach_inertia(ctx, units, conns, flow_guess)
        ctx.active["fluid_inertia"] = {
            "loops": 0 if inertia_comp is None else len(inertia_comp.refs),
            "edges": [dict(start=e.start, end=e.end, chain=[k if l is None else f"{k}.{l}" for k, l in e.chain],
                           prescribed=e.prescribed, loops=e.loops) for e in edges]}
        ctx.model_assumptions.append("유체 관성: 독립 루프마다 루프 유량 상태 (변 안 면 가속도 동일, 트리 변 관성 없음)")
    components = (boundaries + [comps[k] for k in order]
                  + [v for _, v in ctx.valve_parts.values()] + [rpv] + hs_comps + extra_comps
                  + ([rccs1] if rccs1 is not None else []) + ([sche] if sche is not None else [])
                  + ([inertia_comp] if inertia_comp is not None else []) + controllers)
    composition = None
    if cond.get("water_ingress"):
        composition = _make_composition(ctx, he, boundaries, comps, units, by_name)
        components.append(composition)
    system = SystemAssembly(components, connections=junctions, thermal_links=links,
                            cache_residual_metadata=composition is None)
    if composition is not None:
        system.trial_hooks.append(he.bind)
    ctx._system = system
    built = BuiltSystem(system=system, inputs=inputs, mode=mode, parts=parts, inventory=tuple(ctx.inventory),
                        flow_order=tuple(order),
                        connections=tuple((c.name, c.upstream, c.downstream, c.junctions) for c in conns),
                        model_assumptions=tuple(ctx.model_assumptions),
                        p_sys_owner=owner if closed else boundaries[0].name, replaced_residual_id=replaced,
                        assumptions_used=_selected_assumptions(inputs, units, k_junctions, ctx.actions),
                        k_form={j: float(geo["junctions"][j]["K_form"]) for j in k_junctions},
                        signals=ctx.signals, actions=dict(ctx.actions), balance=ctx.balance,
                        steady_sources=tuple(ctx.steady_sources), active_models=ctx.active,
                        adiabatic=dict(ctx.adiabatic), exclusions=tuple(dict.fromkeys(ctx.exclusions)),
                        comparison_only_inventory=comparison_only)
    validate_built(built, junctions + boundaries)
    return built


ACTUATORS = {"speed": ("speed_schedule", "circulator.speed_signal"),
             "drive": ("drive_signal", "circulator.drive_signal"),
             "flow": ("m_dot_set", "circulator.mass_flow_signal"),
             "demand": ("demand", None)}


def _make_controllers(ctx, comps, parts):
    """conditions.<c>.controllers → PIController. 구동기 신호를 제어기 출력(StateSignal)으로 바꾼다.

    충돌 방지: 같은 구동기에 제어기 둘, 또는 시나리오가 시간 신호를 준 구동기에 제어기를 걸면 오류.
    """
    from system.control import PIController
    specs = ctx.cond.get("controllers") or []
    out, used = [], {}
    for i, c in enumerate(specs):
        name = c.get("name", f"controller{i}")
        act = c.get("actuator", "")
        comp_name, _, kind = act.rpartition(".")
        if kind not in ACTUATORS:
            raise ValueError(f"{ctx.where}.controllers[{i}].actuator {act!r}: use <component>.(speed|drive|flow|demand)")
        target = parts.get(comp_name) or comps.get(comp_name)
        attr, sched_key = ACTUATORS[kind]
        if target is None or not hasattr(target, attr):
            raise ValueError(f"{ctx.where}.controllers[{i}]: actuator {act!r} not found")
        if act in used:
            raise ValueError(f"controller conflict: {act} is driven by {used[act]} and {name}")
        if comp_name == "main_circulator" and sched_key and _get(ctx.cond, sched_key) is not None:
            raise ValueError(f"controller conflict: {act} has a scheduled signal ({sched_key}) and controller {name}")
        if kind == "demand" and (_get(ctx.cond, f"scs.{comp_name}_demand") is not None
                                 or _get(ctx.cond, f"valves.{comp_name}.demand") is not None):
            raise ValueError(f"controller conflict: {act} has a scheduled demand and controller {name}")
        used[act] = name
        m = c.get("measured") or {}
        sp = c.get("setpoint")
        hold = None
        if isinstance(sp, dict) and sp.get("type") == "hold_initial":
            sp = sp.get("offset", 0.0)
            hold = 0.0 if ctx.steady else ctx.calibrated.get(f"{name}.measured0")
            if hold is None:
                raise ValueError(f"controller {name}: transient hold_initial needs the steady measured value")
        old = getattr(target, attr)
        bias = c.get("bias")
        if bias is None:
            bias = float(old(0.0)) if callable(old) else float(old)
        ctl = PIController(name, measured_key=m.get("state"), index=m.get("index"), transform=m.get("transform", "none"),
                           properties=ctx.he, setpoint=bp.signal(ctx, sp, f"{name}.setpoint"), kp=c.get("kp"),
                           ki=c.get("ki"), bias=float(bias), u_min=c.get("u_min"), u_max=c.get("u_max"),
                           rate_limit=c.get("rate_limit_per_s"), tau_s=c.get("tau_s"),
                           direction=c.get("direction", "direct"), steady=ctx.steady, hold_initial=hold)
        setattr(target, attr, ctl.output)
        ctx.steady_sources.append(ctl)
        ctx.active[name] = {"actuator": act, **ctl.describe()}
        out.append(ctl)
    return out


def _make_composition(ctx, he, boundaries, comps, units, by_name):
    """물 유입: 전역 조성 Component, 주입 성분 원천, (선택) 흑연–증기 반응의 질량·에너지 항."""
    from models.boundary import InjectionBoundary
    from system.composition import TRACKED, GraphiteSteamReaction, PrimaryComposition
    wi = ctx.cond["water_ingress"]
    inj = next(b for b in boundaries if isinstance(b, InjectionBoundary))
    comp_vec = np.array([float(inj.composition.get(k, 0.0)) for k in TRACKED])
    sources = {"injection": lambda t, y, c: comp_vec * float(c.get(y, inj.port.m_dot))}
    rx = wi.get("reaction")
    if rx:
        reaction_model = rx.get("model", "power_law")
        if reaction_model == "langmuir_hinshelwood":
            from system.composition import LangmuirHinshelwoodReaction
            if rx.get("mass_basis") != "fuel_block_graphite":
                raise ValueError("LH reaction.mass_basis must be fuel_block_graphite (heated graphite web only)")
            density = rx.get("graphite_density_kg_m3")
            if density is None or not math.isfinite(float(density)) or float(density) <= 0:
                raise ValueError("LH graphite_density_kg_m3 must be finite and positive")
            mass = sum(float(col.V_block[col.fuel].sum()) for col in ctx.parts["solid"].columns) * float(density)
            reaction = LangmuirHinshelwoodReaction(he, ctx.parts["power"], coefficients=rx, graphite_mass_kg=mass)
            ctx.model_assumptions.append("H-451 LH: 가열 연료블록 흑연 질량 고정, 전역 균일 조성·대표온도, Fb/Fc 상수; "
                                         "확산 제한·흑연 소모·고온/고압 BLH 보정 제외")
        elif reaction_model == "power_law":
            reaction = GraphiteSteamReaction(he, ctx.parts["power"], k0=rx.get("k0_mol_m2_s_Pa_n"),
                                             Ea_J_mol=rx.get("activation_energy_J_mol"), order=rx.get("pressure_order"),
                                             area_m2=rx.get("effective_area_m2"))
        else:
            raise ValueError(f"unknown water_ingress.reaction.model {reaction_model!r}")
        sources["reaction"] = reaction.species_source
        lp_key = by_name[units["core"].outlets[0]].downstream
        plen = ctx.plenum_of(lp_key)
        plen.mass_source = reaction.carbon_mass_rate
        power_shape = ctx.parts["power"].shape
        solid = ctx.parts["solid"]
        shape = np.zeros(solid.grid_size)
        for column in solid.columns:
            fs, bs = solid.slices[(column.label, "fuel")], solid.slices[(column.label, "block")]
            indices = np.arange(bs.start, bs.stop)[column.fuel]
            shape[indices] = power_shape[fs]
        shape /= shape.sum()

        def solid_sink(t, y, c):
            h_lp = float(c.get(y, plen.key("h_he")))
            Q = reaction.heat_from_solid(t, y, c) + reaction.carbon_mass_rate(t, y, c) * h_lp
            return -Q * shape
        comps["core"].solid_sources.append(solid_sink)
        ctx.balance.mass_sources["reaction_carbon_kg_s"] = lambda t, y: reaction.carbon_mass_rate(
            t, y, ctx.system().context)
        # The storage diagnostic contains sensible energy only. Reaction heat
        # transferred into chemical energy must therefore be an explicit sink.
        ctx.balance.energy_sources["reaction_chemical_energy_W"] = lambda t, y: -reaction.heat_from_solid(
            t, y, ctx.system().context)
        ctx.active["graphite_steam_reaction"] = dict(rx, model=reaction_model)
        if reaction_model == "langmuir_hinshelwood":
            ctx.active["graphite_steam_reaction"]["effective_graphite_mass_kg"] = reaction.graphite_mass_kg
        ctx.parts["reaction"] = reaction
    comp = PrimaryComposition(he, inventory_fn=lambda t, y, c: total_helium_inventory(ctx.inventory, t, y, c),
                              sources=sources, steady=ctx.steady)
    ctx.parts["composition"] = comp
    from models.plenum.stagnant import StagnantVolume
    for volume in ctx.inventory:
        if isinstance(volume, StagnantVolume):
            volume.composition_rates = comp.rates
    ctx.active["composition"] = {"model": "global_well_mixed", "species": ["He", *TRACKED],
                                 "dilute_limit": he.dilute_limit, "species_data": he.source}
    ctx.model_assumptions.append("물 유입: 전역 균일 조성 근사 (국부 조성 차이 무시, 현열 엔탈피, He 수송 물성)")
    return comp


class _CoreParams:
    """노심 정상 보정값: 반응도 기준온도, 우회 K_cal."""

    name = "core"

    def __init__(self, fluid, power, bypass, steady_mode):
        self.fluid, self.power, self.bypass, self.steady_mode = fluid, power, bypass, steady_mode

    def steady_parameters(self, y, context):
        out = {}
        if getattr(self.power, "has_kinetics", False):
            out["power.reference"] = self.power.critical_reference(y, context)
        if self.bypass == "calibrated_parallel" and self.steady_mode == "type_I_fixed_fraction":
            out["fluid.bypass_K_cal"] = self.fluid.bypass_K_calibration(0.0, y, context)
        return out


def steady_parameters(built: BuiltSystem, y) -> dict:
    """정상 계의 보정 미지수·기준값 → 과도 build_system(calibrated=...) 입력."""
    ctx = built.system.context
    out = {}
    for src in built.steady_sources:
        for k, v in src.steady_parameters(y, ctx).items():
            out[f"{src.name}.{k}"] = v
    return out


def _signal0(spec):
    """상수 또는 신호 dict의 t = 0 값."""
    from system.signals import make_signal
    return make_signal(spec)(0.0)


def _sig_or_const(ctx, spec, name):
    from system.signals import make_signal
    sig = make_signal(spec, f"{ctx.where}.{name}")
    if name not in ctx.signals.signals:
        ctx.signals.add(name, sig)
    return sig


def _plenum_ref_z(cfg):
    if cfg.get("z_bottom_m") is not None and cfg.get("z_top_m") is not None:
        return 0.5 * (float(cfg["z_bottom_m"]) + float(cfg["z_top_m"]))
    return 0.5 * (float(cfg["z_inlet_m"]) + float(cfg["z_outlet_m"]))


def _port_z(inputs, units, conn, key, side):
    """플레넘 key에서 연결 conn의 포트 고도. 다른 그룹(SCS)과의 연결은 연결부 z_from_m/z_to_m."""
    unit = units[key]
    other = conn.upstream if side == "in" else conn.downstream
    j = inputs.geometry["junctions"][conn.junctions[0]]
    zkey = "z_to_m" if side == "in" else "z_from_m"
    if j.get(zkey) is not None:
        return float(j[zkey])
    if other is not None and units[other].group != unit.group:
        raise ModelInputMissing(f"geometry.yaml junctions.{conn.junctions[0]}.{zkey} (multi-port plenum elevation)")
    return float(unit.config["z_inlet_m" if side == "in" else "z_outlet_m"])


def _deferred_heat(table, key):
    def heat(t, y, context):
        keys = table.get(key) or []
        if not keys:
            return 0.0
        return float(sum(float(np.sum(context.heat_rates[k])) for k in keys))
    return heat


def _box_heat(box):
    def heat(t, y, context, pipe):
        if not box:
            return np.zeros(pipe.n)
        return np.asarray(box[0](t, y, context), dtype=float)
    return heat


def _port_enthalpy_flux(context, y, port):
    m = float(context.get(y, port.m_dot))
    h = float(context.get(y, port.h_instream if m >= 0 else port.h_outflow))
    return m * h


def _injection_enthalpy(ctx):
    mix = getattr(ctx.he, "species_enthalpy", None)
    if mix is None:
        raise ModelInputMissing("water ingress needs the He–steam mixture property provider "
                                "(system/composition.py, conditions.<c>.water_ingress)")
    return lambda T: mix("H2O", T)


# =====================================================================
# 조립 후 검사
# =====================================================================
def validate_built(built: BuiltSystem, connection_objects=()):
    """p_sys 단일 소유, 정상 조건 설정 ID, 미연결 유체 포트를 검사한다 (SystemAssembly 검사에 더해)."""
    system = built.system
    reg = system.registry
    p_names = [n for n in reg.names if n == "p_sys"]
    if len(p_names) != 1:
        raise ValueError(f"p_sys must be registered exactly once (got {len(p_names)})")
    spec = reg.spec("p_sys")
    if spec.kind != "differential" or spec.owner != "primary_loop":
        raise ValueError(f"p_sys must be differential with owner 'primary_loop' (got {spec.kind}, {spec.owner})")
    ids = system.residual_ids()
    closures = [i for i in ids if i.endswith((".steady_pressure_closure", ".steady_inventory_closure"))]
    expected = 1 if built.replaced_residual_id else 0
    if len(closures) != expected:
        raise ValueError(f"expected {expected} steady closure residual(s), got {closures}")
    if built.replaced_residual_id and built.replaced_residual_id in ids:
        raise ValueError(f"{built.replaced_residual_id} must be replaced in the steady system")
    if built.p_sys_owner in built.parts and not built.replaced_residual_id and f"{built.p_sys_owner}.mass" not in ids:
        raise ValueError(f"transient system must keep {built.p_sys_owner}.mass")
    used = {}
    for obj in connection_objects:
        if hasattr(obj, "connected_ports"):
            ports = obj.connected_ports()
        elif isinstance(obj, StreamJunction):
            ports = obj.ports
        else:
            continue
        for p in ports:
            k = reg.resolve(p.m_dot)
            if k in used:
                raise ValueError(f"fluid port {p.m_dot} is connected twice")
            used[k] = obj.name
    for comp in system.components:
        for pname, p in comp.ports().items():
            if isinstance(p, FluidStreamPort) and reg.resolve(p.m_dot) not in used:
                raise ValueError(f"fluid port {comp.name}.{pname} ({p.m_dot}) is not connected")
