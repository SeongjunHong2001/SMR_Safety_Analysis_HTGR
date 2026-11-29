"""Extract the current S0 model for the Excel atlas, without solving or changing inputs.

Usage: python -B scripts/export_model.py
       node scripts/render_model_workbook.mjs
The JSON includes source hashes; regenerate both files after model changes.
"""
from __future__ import annotations

import argparse
import ast
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import inspect
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.model_equations import EQUATIONS
from system.builder import load_inputs, build_system, _units, MODELED_HEAT_STRUCTURES
from models.vessel.vessel import axial_overlap_matrix
from models.core.solid import RINGS
from system.simulation import _output_unit

DEFAULT = ROOT / "outputs/model_atlas/model_atlas.json"
PHASES = (("steady", "정상"), ("transient", "과도"))
NODE_FOR = {"average": "200", "hot": "210", "bypass": "220"}
RING_HS = {"inner_reflector": "HS-03", "outer_reflector": "HS-04", "permanent_reflector": "HS-05", "core_barrel": "HS-06"}


def scalar(value):
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    return value


def text(value):
    return json.dumps(value, ensure_ascii=False, default=scalar) if isinstance(value, (list, tuple, dict)) else value


def source(obj):
    try:
        return f"{Path(inspect.getsourcefile(obj)).relative_to(ROOT).as_posix()}:{inspect.getsourcelines(obj)[1]}"
    except (TypeError, ValueError):
        return ""


def code_ref(ref):
    file, _, symbol = ref.partition("::")
    content = (ROOT / file).read_text(encoding="utf-8")
    if not symbol:
        return file
    tree = ast.parse(content)
    parts = symbol.split(".")
    nodes = tree.body
    for name in parts:
        found = next((n for n in nodes if isinstance(n, (ast.ClassDef, ast.FunctionDef)) and n.name == name), None)
        if found is None:
            raise ValueError(f"Equation source missing: {ref}")
        nodes = found.body
    return f"{file}:{found.lineno}"


def walk(value, prefix=""):
    if isinstance(value, dict):
        for key, item in value.items():
            yield from walk(item, f"{prefix}.{key}" if prefix else str(key))
    elif isinstance(value, list):
        for i, item in enumerate(value):
            yield from walk(item, f"{prefix}[{i}]")
    else:
        yield prefix, value


def unit_of(key):
    for suffix, unit in [("kg_m3", "kg/m³"), ("J_kgK", "J/(kg·K)"), ("W_m2K", "W/(m²·K)"),
                         ("W_mK", "W/(m·K)"), ("kg_s", "kg/s"), ("rad_s", "rad/s"),
                         ("Pa_s", "Pa·s"), ("_m3", "m³"), ("_m2", "m²"), ("_Pa", "Pa"),
                         ("_K", "K"), ("_W", "W"), ("_kg", "kg"), ("_m", "m"), ("_s", "s")]:
        if suffix in key.split(".")[-1].split("[")[0]:
            return unit
    return "—"


def build_dataset():
    geo = yaml.safe_load((ROOT / "config/geometry.yaml").read_text(encoding="utf-8"))
    specs, grid, variables, formulas, connections, checks = [], [], [], [], [], []
    by_node, grid_by_state, solid_order = {}, {}, []
    catalog = {row[0]: row for row in EQUATIONS}
    for eid, title, expression, unit, inputs, implementation, note in EQUATIONS:
        formulas.append(dict(record_type="공통식", ID=eid, name=title, expression=expression, unit=unit,
                             condition="공통", phase="공통", target="—", state_refs=inputs,
                             note=note, source=code_ref(implementation)))

    def add_node(nid, name, category, instance, cfg, path, model=""):
        nid = str(nid)
        assert nid not in by_node
        item = dict(ID=nid, name=name, kind=category, instance=instance, model=model,
                    core_benchmark="영역 밖", system_loop="영역 밖", cell_count=0,
                    geometry=text(cfg), config=path)
        specs.append(item)
        by_node[nid] = item
        return item

    for name, cfg in geo["flow_network"]["nodes"].items():
        add_node(cfg["node_id"], cfg.get("name", name), "유체", name, cfg,
                 f"config/geometry.yaml::flow_network.nodes.{name}", cfg["type"])
    for name, cfg in geo["core"]["channels"].items():
        add_node(cfg["node_id"], f"노심 {name}", "유체", f"core.fluid.{name}", cfg,
                 f"config/geometry.yaml::core.channels.{name}", "병렬 1D FVM")
    hs = geo["heat_exchanger"]["helium_side"]
    for label, index in [("FSH", "fsh_node_id"), ("EES", "ees_node_id")]:
        add_node(hs[index], f"SG {label}", "유체", "sg.helium", hs,
                 "config/geometry.yaml::heat_exchanger.helium_side", "SG-0 He 1D FVM")
    add_node(geo["heat_exchanger"]["secondary_side"]["node_id"], "SG 물 heat sink", "열경계", "sg.secondary",
             geo["heat_exchanger"]["secondary_side"], "config/geometry.yaml::heat_exchanger.secondary_side", "SG-0 고정 온도")
    for group in ("scs", "boundaries"):
        values = geo[group]["nodes"] if group == "scs" else geo[group]
        for name, cfg in values.items():
            add_node(cfg["node_id"], cfg.get("name", name), "SCS" if group == "scs" else "경계", name, cfg,
                     f"config/geometry.yaml::{group}.{'nodes.' if group == 'scs' else ''}{name}", "S0 미사용")
    for hid, cfg in geo["heat_structures"].items():
        add_node(hid, cfg["name"], "고체", "rpv" if hid == "HS-07" else "core.solid" if hid in MODELED_HEAT_STRUCTURES else "—",
                 cfg, f"config/geometry.yaml::heat_structures.{hid}", "열구조체")
    add_node("GLOBAL", "공유 열역학 기준압", "전역", "p_sys", {}, "system/builder.py", "단일 differential 상태")

    def put_grid(gid, nid, instance, kind, i, z0=None, z1=None, volume=None, area=None, diameter=None,
                 material="", state="", r0=None, r1=None, region="", note=""):
        row = dict(ID=gid, node=nid, instance=instance, kind=kind, index=i,
                   z_from_m=z0, z_to_m=z1, volume_m3=volume, area_m2=area, Dh_m=diameter,
                   r_inner_m=r0, r_outer_m=r1, material=material, region=region, state=state, note=note)
        grid.append(row)
        if state:
            assert state not in grid_by_state, state
            grid_by_state[state] = row
        return row

    built_cases = {}
    for case in ("core_benchmark", "system_loop"):
        args = ["config/calibration/s0_pressure_loss_K.yaml"] if case == "system_loop" else []
        inputs = load_inputs("steady_state", case, assumptions=args)
        steady = build_system(inputs)
        # Only structural assembly. This U is an initial estimate, not a solved/calibrated result.
        u = steady.parts["sink"].U0 if "sink" in steady.parts else None
        transient = build_system(inputs, mode="transient", U_sg=u)
        built_cases[case] = [("정상", steady), ("과도", transient)]
        units, unit_of_node = _units(inputs)
        for nid in inputs.condition["domain"]["nodes"]:
            by_node[str(nid)][case] = "계산"
        for hid in inputs.condition["domain"]["heat_structures"]:
            by_node[hid][case] = "계산" if hid in MODELED_HEAT_STRUCTURES else "단열·미구현"
        by_node["GLOBAL"][case] = "계산"
        by_node["930"][case] = "고정 온도"
        if case == "system_loop":
            by_node["500"][case] = "고정 온도"

    loop = built_cases["system_loop"][0][1]
    fluid = loop.parts["fluid"]
    solid = loop.parts["solid"]
    zc = np.asarray(geo["core"]["elevation_profile_m"])
    # Fluid cells and staggered faces, expanded once for the union of both domains.
    paths = []
    for channel in fluid.channels:
        paths.append((f"core.fluid.{channel.label}", channel, NODE_FOR[channel.label], zc))
    for key in loop.flow_order:
        comp = loop.parts[key]
        if type(comp).__name__ == "Piping":
            paths.append((comp.name, comp, str(comp.config.get("node_id")), comp.z_faces))
        elif key == "sg":
            pipe = loop.parts["sg_he"].pipe
            paths.append((pipe.name, pipe, "310/320", pipe.z_faces))
        elif type(comp).__name__ == "Plenum":
            nid = str(comp.config["node_id"])
            put_grid(f"{nid}:C0", nid, comp.name, "유체 셀", 0,
                     comp.config.get("z_bottom_m"), comp.config.get("z_top_m"), comp.V,
                     material="helium", state=f"{comp.name}.h_he", note="0D 혼합·유체 체적 1회 계상")
    for prefix, obj, node, z in paths:
        for i in range(obj.n):
            nid = ("310" if i == 0 else "320") if node == "310/320" else node
            put_grid(f"{prefix}:C{i}", nid, prefix, "유체 셀", i, z[i], z[i+1], obj.V[i], obj.A[i], obj.D_h[i],
                     "helium", f"{prefix}.h_he[{i}]", region=geo["core"]["cell_region"][i] if prefix.startswith("core") else "")
        for i in range(obj.n + 1):
            nid = ("310" if i == 0 else "320" if i > 1 else "310/320") if node == "310/320" else node
            put_grid(f"{prefix}:F{i}", nid, prefix, "유량 면", i, z[i], z[i],
                     state=f"{prefix}.m_dot_fluid_face[{i}]", note="면은 체적·축열 없음")

    for group, sl in solid.slices.items():
        key = solid._state_key(group)
        if len(group) == 2:
            label, kind = group
            col = solid.column(label)
            axes = np.flatnonzero(col.fuel) if kind == "fuel" else np.arange(solid.n)
            volumes = col.V_fuel if kind == "fuel" else col.V_block
            mats = ["fuel_compact"] * len(axes) if kind == "fuel" else col.material
            nid = "HS-01" if label == "average" else "HS-02"
            r0 = r1 = None
        else:
            label, kind = group[0], "ring"
            axes = np.arange(solid.n)
            r0, r1 = solid.ring_bounds[label]
            volumes = math.pi * (r1*r1-r0*r0) * solid.dz
            mats = [dict(RINGS)[label]] * solid.n
            nid = RING_HS[label]
        for i, axis in enumerate(axes):
            gid = f"{key}[{i}]"
            solid_order.append(gid)
            note = "블록 비연료 층은 HS-08 재료 영역도 포함" if len(group) == 2 and kind == "block" else ""
            record = put_grid(gid, nid, key.rsplit(".", 1)[0], "고체 셀", int(axis), zc[axis], zc[axis+1], volumes[i],
                     material=mats[i], state=gid, r0=r0, r1=r1, region=geo["core"]["cell_region"][axis], note=note)
            if len(group)==2 and kind=='block' and not col.fuel[axis]: record['related_node']='HS-08'
    rpv = loop.parts["rpv"]
    for i in range(rpv.n):
        put_grid(f"rpv:C{i}", "HS-07", "rpv", "고체 셀", i, rpv.z_faces[i], rpv.z_faces[i+1],
                 math.pi*(rpv.r_o**2-rpv.r_i**2)*rpv.dz[i], material="pressure_vessel", state=f"rpv.T[{i}]",
                 r0=rpv.r_i, r1=rpv.r_o, note="내·외면 온도 동일; 반경 1노드")

    for n in specs:
        n["cell_count"] = sum(g["node"] == n["ID"] and g["kind"] != "유량 면" for g in grid)
    by_node["HS-08"]["model"] = "HS-01/02 비연료 층에 포함; 별도 상태 없음"
    by_node["100"]["model"] = "유량 지정; 체적 없는 순환기"
    by_node["350"]["model"] = "열린 MLSV → 무손실 Plenum; 체크밸브 미구현"
    by_node["930"]["model"] = "RCCS-0 고정 303.15 K; 공기 순환 없음"
    by_node['HS-12']['model'] = '전열관 축열 미구현; SG-0은 무축열 벽 사용'
    korean_names = {'100':'주순환기','110':'순환기 토출 플레넘','120':'저온 환형 덕트',
                    '130':'RPV 입구 플레넘','140':'상승 유로(riser)','150':'상부 플레넘',
                    '230':'하부 플레넘','240':'고온 덕트','300':'SG 입구 플레넘',
                    '330':'SG 출구 플레넘','340':'SG 환형 상승부','350':'순환기 입구·MLSV',
                    '400':'SCS 열교환기 He 측','410':'SCS 순환기','420':'SLSV',
                    '900':'급수 경계','910':'주증기 경계','920':'SCS 냉각수 경계','930':'RCCS 경계'}
    for nid, name in korean_names.items(): by_node[nid]['name']=name

    def locate(key):
        if key in grid_by_state:
            return grid_by_state[key]["node"], grid_by_state[key]["ID"]
        base = key.split("[")[0]
        if base.endswith(".p_fluid_cell"):
            return locate(key.replace(".p_fluid_cell", ".h_he"))
        if key.startswith("core.solid."):
            group = key.split(".")[2]
            return RING_HS.get(group, "HS-01" if group == "average" else "HS-02"), ""
        if key.startswith("core.fluid."):
            return NODE_FOR.get(key.split(".")[2], "200/210/220"), ""
        if key.startswith("sg.helium"):
            return "310/320", ""
        if key.startswith("sg.secondary"):
            return "500", ""
        if key.startswith("rpv"):
            return "HS-07", ""
        if key == "p_sys" or key.startswith("bc_p_sys"):
            return "GLOBAL", ""
        for name, cfg in geo["flow_network"]["nodes"].items():
            if key.startswith(name + "."):
                return str(cfg["node_id"]), ""
        if key.startswith("bc_J03"):
            return "130", ""
        if key.startswith("bc_J12"):
            return "230", ""
        return "GLOBAL", ""

    def edge(eid, kind, a, b, equation, note="", case="공통", mode="공통", state_a="", state_b="", value=None, src=""):
        connections.append(dict(ID=eid, kind=kind, condition=case, phase=mode, from_id=a, to_id=b,
                                equation_id=equation, state_a=state_a, state_b=state_b, coefficient=value, note=note, source=src))

    # Original junctions with condition-specific assembly status and face K location.
    for case, builds in built_cases.items():
        b = builds[0][1]
        active = set(b.inputs.condition["domain"]["nodes"])
        closed = set(b.inputs.condition["domain"]["closed_junctions"])
        grouped = {j: c[0] for c in b.connections for j in c[3]}
        boundary_equations = {c[0]: ('BC_M;BC_H' if c[1] is None else 'BC_P;BC_H')
                              for c in b.connections if c[1] is None or c[2] is None}
        for jid, cfg in geo["junctions"].items():
            status = "닫힘" if jid in closed else "접속 " + grouped[jid] if jid in grouped else "장치 내부" if cfg["from"] in active and cfg["to"] in active else "영역 밖"
            equation = boundary_equations.get(grouped.get(jid), 'J_P;J_M;J_H') if jid in grouped else 'MOM' if status=='장치 내부' else '—'
            if grouped.get(jid) in boundary_equations: status='경계 bc_'+grouped[jid]
            edge(jid, "설계 연결", str(cfg["from"]), str(cfg["to"]), equation,
                 status + "; 기준 유동방향. 역류 허용", case, value=b.k_form.get(jid), src=f"config/geometry.yaml::junctions.{jid}")
        for junction in b.system.connections:
            ports = junction.ports
            edge(junction.name, "코드 포트 접속", locate(ports[0].p)[0], locate(ports[1].p)[0], "J_P;J_M;J_H",
                 "동일 medium; ε=0.01 kg/s; 포트 유입 양수", case,
                 state_a=text(vars(ports[0])), state_b=text(vars(ports[1])), src=source(type(junction)))
        for comp in b.system.components:
            if type(comp).__name__ == "PortBoundary":
                edge(comp.name, "개방 유체 경계", "외부", locate(comp.port.p)[0], "BC_M;BC_H" if comp.m_dot is not None else "BC_P;BC_H",
                     "지정 유량 또는 압력 + 유입 enthalpy", case, state_b=text(vars(comp.port)), src=source(type(comp)))

    # Intra-channel face topology (includes boundary ports) and solid conduction graph.
    for prefix, obj, node, z in paths:
        for i in range(obj.n + 1):
            a = f"{prefix}:C{i-1}" if i else f"{prefix}.helium_inlet"
            b = f"{prefix}:C{i}" if i < obj.n else f"{prefix}.helium_outlet"
            if prefix.startswith("core.fluid"):
                a = a.replace(prefix + ".helium_inlet", "core.fluid.helium_inlet")
                b = b.replace(prefix + ".helium_outlet", "core.fluid.helium_outlet")
            edge(f"{prefix}:F{i}", "유체 내부", a, b, "MASS;ENERGY;MOM;UPWIND",
                 "면 유량은 배열 순방향 양수", state_a=f"{prefix}.m_dot_fluid_face[{i}]", src="physics/flow.py")
    T = solid.temperatures(loop.system.registry.initial_state(), loop.system.context)
    p = float(loop.system.context.get(loop.system.registry.initial_state(), "p_sys"))
    I, J, G = solid._edges(T, p)
    for k, (i, j) in enumerate(zip(I, J)):
        equation = 'UNITCELL' if '.T_fuel' in solid_order[i] else 'RING_GAP' if 'permanent_reflector' in solid_order[i] and 'core_barrel' in solid_order[j] else 'COND'
        edge(f"solid:{k}", "고체 내부 열전달", solid_order[i], solid_order[j], equation,
             "Q=G(T_a−T_b); G는 현재 온도·물성으로 평가", state_a=solid_order[i], state_b=solid_order[j], src="models/core/solid.py::_edges")
    for col in solid.columns:
        block = solid._state_key((col.label, "block"))
        for i in range(solid.n):
            edge(f"core_Q:{col.label}:{i}", "노심 대류", f"{block}[{i}]", f"core.fluid.{col.label}:C{i}", "CORE_Q;NU",
                 "고체에서 유체로 Q 양수", state_a=f"{block}[{i}]", state_b=f"core.fluid.{col.label}.h_he[{i}]", src="models/core/coupling.py")
    for target, share in loop.parts["coupling"].bypass_shares:
        key = solid._state_key(target)
        for i in range(solid.n):
            edge(f"bypass_Q:{key}:{i}", "우회 대류", f"{key}[{i}]", f"core.fluid.bypass:C{i}", "BP_Q;NU",
                 "젖은 면적 배분 분율", state_a=f"{key}[{i}]", state_b=f"core.fluid.bypass.h_he[{i}]", value=share, src="models/core/coupling.py")
    riser = loop.parts["riser"]
    for name, zs, keys in [("barrel_riser", zc, [f"core.solid.core_barrel.T[{i}]" for i in range(solid.n)]),
                            ("riser_rpv", rpv.z_faces, [f"rpv.T[{i}]" for i in range(rpv.n)])]:
        W = axial_overlap_matrix(zs, riser.z_faces)
        for i, j in zip(*np.nonzero(W)):
            edge(f"{name}:{i}:{j}", "축격자 열 매핑", keys[i], f"riser:C{j}", "MAP_Q;NU",
                 "W=겹침길이/고체셀길이; 실제 Q는 행 전체의 혼합온도로 계산", state_a=keys[i], state_b=f"riser.h_he[{j}]", value=W[i,j], src="models/vessel/vessel.py::axial_overlap_matrix")
        for i, row in enumerate(W):
            assert np.isclose(row.sum(), 1), (name, i)
    for i in range(rpv.n):
        edge(f"rccs:{i}", "RCCS 열경계", f"rpv:C{i}", "930", "RCCS_Q", "RPV −Q, RCCS +ΣQ; 고정 303.15 K",
             state_a=f"rpv.T[{i}]", state_b="T_sink", src="models/rccs/rccs.py")
    for i in range(rpv.n-1):
        edge(f"rpv_axial:{i}", "RPV 축전도", f"rpv:C{i}", f"rpv:C{i+1}", "COND", state_a=f"rpv.T[{i}]", state_b=f"rpv.T[{i+1}]", src="models/vessel/vessel.py::Vessel.conduction_net")
    for i in range(loop.parts["sg_he"].n):
        edge(f"sg_Q:{i}", "SG 열경계", f"sg.helium:C{i}", "500", "SG_Q", "He −Q → 무축열 벽 → 고정 수온 +Q", "system_loop",
             state_a=f"sg.helium.h_he[{i}]", state_b="sg.secondary.T_water", src="models/heat_exchanger/coupling.py")
    for hid, cfg in geo["heat_structures"].items():
        edge(hid, "설계 열구조체", str(cfg.get("inner")), str(cfg.get("outer")), "—",
             by_node[hid]["model"] + "; 상세 상태는 노드 시트", src=f"config/geometry.yaml::heat_structures.{hid}")

    thermal_neighbors = defaultdict(set)
    for c in connections:
        if c["kind"] in ("고체 내부 열전달", "노심 대류", "우회 대류", "축격자 열 매핑", "RPV 축전도"):
            if c["state_a"] and c["state_b"]:
                thermal_neighbors[c["state_a"]].add(c["state_b"])
                thermal_neighbors[c["state_b"]].add(c["state_a"])

    def template(rid, obj):
        cls = type(obj).__name__
        if cls == "StreamJunction":
            return "J_P" if ".pressure[" in rid else "J_M" if rid.endswith(".mass") else "J_H"
        if cls == "FixedSystemPressure": return "BC_PSYS"
        if cls == "PortBoundary":
            return "BC_M" if rid.endswith("mass_flow") else "BC_P" if rid.endswith(".pressure") else "BC_H"
        if rid.startswith("core.solid."): return "SOLID"
        if rid.startswith("rpv."): return "RPV"
        if rid.endswith("U_calibration"): return "SG_U"
        if rid.endswith("steady_pressure_closure"): return "CLOSE"
        if rid.endswith("pressure_reference"): return "PREF"
        if rid.endswith("type_I_fraction"): return "BYPASS"
        if cls == "Compressor":
            return "COMP_FLOW" if rid.endswith("prescribed_flow") else "COMP_M" if rid.endswith(".mass") else "COMP_P" if rid.endswith(".momentum") else "COMP_H"
        if cls == "Plenum":
            return "PL_M" if rid.endswith(".mass") else "PL_E" if rid.endswith(".energy") else "PL_P" if rid.endswith(".pressure") else "PL_H"
        if ".mass[" in rid: return "MASS"
        if ".energy[" in rid: return "ENERGY"
        if ".momentum[" in rid: return "MOM"
        if rid.endswith(".flow") or rid.endswith(".flow_sum"): return "PORT_M"
        if rid.endswith("outflow_enthalpy"): return "CORE_H" if rid.startswith("core.") else "PORT_H"
        raise ValueError(f"No equation description for {rid}")

    counts = []
    for case, builds in built_cases.items():
        for phase, b in builds:
            system, reg = b.system, b.system.registry
            initial = reg.initial_state()
            full_res, full_ids, full_scales = system.residual_details(0, initial, np.zeros_like(initial))
            assert len(full_res) == reg.size == len(full_ids) == len(set(full_ids))
            rows_before = len(variables)
            scalar_keys = set()
            state_objects = {obj.name: obj for obj in (*system.components, *b.parts.values())
                             if hasattr(obj, 'name') and callable(getattr(obj, 'register', None))}
            for name in reg.names:
                sp = reg.spec(name)
                matching = [obj for prefix,obj in state_objects.items() if name.startswith(prefix+'.')]
                origin = max(matching,key=lambda obj:len(obj.name)) if matching else state_objects.get(b.p_sys_owner)
                origin_ref = source(origin.register) if origin is not None else 'system/builder.py'
                for offset, idx in enumerate(np.ndindex(sp.shape) if sp.shape else [()]):
                    key = name + ("[" + ",".join(map(str, idx)) + "]" if idx else "")
                    nid, cell = locate(key)
                    variables.append(dict(condition=case, phase=phase, kind="미분 상태" if sp.kind == "differential" else "대수 상태", node=nid,
                                          ID=key, description=variable_description(key), unit=sp.unit, initial=sp.initial.ravel()[offset],
                                          index=sp.indices.start+offset, cell=cell, reference="", source=origin_ref, note="솔버 초기 추정값; 정상해 아님"))
                    scalar_keys.add(key)
            for alias, target in reg.aliases.items():
                variables.append(dict(condition=case, phase=phase, kind="별칭", node=locate(alias)[0], ID=alias,
                                      description="기존 상태 참조", unit=reg.spec(alias).unit, reference=reg.resolve(target), source="StateRegistry.alias", note="미지수 수에 포함 안 됨"))
            for name, value in system.outputs(0, initial).items():
                arr = np.asarray(value)
                for i in range(arr.size):
                    key = name + (f"[{i}]" if arr.ndim else "")
                    if key in scalar_keys: continue
                    unit = _output_unit(name)
                    if name.endswith(".U_overall"): unit = "W/(m²·K)"
                    elif name.endswith(".C_total"): unit = "J/K"
                    elif name.endswith(".T"): unit = "K"
                    elif name.rsplit('.',1)[-1].startswith('dp_'): unit = 'Pa'
                    variables.append(dict(condition=case, phase=phase, kind="계산 출력", node=locate(name)[0], ID=key,
                                          description=variable_description(name), unit=unit or "1", initial=None,
                                          source="SystemAssembly.outputs → models", note="식·목록만 수록; 수치 결과 아님"))
            # EOS intermediates exist even when not exposed through outputs().
            for g in grid:
                h = g["state"]
                if g["kind"] != "유체 셀" or h.split("[")[0] not in reg.names: continue
                for field, unit in [("rho", "kg/m³"), ("mu", "Pa·s"), ("k", "W/(m·K)"), ("cp", "J/(kg·K)"), ("drho_dp", "kg/(m³·Pa)"), ("drho_dh", "kg²/(m³·J)")]:
                    variables.append(dict(condition=case, phase=phase, kind="물성 계산", node=g["node"], ID=f"{g['ID']}:{field}", description=f"현재 셀 {field}",
                                          unit=unit, cell=g["ID"], reference=f"p_sys; {h}", source="physics/properties.py", note="실제 코드에서 계산한 물성 중간값; Registry 상태 아님"))
            for obj in [*system.components, *system.connections]:
                ids, scales = obj.residual_ids(), obj.residual_scales()
                for rid, scale in zip(ids, scales):
                    eid = template(rid, obj)
                    refs, target = residual_refs(rid, eid, obj, reg, grid_by_state, thermal_neighbors, solid, locate)
                    for ref in refs:
                        base = re.sub(r"\[[\d,]+\]$", "", ref)
                        assert base in reg.names or base in reg.aliases, (case, phase, rid, ref)
                    formulas.append(dict(record_type="residual", ID=rid, name=catalog[eid][1], equation_id=eid, expression="", unit=catalog[eid][3],
                                         condition=case, phase=phase, target=target, state_refs="; ".join(refs), scale=float(scale),
                                         note=catalog[eid][6] + "; 상태 참조는 주요 stencil·연관 상태이며 정확한 도함수 패턴은 아님",
                                         source=source(getattr(obj, 'residual', type(obj).__call__))))
            counts.append(dict(case=case, phase=phase, states=reg.size, residuals=len(full_ids), differential=int(reg.differential_mask().sum())))
            checks.append(dict(check=f"{case}/{phase} 상태·residual", actual=reg.size, expected=len(full_ids), result="일치", note="실제 조립; 풀이·rank 검증은 별도"))
            assert len(variables) > rows_before

    # All scalar input leaves including inactive/unimplemented settings; paths preserve context.
    input_values = [("geometry", geo, "config/geometry.yaml"),
                    ("operation", loop.inputs.operation, "config/operation.yaml"),
                    ("scenario", loop.inputs.scenario, "config/scenarios/steady_state.yaml"),
                    ("properties", yaml.safe_load((ROOT/"data/properties/r1_benchmark_properties.yaml").read_text(encoding="utf-8")), "data/properties/r1_benchmark_properties.yaml")]
    for category, values, file in input_values:
        for key, value in walk(values):
            nid = "GLOBAL"
            if category == "geometry":
                for n in specs:
                    local = n["config"].split("::")[-1]
                    if key.startswith(local + ".") or key == local: nid = n["ID"]; break
                if key.startswith("heat_exchanger.helium_side"): nid = "310/320"
            kind = "미정 입력" if value is None else "입력·설정"
            variables.append(dict(condition="설정 원본", phase="공통", kind=kind, node=nid, ID=f"{category}.{key}", description=key,
                                  unit=unit_of(key), initial=text(value), reference="", source=f"{file}::{key}",
                                  note="null=미정" if value is None else "조건 선택·사용 여부는 노드 시트; 원문·가정 표시는 YAML 주석"))

    checks.extend([
        dict(check="설계 번호 노드", actual=sum(n['ID'].isdigit() for n in specs), expected=25, result="일치", note="SCS·경계·SG 물 포함"),
        dict(check="설계 열구조체", actual=len(geo['heat_structures']), expected=14, result="일치", note="미구현·단열 포함"),
        dict(check="설계 연결부", actual=len(geo['junctions']), expected=25, result="일치", note="조건별 닫힘·내부 연결 표시"),
        dict(check="동적 He 체적", actual=sum(float(g['volume_m3']) for g in grid if g['kind']=='유체 셀'),
             expected=sum(float(np.sum(c.helium_volumes())) for c in loop.inventory), result="일치", note="셀 합과 장치 합 비교; 정체 공간 제외"),
        dict(check="수식 매핑 누락", actual=0, expected=0, result="일치", note="4개 조립의 모든 scalar residual에 공통식 지정"),
        dict(check="노드 ID 중복", actual=len(specs)-len(by_node), expected=0, result="일치", note="전역 p_sys 포함"),
        dict(check="격자 ID 중복", actual=len(grid)-len({g['ID'] for g in grid}), expected=0, result="일치", note="셀·면 식별자"),
        dict(check="실행 범위", actual=None, expected=None, result="설명", note="초기 추정값으로 구조 추출. 정상해·과도 결과와 독립 물리 검증은 이 파일에서 수행하지 않음"),
    ])
    for c in checks:
        if c['result']=='일치': assert np.isclose(c['actual'],c['expected']), c
    files = [p for folder in ("config", "data/properties", "interfaces", "models", "system", "physics")
             for p in (ROOT/folder).rglob('*') if p.suffix in ('.py','.yaml')]
    files += [ROOT/'scripts'/name for name in ('export_model.py','model_equations.py','render_model_workbook.mjs','finalize_model_workbook.py')]
    hashes = {p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(files))}
    return dict(generated_utc=datetime.now(timezone.utc).isoformat(), counts=counts, sources=hashes,
                nodes=specs, grid=grid, variables=variables, equations=formulas, connections=connections, checks=checks)


def variable_description(key):
    if key == "p_sys": return "EOS 공유 절대압"
    field = key.split('.')[-1].split('[')[0]
    return {"h_he":"cell enthalpy (h_he)", "p_fluid_cell":"운동량용 국부 정압", "m_dot_fluid_face":"면 질량유량",
            "p":"포트/국부 정압", "m_dot":"장치 유입 질량유량", "h_outflow":"장치가 내보낼 stream enthalpy",
            "h_instream":"접속부에서 들어올 stream enthalpy", "T_fuel":"컴팩트 평균 온도", "T_block":"블록 대표 온도",
            "T":"고체 대표 온도", "T_he":"헬륨 온도", "T_compact_center":"컴팩트 중심온도(정상 전도 근사)",
            "T_fuel_max":"컴팩트 중심 최고온도", "U_overall":"SG 등가 총괄전열계수", "dp_comp":"순환기 승압",
            "dp_bypass_cal":"고정 우회 분율용 압력 보정", "Q_removed":"heat sink 제거열", "Q_wall":"벽 순 열전달률",
            "T_water":"SG 고정 수온", "C_total":"고체 총 열용량"}.get(field, field)


def residual_refs(rid, eid, obj, reg, grids, neighbors, solid, locate):
    """Explicit state references, not numerical-Jacobian dependencies.

    Local stencil + thermal neighbours. Named shared ports cover stream mixing;
    material/config dependencies are in the template and input rows.
    """
    refs = set()
    def add(key):
        base = re.sub(r"\[[\d,]+\]$", "", key)
        if base in reg.names or base in reg.aliases: refs.add(key)
    def all_port(port):
        for field in ('p','m_dot','h_outflow','h_instream'):
            if hasattr(port, field): add(getattr(port, field))
    if type(obj).__name__ == 'StreamJunction':
        for p in obj.ports: all_port(p)
        return sorted(refs), obj.name
    if type(obj).__name__ == 'PortBoundary':
        all_port(obj.port)
        return sorted(refs), locate(obj.port.p)[0]
    if eid in ('PREF','CLOSE','BC_PSYS'): add('p_sys')
    if eid == 'PREF': add('lower_plenum.p_fluid_cell')
    if eid == 'SG_U': add('sg.helium.h_he[8]'); add('p_sys'); add('sg.secondary.U_overall')
    if eid in ('PORT_M','PORT_H','CORE_H'):
        prefix, port, _ = rid.rsplit('.',2)
        side = 'inlet' if port=='helium_inlet' else 'outlet'
        if eid=='PORT_M':
            add(f'{prefix}.{port}.m_dot')
        else:
            add(f'{prefix}.{port}.h_outflow')
        paths = [f'core.fluid.{label}' for label in NODE_FOR] if prefix=='core.fluid' else [prefix]
        for path in paths:
            n=reg.spec(path+'.h_he').size
            i=0 if side=='inlet' else n-1
            if eid!='PORT_M': add(f'{path}.h_he[{i}]')
            if eid in ('PORT_M','CORE_H'): add(f'{path}.m_dot_fluid_face[{0 if side=="inlet" else n}]')
        return sorted(refs), locate(rid)[0]
    index = re.search(r'\[(\d+)\]$', rid)
    if eid in ('MASS','ENERGY','MOM'):
        prefix = rid.rsplit('.',1)[0]
        i = int(index[1])
        hname = prefix+'.h_he'
        n = reg.spec(hname).size
        add('p_sys')
        indices = range(max(0,i-1), min(n,i+2)) if eid != 'MOM' else range(max(0,i-1),min(n,i+1))
        for j in indices:
            h = f'{hname}[{j}]'
            add(h); add(f'{prefix}.p_fluid_cell[{j}]')
            if eid=='ENERGY':
                for v in neighbors.get(h, ()): add(v)
        for j in ({i} if eid=='MOM' else {i,i+1}): add(f'{prefix}.m_dot_fluid_face[{j}]')
        port_prefix = 'core.fluid' if prefix.startswith('core.fluid.') else prefix
        if i==0:
            for f in ('p','h_instream'): add(f'{port_prefix}.helium_inlet.{f}')
        if i >= n-1:
            for f in ('p','h_instream'): add(f'{port_prefix}.helium_outlet.{f}')
        if prefix.startswith('core.fluid'):
            add('core.fluid.bypass.dp_bypass_cal')
        if prefix=='sg.helium' and eid=='ENERGY': add('sg.secondary.U_overall')
        target = f'{prefix}:{"F" if eid=="MOM" else "C"}{i}'
        return sorted(refs), target
    if eid in ('SOLID','RPV'):
        if eid=='RPV': key = f'rpv.T[{index[1]}]'
        else:
            prefix, field = rid.rsplit('.',1)
            kind = field.split('_energy')[0]
            key = prefix+('.T' if kind=='ring' else f'.T_{kind}')+f'[{index[1]}]'
        add(key); add('p_sys')
        for v in neighbors.get(key, ()): add(v)
        # Convective coefficient uses cell flow and bulk properties as well as h.
        for h in tuple(refs):
            if '.h_he[' in h:
                base, ix = h.split('.h_he[')
                i = int(ix[:-1]); add(f'{base}.m_dot_fluid_face[{i}]'); add(f'{base}.m_dot_fluid_face[{i+1}]')
        return sorted(refs), grids[key]['ID']
    if eid=='BYPASS':
        for label in NODE_FOR: add(f'core.fluid.{label}.m_dot_fluid_face[0]')
        add('core.fluid.bypass.dp_bypass_cal')
    else:
        # Port constraints/0D states explicitly read by their component.
        name = 'core.fluid' if rid.startswith('core.fluid') else obj.name
        for key in reg.names:
            if key.startswith(name+'.'):
                sp=reg.spec(key)
                for i in range(sp.size): add(key+(f'[{i}]' if sp.shape else ''))
        if eid in ('PL_M','PL_E','PL_P','COMP_H'): add('p_sys')
    return sorted(refs), locate(rid)[0]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=DEFAULT)
    args=parser.parse_args()
    data=build_dataset()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(data,ensure_ascii=False,default=scalar,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({key:len(data[key]) for key in ('nodes','grid','variables','equations','connections','checks')},ensure_ascii=False))
    print(args.output)


if __name__=='__main__': main()
