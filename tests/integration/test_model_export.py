"""The model atlas must preserve scalar equations, geometry and normal/transient distinctions."""
from collections import Counter
import math

import pytest
import yaml

from scripts.export_model import ROOT, build_dataset


@pytest.fixture(scope="module")
def atlas():
    return build_dataset()


def test_every_scalar_state_and_residual_is_listed_once(atlas):
    for case in atlas["counts"]:
        states = [v for v in atlas["variables"] if v["condition"] == case["case"]
                  and v["phase"] == case["phase"] and v["kind"] in ("미분 상태", "대수 상태")]
        residuals = [e for e in atlas["equations"] if e["condition"] == case["case"]
                     and e["phase"] == case["phase"] and e["record_type"] == "residual"]
        assert sorted(v["index"] for v in states) == list(range(case["states"]))
        assert len({v["ID"] for v in states}) == len(residuals) == case["states"]
        assert len({r["ID"] for r in residuals}) == len(residuals)


def test_fuel_cells_preserve_hole_count_volume_and_axial_index(atlas):
    geo = yaml.safe_load((ROOT / "config/geometry.yaml").read_text(encoding="utf-8"))
    core, fb = geo["core"], geo["core"]["fuel_block"]
    cells = [g for g in atlas["grid"] if g["material"] == "fuel_compact"]
    assert len(cells) == 20
    assert {g["index"] for g in cells} == {i for i,r in enumerate(core["cell_region"]) if r == "fuel"}
    holes = (core["layout"]["fuel_columns_standard"] * fb["fuel_holes"]["standard"]
             + core["layout"]["fuel_columns_rsc"] * fb["fuel_holes"]["rsc"])
    height = sum(abs(core["elevation_profile_m"][i+1] - core["elevation_profile_m"][i])
                 for i,r in enumerate(core["cell_region"]) if r == "fuel")
    assert sum(g["volume_m3"] for g in cells) == pytest.approx(holes * math.pi * fb["compact_radius_m"]**2 * height)


def test_steady_closure_and_sg_calibration_are_not_copied_to_transient(atlas):
    ids = {phase: {e["ID"] for e in atlas["equations"]
                   if e["condition"]=="system_loop" and e["phase"]==phase}
           for phase in ("정상", "과도")}
    assert "lower_plenum.steady_pressure_closure" in ids["정상"] - ids["과도"]
    assert "lower_plenum.mass" in ids["과도"] - ids["정상"]
    assert "sg.secondary.U_calibration" in ids["정상"] - ids["과도"]
    for phase in ids:
        assert "lower_plenum.pressure_reference" in ids[phase]


def test_thermal_paths_and_numbered_nodes_are_complete(atlas):
    geo = yaml.safe_load((ROOT / "config/geometry.yaml").read_text(encoding="utf-8"))
    nodes = {n["ID"]: n for n in atlas["nodes"]}
    assert len([n for n in nodes if n.isdigit()]) == 25
    assert set(geo["heat_structures"]) <= nodes.keys()
    assert nodes["HS-09"]["system_loop"] == "단열·미구현"
    assert nodes["930"]["system_loop"] == "고정 온도"
    states = {g["state"] for g in atlas["grid"] if g["state"]}
    paths = [c for c in atlas["connections"] if c["kind"] in
             ("고체 내부 열전달", "RPV 축전도", "노심 대류", "우회 대류", "축격자 열 매핑")]
    assert all(c["state_a"] in states and c["state_b"] in states for c in paths)
    for name in ("barrel_riser", "riser_rpv"):
        weight = Counter()
        for c in paths:
            if c["ID"].startswith(name + ":"):
                weight[c["state_a"]] += c["coefficient"]
        assert weight and all(v == pytest.approx(1) for v in weight.values())
    # Face records never add fluid storage volume.
    assert all(g["volume_m3"] is None for g in atlas["grid"] if g["kind"] == "유량 면")
