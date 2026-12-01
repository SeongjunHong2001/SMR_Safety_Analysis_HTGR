"""Literature estimates: equation conventions, units, and supported assembly paths."""
from dataclasses import replace
import copy
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from models.compressor.performance import QuadraticPerformance
from models.heat_exchanger.reduced import WallTemperatureBoundary
from models.valve.valve import Valve
from physics.heat_transfer.solid_properties import R1SolidProperties
from physics.properties import make_helium_properties
from system.builder import build_system, check_inputs, load_inputs, steady_parameters
from system.composition import HeliumMixtureProperties, LangmuirHinshelwoodReaction
from tests.fixtures.water_ingress import water_ingress_inputs

ESTIMATES = "config/assumptions/mhtgr350_literature_estimates.yaml"
INPUTS = [ESTIMATES, "config/calibration/s0_pressure_loss_K.yaml"]


@pytest.mark.parametrize("case", ["power_change", "circulator_trip", "natural_circulation", "valve_cycle",
                                  "scs_start", "break_depressurization", "feature_matrix"])
def test_literature_cases_have_inputs_and_square_assemblies(case):
    inputs = load_inputs("transient_cases", case, assumptions=INPUTS)
    assert check_inputs(inputs) == []
    built = build_system(inputs, mode="steady")
    assert len(built.system.residual_ids()) == built.system.registry.size
    used = {a.key for a in built.assumptions_used if a.source == ESTIMATES}
    if case == "power_change":
        assert used == set()
    elif case == "feature_matrix":
        assert "geometry.heat_structure_models.HS-10.layers[0].thickness_m" in used
        assert "operation.boundaries.sg_reduced.flow_exponent" in used
        assert "geometry.rccs.rccs1.chimney_height_m" in used
    else:
        assert used


@pytest.mark.parametrize(("case", "expected_count"), [
    ("break_depressurization", 13), ("natural_circulation", 7), ("circulator_trip", 13),
])
@pytest.mark.parametrize("source", [ESTIMATES, "config/assumptions/test_only_transient_inputs.yaml"])
def test_priority_cases_record_only_active_model_estimates(case, expected_count, source):
    inputs = load_inputs("transient_cases", case, assumptions=[source, INPUTS[-1]])
    unfilled = load_inputs("transient_cases", case, assumptions=[INPUTS[-1]])
    used_keys = {f"{Path(m.file).stem}.{m.key}" for m in check_inputs(unfilled)}
    assert len(used_keys) == expected_count
    steady = build_system(inputs, mode="steady")
    calibrated = steady_parameters(steady, steady.system.registry.initial_state())
    transient = build_system(inputs, mode="transient", calibrated=calibrated)
    for built in (steady, transient):
        metadata = built.describe()
        assert {a["key"] for a in metadata["assumptions"]} == used_keys
        assert set(metadata["assumptions_outside_domain"]) >= {
            "geometry.rccs.rccs1.chimney_height_m", "operation.boundaries.sg_reduced.flow_exponent",
        }
        assert metadata["calibration"]


def test_layer_estimates_give_insulation_dominated_resistance_and_preserve_head():
    inputs = load_inputs("transient_cases", "feature_matrix", assumptions=INPUTS)
    props = R1SolidProperties(mode="temperature_fluence", fluence=inputs.condition["fluence_n_m2"])
    models = inputs.geometry["heat_structure_models"]
    for hs in ("HS-09_floor", "HS-10"):
        layers = models[hs]["layers"]
        resistance = [layer["thickness_m"] / float(props.conductivity(layer["material"], 700.)) for layer in layers]
        assert resistance[0] > 20 * sum(resistance[1:])
    assert sum(layer["thickness_m"] for layer in models["HS-09_floor"]["layers"]) < 1.04
    assert sum(layer["thickness_m"] for layer in models["HS-10"]["layers"]) < 17.46 - 16.18
    assert models["HS-10"]["layers"][2]["thickness_m"] == 0.133
    thicknesses = [a for a in inputs.assumptions if "layers[" in a.key]
    assert len(thicknesses) == 4 and all(a.source == ESTIMATES for a in thicknesses)


def test_unset_layer_is_still_reported_before_build():
    inputs = load_inputs("transient_cases", "feature_matrix", assumptions=INPUTS)
    geometry = copy.deepcopy(inputs.geometry)
    geometry["heat_structure_models"]["HS-10"]["layers"][0]["thickness_m"] = None
    missing = check_inputs(replace(inputs, geometry=geometry))
    assert [m.key for m in missing] == ["heat_structure_models.HS-10.layers[0].thickness_m"]


def test_estimate_map_passes_rated_point_with_code_sign_convention():
    inputs = load_inputs("transient_cases", "circulator_trip", assumptions=INPUTS)
    cfg = inputs.operation["compressor"]
    curve = cfg["performance_curve"]
    perf = QuadraticPerformance(cfg["initial_rotation_rate_rad_s"], 157.1, curve["rated_density_kg_m3"],
                                cfg["rated_pressure_rise_Pa"], curve["c0"], curve["c1"], curve["c2"],
                                cfg["rated_efficiency"])
    result = perf.evaluate(speed=perf.rated_speed, mass_flow=perf.rated_mass_flow,
                           inlet_state={"rho": perf.rated_density}, geometry={})
    assert result["pressure_rise"] == pytest.approx(91000.0)
    assert sum(cfg["torque_curve"].values()) == pytest.approx(1.0)


def test_equivalent_valve_losses_use_consistent_reference_area():
    inputs = load_inputs("transient_cases", "valve_cycle", assumptions=INPUTS)
    geo = inputs.geometry
    main = geo["flow_network"]["nodes"]["mc_inlet_mlsv"]["valve"]
    scs = geo["scs"]["nodes"]["slsv"]["valve"]
    he = make_helium_properties("ideal_gas")
    for cfg in (main, scs):
        valve = Valve(cfg, he, demand=lambda t: 0., initial=dict(m_dot=1., T=532.15, p=6.3e6))
        # At fixed density and pressure, m_dot scales as A/sqrt(K), not with a flow-fraction input.
        expected = 280.0 * (main["flow_area_m2"] / 0.65) ** 2 if cfg is main else 10000.0
        assert valve.loss_coefficient(0.) == pytest.approx(expected, rel=1e-12)
        assert valve.loss_coefficient(1.) == cfg["K_open"]


def test_cold_sg_wall_allows_outlet_target_and_capacity_matches_retained_length():
    inputs = load_inputs("transient_cases", "feature_matrix", assumptions=INPUTS)
    geo, op = inputs.geometry, inputs.operation
    faces = np.asarray(geo["heat_exchanger"]["helium_side"]["elevation_profile_m"])
    red = op["boundaries"]["sg_reduced"]
    wall = WallTemperatureBoundary(red["wall_temperature"], (faces[1:] + faces[:-1]) / 2.)
    assert wall(0.)[-1] < red["calibration_target_helium_outlet_K"]
    rccs = geo["rccs"]["rccs1"]
    assert rccs["panel_heat_capacity_J_K"] / rccs["heated_length_m"] == pytest.approx(3.34e7 / 13.86)
    center = sum(geo["flow_network"]["nodes"]["lower_plenum"][k] for k in ("z_top_m", "z_bottom_m")) / 2.
    assert geo["junctions"]["J20"]["z_from_m"] - center == pytest.approx(-0.75)
    assert geo["junctions"]["J23"]["z_to_m"] - center == pytest.approx(-3.0)


def test_lh_mass_fraction_units_hydrogen_inhibition_and_stoichiometry():
    inputs = water_ingress_inputs(INPUTS)
    cfg = inputs.condition["water_ingress"]["reaction"]
    props = HeliumMixtureProperties(make_helium_properties("ideal_gas"))
    power = SimpleNamespace(representative_temperatures=lambda y, c: {"moderator": 1100.})
    rx = LangmuirHinshelwoodReaction(props, power, coefficients=cfg, graphite_mass_kg=1740.)
    # Independent SI evaluation of handbook Eq. 4-1 (negative E_j in the source).
    K = np.array([900., 110., 30.]) * np.exp(-np.array([274000., 74660., 95850.]) / (8.314 * 1100.))
    expected = K[0] * 100. / (1. + K[1] * 10. ** .75 + K[2] * 100.)
    assert rx.fractional_rate(1100., 100., 10.) == pytest.approx(expected)
    assert rx.fractional_rate(1100., 100., 10.) < rx.fractional_rate(1100., 100., 0.)
    assert rx.fractional_rate(1100., 0., 10.) == 0.
    # Construct exact partial pressures via mass fractions (including H2).
    x = np.array([1.-110./6.3e6, 100./6.3e6, 0., 10./6.3e6])
    mw = np.array([.004002, props.M["H2O"], props.M["CO"], props.M["H2"]])
    props.w = (x * mw / (x @ mw))[1:]
    context = SimpleNamespace(get=lambda y, key: 6.3e6)
    rate = rx.rate(0., None, context)
    assert rate == pytest.approx(1740. * expected / props.M_C)
    assert rx.species_source(0., None, context).sum() == pytest.approx(props.M_C * rate)
    assert rx.heat_from_solid(0., None, context) == pytest.approx(props.dH_reaction * rate)


def test_lh_missing_coefficient_is_reported_before_assembly():
    inputs = water_ingress_inputs(INPUTS)
    condition = copy.deepcopy(inputs.condition)
    condition["water_ingress"]["reaction"]["k2_per_Pa_n"] = None
    missing = check_inputs(replace(inputs, condition=condition))
    assert [m.key for m in missing] == ["conditions.water_ingress.water_ingress.reaction.k2_per_Pa_n"]
    assert missing[0].file == "tests/fixtures/water_ingress.yaml"


def test_cavity_boundary_assembles_with_energy_ledger():
    inputs = load_inputs("transient_cases", "power_change", assumptions=INPUTS)
    treatment = {**inputs.condition["heat_structure_treatment"], "HS-13": {"treatment": "model"}}
    inputs = replace(inputs, condition={**inputs.condition, "heat_structure_treatment": treatment})
    assert check_inputs(inputs) == []
    built = build_system(inputs, mode="steady")
    assert "hs_hs13_outer_W" in built.balance.energy_sources
    y = built.system.registry.initial_state()
    assert built.balance.energy_sources["hs_hs13_outer_W"](0., y) < 0.  # warm SG loses heat to cavity


def test_h451_high_temperature_does_not_extrapolate_past_empirical_range():
    props = R1SolidProperties(mode="temperature_fluence", fluence={"graphite_H451": 3e25, "graphite_2020": 1e23})
    k = props.conductivity("graphite_H451", np.array([1800., 1902., 3000.]))
    assert np.all(k == k[0]) and k[0] > 0.
