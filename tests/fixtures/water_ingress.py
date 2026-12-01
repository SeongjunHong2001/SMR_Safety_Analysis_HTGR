"""Inputs for the research-only water-ingress regression tests."""
from dataclasses import replace
from pathlib import Path

import yaml

from system.builder import load_inputs


def water_ingress_inputs(assumptions):
    inputs = load_inputs("steady_state", "system_loop", assumptions=assumptions)
    fixture = Path(__file__).with_suffix(".yaml")
    overrides = yaml.safe_load(fixture.read_text(encoding="utf-8"))
    reactor = {**inputs.condition["reactor"], "power_mode": "fission_plus_decay",
               "fission_source": "specified", "fission_fraction": 1.0}
    return replace(inputs, condition_name="water_ingress",
                   files={**inputs.files, "scenario": "tests/fixtures/water_ingress.yaml"},
                   condition={**inputs.condition, **overrides, "reactor": reactor, "stagnant_volumes": "state"})
