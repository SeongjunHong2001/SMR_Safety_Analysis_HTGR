"""Failure verdicts must reach the CLI and metadata, not just pytest assertions."""
import json
import os
import shutil
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest
import yaml

from system.builder import ROOT, build_system, load_inputs
from system.simulation import compare, numerical_checks, settings_from_scenario
from validation import conservation


def test_cli_returns_failure_and_writes_failed_acceptance(tmp_path):
    cfg = tmp_path / "config"
    shutil.copytree(ROOT / "config", cfg)
    path = cfg / "scenarios/steady_state.yaml"
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    data["conditions"]["core_benchmark"]["acceptance"]["rpv_temperature_max_K"] = 400.0
    path.write_text(yaml.safe_dump(data, allow_unicode=True), encoding="utf-8")
    out = tmp_path / "results"
    result = subprocess.run([sys.executable, str(ROOT / "main.py"), "--scenario", "steady_state",
                             "--config-dir", str(cfg), "--output-dir", str(out), "--no-hold"],
                            cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                            env={**os.environ, "PYTHONIOENCODING": "utf-8"}, timeout=120)
    assert result.returncode == 3, result.stdout + result.stderr
    assert "FAIL" in result.stdout and "SKIPPED" in result.stdout
    meta = json.loads((out / "steady_state_core_benchmark_meta.json").read_text(encoding="utf-8"))
    assert meta["passed"] is False and meta["hold_verified"] is False
    assert meta["numerical_acceptance"]["hold_mass_error_rel_max"]["pass"] is None


def test_unknown_acceptance_quantity_cannot_silently_disappear():
    built = build_system(load_inputs())
    built.inputs.condition["acceptance"] = {"rpv_temperature_typo_K": 643.15}
    with pytest.raises(ValueError, match="unknown or unavailable acceptance"):
        compare(built, {"rpv_temperature_max_K": 460.0})


@pytest.mark.parametrize("args", [["--condition", "system_loop"], ["--calibrate", "--demo"]])
def test_cli_does_not_run_a_different_task_for_incompatible_options(args):
    result = subprocess.run([sys.executable, str(ROOT / "main.py"), *args], cwd=ROOT,
                            capture_output=True, timeout=30)
    assert result.returncode == 2
    assert b"[DEMO only]" not in result.stdout and b"K iteration" not in result.stdout


def test_hold_failure_is_a_numerical_verdict():
    settings = settings_from_scenario(load_inputs())
    report = SimpleNamespace(settings=settings, energy_balance={"relative_imbalance": 1e-10},
                             hold=SimpleNamespace(drift_scaled_max=0.02,
                                                  balance={"mass_error_rel_max": 1e-3,
                                                           "energy_error_rel_max": 1e-2}))
    checks = numerical_checks(report)
    assert checks["steady_energy_relative_max"]["pass"] is True
    assert all(checks[k]["pass"] is False for k in checks if k.startswith("hold_"))


def test_zero_power_cooling_has_finite_energy_diagnostic(monkeypatch):
    # Exact cooling: dU/dt=-10 W, no core power, mass fixed.
    monkeypatch.setattr(conservation, "helium_mass", lambda b, t, y: 2.0)
    monkeypatch.setattr(conservation, "boundary_mass_flux", lambda b, t, y: 0.0)
    monkeypatch.setattr(conservation, "helium_energy", lambda b, t, y: 100.0 - 10.0 * t)
    monkeypatch.setattr(conservation, "solid_energy", lambda b, t, y: 0.0)
    monkeypatch.setattr(conservation, "boundary_rates",
                        lambda b, t, y: {"core_power_W": 0.0, "sg_removed_W": 10.0, "net_W": -10.0})
    balance = conservation.transient_balance(None, [0, 1, 2], np.zeros((3, 1)))
    assert balance["energy_reference_J"] == 20.0
    assert balance["energy_error_rel_max"] == 0.0
