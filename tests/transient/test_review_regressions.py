"""Regressions for PR #17: protection events, verdicts, and energy accounting."""
from types import SimpleNamespace as NS

import numpy as np
import pytest

from interfaces.component import Component
from interfaces.state_registry import StateRegistry
from models.core.power import FissionDecayCorePower
from models.plenum.stagnant import StagnantVolume
from physics.neutronics import DecayHeatGroups
from physics.properties import make_helium_properties
from solvers.newton import NewtonOptions
from system.assembly import SystemAssembly
from system.builder import build_system, load_inputs
from system.composition import HeliumMixtureProperties
from system.progress import IntegrationProgress, ProgressOptions
from system.signals import Constant
from system import simulation, transient
from validation.range_checks import range_checks
from tests.fixtures.water_ingress import water_ingress_inputs


def test_protection_stops_before_a_later_model_failure(monkeypatch):
    reg = StateRegistry()
    reg.register("x", kind="differential", unit="-", initial=0., scale=1.)
    reg.register("rate", kind="algebraic", unit="1/s", initial=1., scale=1.)
    stopped = []

    def residual(t, y, yp):
        if y[0] > .2:
            raise FloatingPointError("protection must prevent this state")
        return np.array([yp[0] - y[1], y[1] - (0. if stopped else 1.)])

    def stop(t):
        stopped.append(t)
        return ()

    sys = NS(registry=reg, residual=residual, residual_scales=lambda: np.ones(2),
             outputs=lambda t, y: {"x": float(y[0])})
    built = NS(system=sys, breakpoints=lambda a, b: (), actions={"stop": stop})
    monkeypatch.setattr(transient.conservation, "transient_balance", lambda *a, **kw: {})
    event = transient.Event("protection", "stop", trigger={"output": "x", "above": .1})
    result = transient.integrate(built, reg.initial_state(),
                                 transient.TransientSettings(1., .01, 1e-5, 1e-7, .1), [event],
                                 pattern=np.ones((2, 2), bool), log=lambda *a: None)
    assert stopped == pytest.approx([.1], abs=1e-8)
    assert result.t[-1] == 1. and np.all(np.diff(result.t) > 0)
    assert np.max(result.y[:, 0]) == pytest.approx(.1, abs=1e-7)
    i = np.argmin(np.abs(result.t - event.fired_at))
    assert result.y[i, 1] == pytest.approx(0., abs=1e-8)


@pytest.mark.parametrize('method', ['DASSL', 'BackwardEuler'])
def test_multiple_triggers_fire_in_crossing_order_with_delay(monkeypatch, method):
    reg = StateRegistry()
    reg.register("x", kind="differential", unit="-", initial=0., scale=1.)
    calls = []
    sys = NS(registry=reg, residual=lambda t, y, yp: yp - 1., residual_scales=lambda: np.ones(1),
             outputs=lambda t, y: {"x": float(y[0])})
    built = NS(system=sys, breakpoints=lambda a, b: (),
               actions={"early": lambda t: calls.append(("early", t)),
                        "late": lambda t: calls.append(("late", t))})
    monkeypatch.setattr(transient.conservation, "transient_balance", lambda *a, **kw: {})
    events = [transient.Event("late", "late", trigger={"output": "x", "above": .12}),
              transient.Event("early", "early", trigger={"output": "x", "above": .08}, delay_s=.01)]
    settings = transient.TransientSettings(.2, .15, 1e-5, 1e-7, .15, method=method)
    progress_lines = []
    progress = IntegrationProgress(progress_lines.append, ProgressOptions(1), label='transient')
    result = transient.integrate(built, reg.initial_state(), settings, events,
                                 pattern=np.ones((1, 1), bool), log=lambda *a: None, progress=progress)
    steps = [int(line.split()[1].split('=')[1]) for line in progress_lines if line.startswith('  [transient] step=')]
    assert steps == list(range(1, progress.step_offset + 1))
    assert len(steps) >= len(result.t) - 1
    assert [name for name, _ in calls] == ["early", "late"]
    assert [t for _, t in calls] == pytest.approx([.09, .12], abs=1e-8)
    if method == 'BackwardEuler':
        assert result.t == pytest.approx([0., .08, .09, .12, .2], abs=1e-8)
        assert all(s.max_order == 1 for s in result.segments if s.accepted_steps)


def _report(limits, values):
    return NS(built=NS(inputs=NS(condition={"acceptance": limits})),
              result=transient.TransientResult(np.arange(len(values), dtype=float), np.asarray(values).reshape(-1, 1),
                                                [], [], {"mass_error_rel_max": 0., "energy_error_rel_max": 0.}, 0., 0),
              ranges={"all_within": True})


def test_verdict_checks_a_peak_between_plot_samples(monkeypatch):
    monkeypatch.setattr(transient, "summary", lambda b, t, y: {"fuel_temperature_max_K": float(y[0])})
    values = np.full(401, 600.); values[201] = 2000.
    report = _report({"fuel_temperature_max_K": 1000.}, values)
    verdict = transient.judge(report)
    assert not verdict["pass"]
    assert verdict["acceptance"]["fuel_temperature_max_K"]["computed_max"] == 2000.


def test_unknown_acceptance_key_is_an_error(monkeypatch):
    monkeypatch.setattr(transient, "summary", lambda b, t, y: {"fuel_temperature_max_K": float(y[0])})
    with pytest.raises(ValueError, match="unknown or unavailable acceptance"):
        transient.judge(_report({"fuel_temperature_typo_K": 1000.}, [600., 600.]))


def test_validity_checks_a_pressure_peak_between_samples():
    reg = StateRegistry()
    reg.register("p_sys", kind="differential", unit="Pa", initial=6.3e6, scale=1e6)
    reg.register("h", kind="differential", unit="J/kg", initial=3e6, scale=1e6)
    ctx = NS(get=reg.get)
    built = NS(system=NS(context=ctx, components=(), bind=lambda t, y: None),
               parts={"he": make_helium_properties()},
               inventory=[NS(enthalpy_cells=lambda t, y, c: np.atleast_1d(c.get(y, "h")))])
    ys = np.tile(reg.initial_state(), (401, 1)); ys[201, 0] = 9e6
    checks = range_checks(built, np.arange(401), ys)
    assert not checks["all_within"] and checks["samples"] == 401


def test_mixture_stagnant_heat_matches_internal_energy_derivative():
    he = HeliumMixtureProperties(make_helium_properties())
    reg = StateRegistry()
    reg.register("p_sys", kind="differential", unit="Pa", initial=6.3e6, scale=1e6)
    for key in he.keys:
        reg.register(key, kind="differential", unit="-", initial=.02 if key.endswith("H2O") else 0., scale=.01)
    rates = np.array([.001, 0., 0.])
    volume = StagnantVolume("sv", he, volume_m3=1., temperature_K=600., initial_p=6.3e6,
                            composition_rates=lambda *a: rates)
    volume.register(reg)
    ctx = NS(get=reg.get); y = reg.initial_state(); yp = np.zeros_like(y)
    he.bind(0., y, ctx)
    R, _ = he._mix(); h = float(he.enthalpy(6.3e6, 600.)); rho = float(he.density(6.3e6, h))
    mass_rate = -rho * float((he.R_i - he.he.R) @ rates) / R
    y[reg.spec("sv.port.m_dot").indices] = mass_rate
    y[reg.spec("sv.port.h_instream").indices] = h
    y[reg.spec("sv.port.h_outflow").indices] = h
    for key, rate in zip(he.keys, rates): yp[reg.spec(key).indices] = rate
    assert abs(volume.residual(0., y, yp, ctx)[0]) < 1e-12
    q = volume.wall_heat(0., y, ctx)
    u = rho * h - 6.3e6
    yn = y.copy(); dt = 1e-4
    for key, rate in zip(he.keys, rates): yn[reg.spec(key).indices] += rate * dt
    he.bind(dt, yn, ctx)
    hn = float(he.enthalpy(6.3e6, 600.)); un = float(he.density(6.3e6, hn)) * hn - 6.3e6
    assert q == pytest.approx((un - u) / dt - mass_rate * h, rel=1e-5)


@pytest.fixture
def reacting_system():
    inputs = water_ingress_inputs([
        "config/assumptions/test_only_transient_inputs.yaml", "config/calibration/s0_pressure_loss_K.yaml"])
    built = build_system(inputs, mode="steady")
    y = built.system.registry.initial_state()
    y[built.system.registry.spec("primary.w_H2O").indices] = .03
    built.system.bind(0., y)
    return built, y


def test_reaction_absorbs_heat_from_graphite_not_fuel(reacting_system):
    built, y = reacting_system
    solid = built.parts["solid"]
    q = built.parts["core"].solid_sources[0](0., y, built.system.context)
    fuel = sum(float(q[sl].sum()) for key, sl in solid.slices.items() if len(key) == 2 and key[1] == "fuel")
    block = sum(float(q[sl].sum()) for key, sl in solid.slices.items() if len(key) == 2 and key[1] == "block")
    assert fuel == 0. and block < 0.


def test_reaction_heat_is_in_the_sensible_energy_ledger(reacting_system):
    built, y = reacting_system
    q = built.parts["reaction"].heat_from_solid(0., y, built.system.context)
    assert q > 0.
    assert built.balance.energy_sources["reaction_chemical_energy_W"](0., y) == pytest.approx(-q)


def test_finite_irradiation_history_has_consistent_initial_rates(monkeypatch):
    solid = NS(n=1, grid_size=2, columns=[NS(label="average", fuel=np.array([True]))],
               slices={("average", "fuel"): slice(0, 1), ("average", "block"): slice(1, 2)})

    def make(steady):
        return FissionDecayCorePower(solid, {"type": "custom", "axial_fraction": [1.],
                                            "channel_fraction": {"average": 1.}},
                                     P_total0=100., fission="specified", fission_signal=Constant(1.),
                                     decay_groups=DecayHeatGroups((.05,), (.1,)),
                                     history={"type": "constant", "duration_s": 1.}, steady=steady)

    class Decay(Component):
        def __init__(self, power): self.name, self.power = "decay", power
        def register(self, reg): self.power.register(reg)
        def residual(self, t, y, yp, ctx): return self.power.residual(t, y, yp, ctx)
        def residual_ids(self): return self.power.residual_ids()
        def residual_scales(self): return self.power.residual_scales()

    bs = NS(system=SystemAssembly([Decay(make(True))]), inputs=None)
    bt = NS(system=SystemAssembly([Decay(make(False))]))
    initial = bs.system.registry.initial_state()
    steady = NS(built=bs, y=initial)
    settings = NS(newton=NewtonOptions(), sparse_jacobian=False, steady_residual_max=1e-6)
    monkeypatch.setattr(simulation, "steady_parameters", lambda *a: {})
    monkeypatch.setattr(simulation, "build_system", lambda *a, **kw: bt)
    verified = simulation.verify_steady(steady, settings)
    assert np.array_equal(verified.y, initial)
    assert verified.initial_ydot[0] == pytest.approx(.1 * np.exp(-.1))
    assert verified.residual_norm < 1e-6


def test_transient_cli_returns_failure_for_failed_verdict(monkeypatch):
    import main
    report = NS(judgement={"pass": False, "conservation_pass": True, "range_pass": True, "acceptance": {}},
                verification_status=lambda: {"code_complete": True, "data_validated": False,
                                             "unvalidated_inputs_[가정]": []})
    monkeypatch.setattr(transient, "run_transient_scenario", lambda *a, **kw: report)
    args = NS(transient="example", condition=None, assumptions=[], config_dir=None, output_dir=None)
    assert main.run_transient_cli(args) == 3


def test_initial_rate_initialization_still_rejects_thermal_drift(monkeypatch):
    class Thermal(Component):
        name = "thermal"
        def register(self, reg):
            reg.register("thermal.T", kind="differential", unit="K", initial=600., scale=1.)
        def residual(self, t, y, yp, ctx): return yp - 1.
        def residual_ids(self): return ("thermal.energy",)
        def residual_scales(self): return np.ones(1)

    built = NS(system=SystemAssembly([Thermal()]), inputs=None)
    steady = NS(built=built, y=built.system.registry.initial_state())
    settings = NS(newton=NewtonOptions(), sparse_jacobian=False, steady_residual_max=1e-6)
    monkeypatch.setattr(simulation, "steady_parameters", lambda *a: {})
    monkeypatch.setattr(simulation, "build_system", lambda *a, **kw: built)
    with pytest.raises(simulation.SimulationFailure, match="transient residual"):
        simulation.verify_steady(steady, settings)


def test_device_transient_results_keep_the_verdict_and_event_kind(capsys):
    from hamster.results import describe
    ds = NS(path="case_outputs.csv", names=["T"], time=np.array([0., 1.]), meta={
        "scenario": "case", "condition": "trip",
        "judgement": {"pass": True, "conservation_pass": True, "range_pass": True,
                      "acceptance": {"fuel_temperature_max_K": {"computed_max": 700., "limit": 1000., "pass": True}}},
        "events": [{"name": "trip", "action": "main_circulator.trip", "fired_at": .5}],
        "summary_final": {"fuel_temperature_max_K": 690.}})
    describe(ds)
    output = capsys.readouterr().out
    assert "PASS" in output and "FAIL" not in output
    assert "main_circulator.trip" in output and "700" in output and "690" in output
    assert "무외란 유지 계산" not in output


def test_terminal_event_fires_after_integration_and_cascades(monkeypatch):
    from system.signals import Step

    reg = StateRegistry()
    reg.register("x", kind="differential", unit="-", initial=0., scale=1.)
    reg.register("rate", kind="algebraic", unit="1/s", initial=0., scale=1.)
    source = Step(.15, 0., 1.)
    calls = []

    def residual(t, y, yp):
        rate = 2. if calls else source(t)
        return np.array([yp[0] - y[1], y[1] - rate])

    def action(t):
        calls.append(t)

    system = NS(registry=reg, residual=residual, residual_scales=lambda: np.ones(2),
                outputs=lambda t, y: {"rate": y[1]})
    built = NS(system=system, actions={"stop": action, "cascade": lambda t: None},
               breakpoints=lambda lo, hi: tuple(t for t in source.breakpoints if lo < t < hi))
    monkeypatch.setattr(transient.conservation, "transient_balance", lambda *a, **kw: {})
    scheduled = transient.Event("terminal", "stop", time_s=.1, delay_s=.2, required=True)
    cascade = transient.Event("cascade", "cascade", trigger={"output": "rate", "above": 1.5})
    result = transient.integrate(built, reg.initial_state(),
                                 transient.TransientSettings(.3, .01, 1e-4, 1e-4, .2),
                                 [scheduled, cascade], pattern=np.ones((2, 2), bool), log=lambda *a: None)
    np.testing.assert_allclose(result.y[result.t == .15], [[0., 1.]], atol=1e-10)
    np.testing.assert_allclose(result.y[-1], [.15, 2.], atol=1e-9)
    assert calls == [.3] and scheduled.fired_at == cascade.detected_at == cascade.fired_at == .3


def test_invalid_threshold_and_duplicate_event_rejected():
    built = NS(actions={"trip": None})
    event = {"name": "trip", "action": "trip", "trigger": {"output": "flow", "below": np.nan}}
    with pytest.raises(ValueError, match="trigger threshold must be finite"):
        transient.parse_events(NS(condition={"events": [event]}), built)
    event["trigger"]["below"] = 0.
    with pytest.raises(ValueError, match="nonempty and unique"):
        transient.parse_events(NS(condition={"events": [event, event]}), built)


def test_verdict_checks_peak_energy_species_and_required_event(monkeypatch):
    monkeypatch.setattr(transient, "summary", lambda *a: {})
    report = _report({}, [600., 600.])
    report.result.balance.update(energy_error_rel_max=.1, energy_error_rel_end=0., species_error_rel_max=.02)
    event = transient.Event("scram", "scram", required=True)
    report.result.events.append(event)
    verdict = transient.judge(report)
    assert not verdict["pass"] and not verdict["events_pass"]
    assert not verdict["conservation"]["energy_error_rel_max"]["pass"]
    assert not verdict["conservation"]["species_error_rel_max"]["pass"]
    report.result.balance.update(energy_error_rel_max=0., species_error_rel_max=0.)
    event.fired_at = 1.
    assert transient.judge(report)["pass"]


def test_break_and_check_valve_sparsity_keeps_dormant_dependencies(monkeypatch):
    inputs = load_inputs("transient_cases", "break_depressurization", assumptions=[
        "config/assumptions/mhtgr350_literature_estimates.yaml", "config/calibration/s0_pressure_loss_K.yaml",
    ])
    built = build_system(inputs)
    system = built.system
    reg = system.registry
    monkeypatch.setattr(simulation, "residual_pattern", lambda *a, **kw: np.eye(reg.size, dtype=bool))
    pattern = simulation.jacobian_pattern(system, 0., reg.initial_state(), np.zeros(reg.size))
    brk = next(comp for comp in system.components if comp.name == "break")
    valve = built.parts["mc_inlet_mlsv_valve"]
    ids = system.residual_ids()
    assert pattern[ids.index("break.discharge"), reg.spec(brk.port.p).indices].all()
    assert pattern[ids.index("break.discharge"), reg.spec(brk.port.h_outflow).indices].all()
    for port in valve.ports().values():
        assert pattern[ids.index(valve.key("stroke")), reg.spec(port.p).indices].all()
