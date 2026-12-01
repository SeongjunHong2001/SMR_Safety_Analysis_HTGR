"""Delayed controls must keep the initial operating point and physical history."""
import pytest
import numpy as np

from system.builder import load_inputs
from system.events import PowerSchedule, event_settings
from system.simulation import settings_from_scenario


def test_power_remains_rated_until_event_and_reaches_target():
    schedule = PowerSchedule(350e6, ({'at_s': 400, 'duration_s': 20, 'target_fraction': .8},))
    assert [schedule(t) for t in [0, 10, 399.99, 400]] == [350e6] * 4
    assert schedule(410) == pytest.approx(315e6)
    assert schedule(420) == schedule(600) == 280e6


def test_sequential_ramps_retain_previous_target():
    schedule = PowerSchedule(100, ({'at_s': 10, 'duration_s': 10, 'target_fraction': .8},
                                   {'at_s': 40, 'duration_s': 10, 'target_fraction': .5}))
    assert schedule(30) == 80
    assert schedule(45) == pytest.approx(65)
    assert schedule(60) == 50


@pytest.mark.parametrize('change', [
    {'at_s': -1}, {'duration_s': 0}, {'target_fraction': -1},
    {'target_fraction': float('nan')}, {'type': 'unsupported'}, {'unexpected': True},
    {'at_s': 399}, {'duration_s': 250},
])
def test_bad_events_fail_before_steady_solve(change):
    inputs = load_inputs('power_80_percent')
    inputs.scenario['events'][0].update(change)
    with pytest.raises((ValueError, KeyError)):
        event_settings(inputs, settings_from_scenario(inputs))


def test_events_cannot_be_silently_ignored_by_steady_runner():
    inputs = load_inputs('steady_state')
    inputs.scenario['events'] = [{'type': 'power_ramp'}]
    with pytest.raises(ValueError, match='steady_then_transient'):
        event_settings(inputs, settings_from_scenario(inputs))


def test_both_examples_keep_the_exact_initial_condition_and_calibration_basis():
    base = load_inputs('steady_state', 'system_loop', assumptions=['config/calibration/s0_pressure_loss_K.yaml'])
    for name in ('power_80_percent', 'power_50_percent'):
        inputs = load_inputs(name, assumptions=['config/calibration/s0_pressure_loss_K.yaml'])
        assert inputs.condition == base.condition
        assert inputs.calibrated_junctions == base.calibrated_junctions
        assert event_settings(inputs, settings_from_scenario(inputs))['events'][0]['at_s'] == 400


def test_no_hold_cannot_skip_event_scenario_history():
    from system.simulation import run_scenario
    with pytest.raises(ValueError, match='--no-hold'):
        run_scenario('power_80_percent', hold=False, write=False)


@pytest.mark.parametrize('kind,expected', [('linear', 315e6), ('half_cosine', 315e6), ('previous', 350e6)])
def test_table_signal_interpolation_and_right_side_step(kind, expected):
    from system.events import InputSignal
    signal = InputSignal('core.power', 'W', ((0, 350e6), (400, 350e6), (420, 280e6)), kind)
    assert signal(410) == pytest.approx(expected)
    assert signal(420) == signal(800) == 280e6
    assert signal(399) == 350e6


@pytest.mark.parametrize('data,unit,kind', [
    ([[0, 350e6], [0, 280e6]], 'W', 'linear'),
    ([[1, 350e6], [400, 280e6]], 'W', 'linear'),
    ([[0, 350e6], [400, -1]], 'W', 'linear'),
    ([[0, 350e6], [400, float('nan')]], 'W', 'linear'),
    ([[0, 350e6], [400, 280e6]], 'MW', 'linear'),
    ([[0, 350e6], [400, 280e6]], 'W', 'cubic'),
    ([0, 1], 'W', 'linear'),
])
def test_bad_table_data_fail_early(data, unit, kind):
    from system.events import InputSignal
    with pytest.raises(ValueError):
        InputSignal('core.power', unit, data, kind)


def test_input_conflict_and_initial_mismatch_are_rejected():
    inputs = load_inputs('power_80_percent')
    spec = {'unit': 'W', 'data': [[0, 350e6], [400, 350e6], [420, 280e6]]}
    inputs.scenario['inputs'] = {'core.power': spec}
    with pytest.raises(ValueError, match='conflicting'):
        event_settings(inputs, settings_from_scenario(inputs))
    inputs.scenario.pop('events')
    spec['data'][0][1] = 340e6
    with pytest.raises(ValueError, match='initial steady'):
        event_settings(inputs, settings_from_scenario(inputs))


def test_step_quadrature_uses_left_limit_on_preceding_interval():
    from validation.conservation import _trapezoid
    # q=10 until t=1, q=0 afterwards. Exact integral at t=2 is 10.
    integral = _trapezoid([10, 0, 0], [0, 1, 2], {1: 10})
    np.testing.assert_array_equal(integral, [0, 10, 10])


@pytest.mark.parametrize('target,kind,data,method', [
    ('core.power', 'previous', [[0, 350e6], [1, 349650000]], 'DASSL'),
    ('main_circulator.mass_flow', 'linear', [[0, 157.1], [1, 157.1], [1.2, 156.9429]], 'DASSL'),
    ('core.power', 'previous', [[0, 350e6], [1, 349650000]], 'BackwardEuler'),
])
def test_real_table_runner_preserves_history_and_control_binding(tmp_path, target, kind, data, method):
    import yaml
    from system.builder import ROOT
    from system.simulation import run_scenario
    import shutil
    config = tmp_path / 'config'
    shutil.copytree(ROOT / 'config', config)
    scenario = yaml.safe_load((config / 'scenarios/power_80_percent.yaml').read_text(encoding='utf-8'))
    scenario.pop('events')
    scenario['inputs'] = {target: {'unit': 'W' if target == 'core.power' else 'kg/s',
                                    'interpolation': kind, 'data': data}}
    scenario['solution']['hold_transient'].update(t_end_s=1.0, max_step_s=.5, method=method)
    scenario['solution']['transient'].update(t_end_s=1.5, dt_initial_s=.025, max_step_s=.1, method=method)
    (config / 'scenarios/check_table.yaml').write_text(yaml.safe_dump(scenario), encoding='utf-8')
    report = run_scenario('check_table', config_dir=config, write=False, log=lambda _: None)
    event = report.event_transient
    assert event.result.t[0] == 0 and event.result.t[-1] == 1.5
    assert 1 in event.result.t and np.all(np.diff(event.result.t) > 0)
    assert event.signals[target](1.5) == data[-1][1]
    if target.endswith('mass_flow'):
        assert event.built.parts['main_circulator'].m_dot_set(1.5) == data[-1][1]
    else:
        i = np.flatnonzero(event.result.t == 1)[0]
        # Post-jump row must satisfy the right-side equations, not the old command.
        norm = np.max(np.abs(event.built.system.residual(1, event.result.y[i], event.result.ydot[i]) /
                             event.built.system.residual_scales()))
        assert norm < 1e-6
    assert report.checks['hold_verified']
    assert event.balance['mass_error_rel_max'] < 1e-7
    if method == 'BackwardEuler':
        assert event.result.method == event.segments[0]['method'] == report.hold.result.method
        assert np.all(event.result.orders == 1)
        np.testing.assert_allclose(np.diff(event.result.t[event.result.t >= 1]), .025, rtol=0, atol=1e-15)
