"""Progress reports describe accepted/rejected work without altering integration."""
import numpy as np
import pytest

from solvers import DASSL, IntegrationFailure
from solvers.newton import newton_solve
from system.progress import IntegrationProgress, ProgressOptions, load_progress_options


def test_newton_progress_preserves_solution_and_reports_residuals():
    fun = lambda x: np.array([x[0] ** 2 - 4])
    expected = newton_solve(fun, [3.0])
    events = []
    actual = newton_solve(fun, [3.0], progress=events.append)
    np.testing.assert_array_equal(actual.x, expected.x)
    assert actual.iterations == expected.iterations
    assert [e['iteration'] for e in events] == list(range(actual.iterations + 1))
    assert events[0]['residual_norm'] == 5
    assert events[-1]['residual_norm'] == actual.residual_norm


@pytest.mark.parametrize('span', [(0.0, 1.0), (1.0, 0.0)])
def test_integration_events_match_real_history_and_preserve_results(span):
    residual = lambda t, y, yp: yp + y
    options = dict(t_span=span, y0=[1.0], ydot0=[-1.0])
    solver = DASSL(dt=0.4, rtol=1e-5, atol=1e-9)
    expected = solver.solve(residual, **options)
    events = []
    actual = solver.solve(residual, **options, progress=events.append)
    for key in ('t', 'y', 'ydot', 'orders', 'error_norms', 'newton_iterations'):
        np.testing.assert_array_equal(getattr(actual, key), getattr(expected, key))
    accepted = [e for e in events if e['phase'] == 'accepted']
    rejected = [e for e in events if e['phase'] == 'rejected']
    assert rejected
    assert len(rejected) == actual.rejected_steps == expected.rejected_steps
    np.testing.assert_array_equal([e['t'] for e in accepted], actual.t[1:])
    assert [e['steps'] for e in accepted] == list(range(1, len(actual.t)))
    assert accepted[-1]['t'] == span[1]
    assert accepted[-1]['rejected_steps'] == actual.rejected_steps
    for event in rejected:
        assert event['t'] == actual.t[event['steps']]
        assert event['attempted_t'] != event['t']


def test_only_step_multiples_trigger_periodic_logs(monkeypatch):
    now = [0.0]
    monkeypatch.setattr('system.progress.time.perf_counter', lambda: now[0])
    logs = []
    logger = IntegrationProgress(logs.append, ProgressOptions(3))
    base = dict(t_start=0.0, t_end=3000.0, rejected_steps=0)
    logger(dict(base, phase='started', t=0.0, steps=0))
    # Large simulated-time and wall-time jumps must not produce extra rows.
    for i, t in enumerate([0.1, 200, 1200, 1300, 1400, 1500, 3000], 1):
        now[0] = i * 1000.0
        logger(dict(base, phase='accepted', t=t, steps=i, step=0.1,
                    order=2, error_norm=0.1, newton_iterations=2))
    periodic = [line for line in logs if '] step=' in line]
    assert [line.split('step=')[1].split()[0] for line in periodic] == ['3', '6']
    assert 'completed: step=7 t=3000 s' in logs[-1]


def test_step_count_continues_across_actual_solver_restarts():
    logs, offset = [], 0
    for left, right in [(0, .5), (.5, 1), (1, 1.5)]:
        result = DASSL(dt=.1, max_step=.1).solve(
            lambda t, y, yp: yp, t_span=(left, right), y0=[1.0], ydot0=[0.0],
            progress=IntegrationProgress(logs.append, ProgressOptions(4), step_offset=offset))
        offset += len(result.orders)
    periodic = [line for line in logs if '] step=' in line]
    assert [int(line.split('step=')[1].split()[0]) for line in periodic] == list(range(4, offset + 1, 4))


def test_newton_failure_logs_the_largest_scaled_residual_equation():
    def residual(t, y, yp):
        return np.array([10 * t + y[0], t])

    logs = []
    progress = IntegrationProgress(logs.append, ProgressOptions(1), residual_ids=('large_raw', 'large_scaled'))
    solver = DASSL(method='BackwardEuler', dt=.1, residual_scale=[100, 1])
    with pytest.raises(IntegrationFailure, match='Backward Euler step failed'):
        solver.solve(residual, t_span=(0., .1), y0=[0., 0.], ydot0=[0., 0.], progress=progress)
    assert logs[-1].endswith('equation=large_scaled')


@pytest.mark.parametrize('steps', [-1, 0, True, 1.0, '5', None, float('nan'), float('inf')])
def test_invalid_intervals_are_rejected(steps):
    with pytest.raises(ValueError, match='positive integer'):
        ProgressOptions(steps)


def test_settings_reload_from_file_and_record_effective_hash(tmp_path):
    import hashlib
    path = tmp_path / 'simulation.yaml'
    path.write_text('progress_logging:\n  every_steps: 7\n', encoding='utf-8')
    first = load_progress_options(tmp_path)
    assert first.every_steps == 7
    assert first.settings_file == str(path.resolve())
    assert first.settings_sha256 == hashlib.sha256(path.read_bytes()).hexdigest()
    path.write_text('progress_logging:\n  every_steps: 11\n', encoding='utf-8')
    second = load_progress_options(tmp_path)
    assert second.every_steps == 11 and first.every_steps == 7
    assert second.settings_sha256 != first.settings_sha256


@pytest.mark.parametrize('text', [
    '', 'progress_logging: []', 'other: 5',
    'progress_logging: {every_steps: 0}',
    'progress_logging: {every_steps: true}',
    'progress_logging: {every_steps: 1.5}',
    'progress_logging: {every_steps: 5, every_seconds: 1}',
    'progress_logging: [',
])
def test_invalid_settings_fail_without_silent_defaults(tmp_path, text):
    (tmp_path / 'simulation.yaml').write_text(text, encoding='utf-8')
    with pytest.raises(ValueError):
        load_progress_options(tmp_path)


def test_missing_settings_fail_without_silent_defaults(tmp_path):
    with pytest.raises(FileNotFoundError):
        load_progress_options(tmp_path)
