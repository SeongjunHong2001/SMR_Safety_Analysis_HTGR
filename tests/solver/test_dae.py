import numpy as np
import pytest

from solvers import DASSL, DASSLPrototype, IntegrationFailure
from solvers.initialization import consistent_initialize


def test_consistent_initializer_meets_the_absolute_postcheck_for_large_initial_residual():
    # Relative Newton stopping used to leave about 2.9e-9 here, above the
    # integrator's 1.1e-9 consistency criterion. The exact algebraic root is 1000.
    result = DASSL().solve(lambda t, y, yp: np.array([y[0] ** 2 - 1e6]),
                           t_span=(0, 1), y0=[2000.0], differential_mask=[False])
    np.testing.assert_array_equal(result.y[:, 0], np.full(len(result.t), 1000.0))


def test_dassl_rejects_nonvector_initial_residual():
    with pytest.raises(ValueError, match="1-D vector"):
        DASSL().solve(
            lambda t, y, yp: np.array([[yp[0] + y[0]]]),
            t_span=(0.0, 1.0), y0=[1.0], ydot0=[-1.0],
        )

def test_linear_index1_dae():
    # x'=-2x, z=3x; exact x=e^-2t, z=3e^-2t
    def residual(t,y,ydot):
        x,z=y
        return np.array([ydot[0]+2*x, z-3*x])
    y0, yp0 = consistent_initialize(residual, 0.0,
                                     np.array([1.0, 0.0]),
                                     np.array([True,False]))
    assert np.allclose(y0, [1.0,3.0], atol=1e-8)
    assert abs(yp0[0]+2) < 1e-8
    res=DASSLPrototype(dt=0.025,max_order=2).solve(
        residual,t_span=(0,1),y0=y0,ydot0=yp0)
    expected=np.exp(-2)
    assert abs(res.y[-1,0]-expected) < 0.004
    assert abs(res.y[-1,1]-3*res.y[-1,0]) < 1e-8
    assert np.all(np.diff(res.t)>0)


def test_adaptive_stiff_dae_with_exact_solution_and_analytic_jacobian():
    stiffness = 1e5
    jacobian_calls = []

    def residual(t, y, yp):
        x, z = y
        return np.array([yp[0] + stiffness * (x - z) + np.sin(t), z - np.cos(t)])

    def jacobian(t, y, yp, cj):
        jacobian_calls.append(cj)
        return np.array([[stiffness + cj, -stiffness], [0.0, 1.0]])

    def solve(rtol):
        return DASSL(dt=0.3, rtol=rtol, atol=[1e-8, 1e-9], max_step=0.4).solve(
            residual, t_span=(0.0, 5.037), y0=[1.0, 0.0],
            differential_mask=[True, False], jacobian=jacobian,
        )

    loose = solve(1e-3)
    tight = solve(1e-6)
    steps = np.diff(tight.t)
    assert tight.t[-1] == 5.037
    assert np.all(steps > 0)
    assert steps.max() <= 0.4 + 1e-14
    assert not np.allclose(steps, steps[0])
    assert set(tight.orders) == {1, 2, 3, 4, 5}
    assert tight.error_test_failures > 0
    assert np.all(tight.error_norms <= 1.0)
    assert jacobian_calls
    assert np.allclose(tight.y[:, 1], np.cos(tight.t), atol=1e-9)

    def max_error(result):
        return np.max(np.abs(result.y[:, 0] - np.cos(result.t)))

    assert max_error(tight) < min(5e-6, max_error(loose) / 5)
    for t, y, yp in zip(tight.t, tight.y, tight.ydot):
        assert np.max(np.abs(residual(t, y, yp))) < 2e-6


def test_retries_when_newton_predictor_leaves_residual_domain():
    def residual(t, y, yp):
        if abs(y[0] - np.cos(t)) > 0.15:
            raise FloatingPointError("trial state outside domain")
        return yp + 1e4 * (y - np.cos(t)) + np.sin(t)

    solver = DASSL(dt=0.8)
    result = solver.solve(residual, t_span=(0.0, 2.0), y0=[1.0])
    assert result.newton_failures > 0
    assert result.t[-1] == 2.0
    assert np.allclose(result.y[:, 0], np.cos(result.t), atol=5e-5)
    with pytest.raises(IntegrationFailure, match="trial state outside domain"):
        DASSL(dt=0.8, min_step=0.8).solve(residual, t_span=(0.0, 2.0), y0=[1.0])


def test_small_step_with_nonlinear_derivative_uses_scaled_difference():
    result = DASSL(dt=1e-12, atol=1e-15).solve(
        lambda t, y, yp: np.exp(yp) - 2.0,
        t_span=(0.0, 1e-12), y0=[0.0], ydot0=[np.log(2)],
    )
    assert result.ydot[-1, 0] == pytest.approx(np.log(2), abs=1e-9)
    assert result.y[-1, 0] == pytest.approx(1e-12 * np.log(2), abs=1e-20)


def test_backward_integration_with_tiny_residual_scale():
    result = DASSL(rtol=1e-7).solve(
        lambda t, y, yp: 1e-20 * (yp - y), t_span=(0.0, -3.0), y0=[1.0],
    )
    assert np.all(np.diff(result.t) < 0)
    assert result.t[-1] == -3.0
    assert result.ydot[0, 0] == pytest.approx(1.0)
    assert np.allclose(result.y[:, 0], np.exp(result.t), atol=5e-7, rtol=0.0)

@pytest.mark.parametrize('span, expected_times', [
    ((0., .95), [0., .3, .6, .9, .95]),
    ((0., .9), [0., .3, .6, .9]),
    ((1., .05), [1., .7, .4, .1, .05]),
])
def test_fixed_backward_euler_solves_dae_on_requested_grid(span, expected_times):
    residual_times = set()

    def residual(t, y, yp):
        residual_times.add(t)
        return np.array([yp[0] + 2 * y[0], y[1] - 3 * y[0]])

    solver = DASSL(method='BackwardEuler', dt=.3, rtol=1e-10, atol=1e-12)
    result = solver.solve(residual, t_span=span, y0=[1., 0.], differential_mask=[True, False])
    np.testing.assert_allclose(result.t, expected_times, rtol=0, atol=1e-15)
    np.testing.assert_allclose(result.y[1:, 0], result.y[:-1, 0] / (1 + 2 * np.diff(result.t)), rtol=1e-10)
    np.testing.assert_allclose(result.y[:, 1], 3 * result.y[:, 0], rtol=1e-10)
    assert result.t[-1] == span[1]
    assert residual_times == set(result.t)
    assert np.all(result.orders == 1)
    assert np.isnan(result.error_norms).all() and result.rejected_steps == 0


def test_fixed_backward_euler_reports_newton_failure_at_requested_step():
    def residual(t, y, yp):
        if t > .2:
            raise FloatingPointError('outside the model domain')
        return yp + y

    events = []
    solver = DASSL(method='BackwardEuler', dt=.3)
    with pytest.raises(IntegrationFailure, match='Backward Euler step failed.*outside the model domain'):
        solver.solve(residual, t_span=(0., 1.), y0=[1.], ydot0=[-1.], progress=events.append)
    assert [e['phase'] for e in events] == ['initializing', 'started', 'rejected']
    assert events[-1]['attempted_t'] == .3 and not events[-1]['will_retry']


def test_failed_reused_factorization_retries_with_damped_newton(monkeypatch):
    from solvers.newton import NewtonFailure

    solver = DASSL(dt=.01, rtol=1.e-5, atol=1.e-7, jacobian_reuse=True)
    calls = []

    def failed(*args, **kwargs):
        calls.append(1)
        raise NewtonFailure("stale factorization")

    monkeypatch.setattr(solver, "_correct_reuse", failed)
    result = solver.solve(lambda t, y, yp: yp + y, t_span=(0., .1), y0=[1.], ydot0=[-1.],
                          jacobian_sparsity=[[True]])
    assert calls and result.newton_failures == 0
    np.testing.assert_allclose(result.y[-1], [np.exp(-.1)], rtol=5.e-4)

def test_solver_retries_same_step_with_newly_observed_sparse_couplings():
    solver = DASSL(dt=.01, rtol=1.e-6, atol=1.e-7, jacobian_reuse=True)
    probes = []

    def update(t, y, yp):
        probes.append(t)
        return np.array([[False, True], [True, False]])

    result = solver.solve(lambda t, y, yp: np.array([y[1] - t, yp[0] + y[0]]),
                          t_span=(0., .1), y0=[0., 0.], ydot0=[0., 0.],
                          jacobian_sparsity=np.eye(2, dtype=bool), sparsity_update=update)
    assert probes == [.01]
    assert result.t[1] == .01
    np.testing.assert_allclose(result.y[-1], [0., .1], atol=1.e-9)
