from functools import partial

import numpy as np
import pytest
from scipy import sparse

from interfaces.component import Component
from interfaces.ports import FluidStreamPort
from system.assembly import SystemAssembly
from system.connections import StreamJunction, ideal_fluid_stream_junction_residual


class Endpoint(Component):
    def __init__(self, name):
        self.port = FluidStreamPort(f"{name}.p", f"{name}.m", f"{name}.h_out",
                                    f"{name}.h_in")

    def register(self, registry):
        for key, unit in ((self.port.p, "Pa"), (self.port.m_dot, "kg/s"),
                          (self.port.h_outflow, "J/kg"),
                          (self.port.h_instream, "J/kg")):
            registry.register(key, kind="algebraic", initial=1.0, unit=unit)

    def residual(self, t, y, ydot, context):
        return np.empty(0)

    def ports(self):
        return {"fluid": self.port}


def test_same_port_cannot_enter_two_named_junctions():
    a, b = Endpoint("a"), Endpoint("b")
    junctions = [StreamJunction(name, (a.port, b.port), 1e-6, 1, 1, 1)
                 for name in ("first", "second")]
    with pytest.raises(ValueError, match=r"Port .*connection\[0\].*connection\[1\]"):
        SystemAssembly([a, b], connections=junctions)


def test_port_use_guard_includes_legacy_partial_connections():
    a, b = Endpoint("a"), Endpoint("b")
    junction = StreamJunction("first", (a.port, b.port), 1e-6, 1, 1, 1)
    legacy = partial(ideal_fluid_stream_junction_residual,
                     ports=(a.port, b.port), mass_flow_epsilon=1e-6)
    with pytest.raises(ValueError, match="used by connection"):
        SystemAssembly([a, b], connections=[junction, legacy])


def test_opaque_connection_cannot_bypass_port_ownership_check():
    with pytest.raises(TypeError, match="declare ports"):
        SystemAssembly([], connections=[lambda y, registry: np.empty(0)])


def test_assembly_reuses_validated_stream_junction(monkeypatch):
    class HalfEndpoint(Endpoint):
        def residual(self, t, y, ydot, context):
            return np.zeros(2)

    a, b = HalfEndpoint("a"), HalfEndpoint("b")
    junction = StreamJunction("loop", (a.port, b.port), 1e-6, 1, 1, 1)
    system = SystemAssembly([a, b], connections=[junction])
    state = np.array([1., -2., 4., 5., 1., 2., 5., 4.])
    expected = junction(state, system.registry)

    def unexpected(*args):
        raise AssertionError("port validation")

    monkeypatch.setattr("system.connections.validate_stream_junction", unexpected)
    np.testing.assert_array_equal(system.residual(0.0, state, np.zeros(8))[-4:], expected)
    with pytest.raises(AssertionError, match="port validation"):
        junction(state, system.registry)


def test_cached_metadata_keeps_trial_checks_and_handles_dynamic_scales():
    class Block(Component):
        def __init__(self, name):
            self.name = name
            self.values = [0.0]
            self.scale = 1.0
            self.scale_calls = 0

        def register(self, registry):
            registry.register(self.name, kind="algebraic", initial=1.0, unit="1")

        def residual(self, t, y, ydot, context):
            return self.values

        def residual_scales(self):
            self.scale_calls += 1
            return [self.scale]

    a, b = Block("a"), Block("b")
    system = SystemAssembly([a, b], cache_residual_metadata=True)
    _, ids, scales = system.residual_details(0, [1, 1], [0, 0])
    scales[0] = 9.0
    assert system.residual_scales().tolist() == [1.0, 1.0]
    assert ids == ("a[0].R[0]", "b[1].R[0]") and a.scale_calls == b.scale_calls == 1

    a.values = [np.nan]
    with pytest.raises(FloatingPointError, match="Non-finite residual"):
        system.residual(0, [1, 1], [0, 0])
    a.values, b.values = [], [0.0, 0.0]
    with pytest.raises(ValueError, match="residual length changed"):
        system.residual(0, [1, 1], [0, 0])

    a.values, b.values = [0.0], [0.0]
    system.trial_hooks.append(lambda t, y, ctx: setattr(a, "scale", float(y[0])))
    assert system.residual_scales(y=[2., 1.]).tolist() == [2.0, 1.0]
    assert system.residual_scales(y=[3., 1.]).tolist() == [3.0, 1.0]


def test_preflight_rejects_square_but_rank_deficient_system():
    class Dependent(Component):
        def register(self, registry):
            for name in ("x", "y"):
                registry.register(name, kind="algebraic", initial=0.0, unit="1")

        def residual(self, t, y, ydot, context):
            return np.array([y[0] + y[1], 2 * (y[0] + y[1])])

    system = SystemAssembly([Dependent()])
    y = system.registry.initial_state()
    assert system.residual(0.0, y, np.zeros_like(y)).size == y.size
    with pytest.raises(ValueError, match="rank 1/2"):
        system.validate_for_solve(0.0, y, np.zeros_like(y), cj=1.0)
    with pytest.raises(ValueError, match="numerically singular"):
        system.validate_for_solve(0.0, y, np.zeros_like(y), cj=1.0,
                                  jacobian_sparsity=np.ones((2, 2), dtype=bool))


def test_sparse_preflight_accepts_full_rank_system():
    class Independent(Component):
        def register(self, registry):
            for name in ("x", "y"):
                registry.register(name, kind="algebraic", initial=0.0, unit="1")

        def residual(self, t, y, ydot, context):
            return y - np.array([1.0, 2.0])

    system = SystemAssembly([Independent()])
    y = system.registry.initial_state()
    diagnostic = system.validate_for_solve(
        0.0, y, np.zeros_like(y), cj=1.0,
        jacobian_sparsity=sparse.eye(2, format="csc"),
    )
    assert diagnostic.rank == diagnostic.size == 2
    assert diagnostic.condition is None
