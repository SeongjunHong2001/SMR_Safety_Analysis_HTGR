"""물리모델 순회는 residual 평가 순서일 뿐 시간전진 순서가 아님."""
from collections.abc import Mapping
from dataclasses import dataclass
from functools import partial
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from interfaces.contracts import SimulationContext
from interfaces.ports import FluidPort, FluidStreamPort, ThermalPort
from interfaces.state_registry import StateRegistry
from models.thermal_link import ThermalLink
from solvers.jacobian import finite_difference_jacobian
from system.connections import StreamJunction, validate_port, validate_stream_junction


@dataclass(frozen=True)
class JacobianDiagnostic:
    rank: int
    size: int
    condition: float | None
    singular_values: np.ndarray | None
    residual_ids: tuple[str, ...]


@dataclass(frozen=True)
class _ResidualLayout:
    lengths: tuple[int, ...]
    ids: tuple[str, ...]
    scales: np.ndarray


class SystemAssembly:
    def __init__(self, components, *, context=None, connections=(), thermal_links=(),
                 cache_residual_metadata=False):
        """Assemble components, fluid connections and derived thermal links."""
        self.components = tuple(components)
        self.connections = tuple(connections)
        self.thermal_links = tuple(thermal_links)
        if any(not isinstance(link, ThermalLink) for link in self.thermal_links):
            raise TypeError("thermal_links must contain ThermalLink instances")
        rate_keys = [key for link in self.thermal_links for key in link.rate_keys]
        if len(set(rate_keys)) != len(rate_keys):
            raise ValueError("Duplicate ThermalLink heat-rate keys")
        self.trial_hooks = []          # f(t, y, context): 시도 상태를 provider에 결합 (예: 전역 혼합 조성)
        self.registry = StateRegistry()
        self._component_columns = []
        self.jacobian_sparsity = None
        for component in self.components:
            start = self.registry.size
            component.register(self.registry)
            self._component_columns.append(np.arange(start, self.registry.size))
        self.registry.freeze()
        if context is None:
            self.context = (SimulationContext(self.registry) if self.thermal_links
                            else self.registry)
        elif isinstance(context, SimulationContext):
            self.context = SimulationContext(
                self.registry, config=context.config, scenario=context.scenario,
                providers=context.providers, heat_rates=context.heat_rates,
            )
        else:
            self.context = context
        if self.thermal_links and not isinstance(self.context, SimulationContext):
            raise TypeError("ThermalLink assembly requires SimulationContext")
        if self.thermal_links and set(rate_keys) & set(self.context.heat_rates):
            raise ValueError("ThermalLink heat-rate key conflicts with context")
        for component in self.components:
            for port in component.ports().values():
                validate_port(port, self.registry)
        connection_ports = tuple(self._connection_ports(connection)
                                 for connection in self.connections)
        for connection, ports in zip(self.connections, connection_ports):
            if not callable(connection):
                raise TypeError("Connections must be callable")
            for port in ports:
                validate_port(port, self.registry)
            validator = getattr(connection, "validate", None)
            if validator is not None:
                if not callable(validator):
                    raise TypeError("Connection validate must be callable")
                validator(self.registry)
            elif isinstance(connection, partial) and "ports" in (connection.keywords or {}):
                validate_stream_junction(ports, self.registry)
        self._validate_unique_connection_ports(connection_ports)
        self._component_labels = tuple(f"{comp.name}[{i}]" for i, comp in enumerate(self.components))
        self._connection_labels = tuple(f"connection[{i}]" for i in range(len(self.connections)))
        self._connection_residuals = tuple(
            conn._evaluate_validated if type(conn) is StreamJunction else conn
            for conn in self.connections
        )
        self._cache_residual_metadata = cache_residual_metadata
        self._residual_layout = None

    @staticmethod
    def _connection_ports(connection):
        if isinstance(connection, partial):
            arguments = connection.keywords or {}
            if "ports" in arguments:
                ports = tuple(arguments["ports"])
            elif "a" in arguments and "b" in arguments:
                ports = (arguments["a"], arguments["b"])
            else:
                raise TypeError("Connections must declare ports or both a and b")
        else:
            ports = getattr(connection, "ports", None)
            if callable(ports):
                ports = ports()
            if ports is None:
                raise TypeError("Connections must declare ports")
            if isinstance(ports, Mapping):
                ports = ports.values()
            ports = tuple(ports)
        if not ports:
            raise ValueError("Connections must declare at least one port")
        return ports

    def _validate_unique_connection_ports(self, connection_ports):
        """A flow or heat-rate port may belong to only one connection."""
        owners = {}
        for index, ports in enumerate(connection_ports):
            for port in ports:
                if isinstance(port, (FluidPort, FluidStreamPort)):
                    key = ("fluid", self.registry.resolve(port.m_dot))
                    label = port.m_dot
                elif isinstance(port, ThermalPort):
                    key = ("thermal", self.registry.resolve(port.Q_dot))
                    label = port.Q_dot
                else:
                    continue
                if key in owners:
                    raise ValueError(
                        f"Port {label} is used by connection[{owners[key]}] "
                        f"and connection[{index}]"
                    )
                owners[key] = index

    def residual(self, t, y, ydot):
        return self._evaluate_residual(t, y, ydot)

    def block_sparsity(self, dependencies, *, shared_states=()):
        """Conservative F_y/F_ydot pattern from explicitly declared component dependencies.

        Each residual block may read all states registered by that component,
        its ports, shared states, and the named neighbouring components. The
        builder must declare cross-component/provider/thermal-link reads; they
        cannot be inferred from a derivative at a single operating point.
        Connections may read their declared ports only.
        """
        names = [c.name for c in self.components]
        if len(set(names)) != len(names) or set(dependencies) != set(names):
            raise ValueError("block sparsity needs one dependency entry per component")
        owned = dict(zip(names, self._component_columns))

        def state_columns(keys):
            return [i for key in keys for i in range(self.registry.spec(key).indices.start,
                                                    self.registry.spec(key).indices.stop)]

        def port_columns(ports):
            fields = ("p", "h", "m_dot", "h_outflow", "h_instream", "T", "Q_dot")
            return state_columns(getattr(p, f) for p in ports for f in fields if hasattr(p, f))

        shared = state_columns(shared_states)
        pattern = np.zeros((self.registry.size, self.registry.size), dtype=bool)
        row = 0
        for comp in self.components:
            columns = list(owned[comp.name]) + shared + port_columns(comp.ports().values())
            if hasattr(comp, "connected_ports"):
                columns += port_columns(comp.connected_ports())
            for neighbour in dependencies[comp.name]:
                if neighbour not in owned:
                    raise ValueError(f"unknown sparsity dependency {neighbour!r} for {comp.name}")
                columns += list(owned[neighbour])
            ids = comp.residual_ids()
            if ids is None:
                raise ValueError(f"{comp.name} must declare residual IDs for block sparsity")
            pattern[row:row + len(ids), columns] = True
            row += len(ids)
        for connection in self.connections:
            ids = connection.residual_ids()
            columns = port_columns(self._connection_ports(connection))
            pattern[row:row + len(ids), columns] = True
            row += len(ids)
        if row != self.registry.size:
            raise ValueError("block sparsity residual count must match registry size")
        return pattern

    def residual_details(self, t, y, ydot):
        """Return residual, fixed scalar IDs, and physical residual scales."""
        return self._evaluate_residual(t, y, ydot, details=True)

    def _evaluate_residual(self, t, y, ydot, *, details=False):
        y = np.asarray(y, dtype=float)
        ydot = np.asarray(ydot, dtype=float)
        n = self.registry.size
        if y.shape != (n,) or ydot.shape != (n,):
            raise ValueError(f"Expected y and ydot shape ({n},)")
        # Components must observe one immutable Newton trial. Views avoid copying
        # the global vectors on every residual/Jacobian evaluation.
        trial_y, trial_ydot = y.view(), ydot.view()
        trial_y.setflags(write=False)
        trial_ydot.setflags(write=False)
        self.bind(t, trial_y)
        trial_context = self._trial_context(t, trial_y)
        r_parts = [self._residual_part(comp.residual(t, trial_y, trial_ydot, trial_context), label)
                   for comp, label in zip(self.components, self._component_labels)]
        r_parts.extend(self._residual_part(conn(trial_y, self.registry), label)
                       for conn, label in zip(self._connection_residuals, self._connection_labels))
        r = np.concatenate(r_parts) if r_parts else np.empty(0)
        if r.size != n:
            raise ValueError(f"DAE is not square: {n} unknowns, {r.size} residuals")
        lengths = tuple(part.size for part in r_parts)
        layout = self._residual_layout
        if not self._cache_residual_metadata or self.trial_hooks:
            # Trial hooks can bind composition-dependent properties and scales.
            layout = self._make_residual_layout(lengths)
        elif layout is None:
            # Legacy components can leave their equation count implicit until the first evaluation.
            layout = self._residual_layout = self._make_residual_layout(lengths)
        elif lengths != layout.lengths:
            labels = self._component_labels + self._connection_labels
            for label, size, expected in zip(labels, lengths, layout.lengths):
                if size != expected:
                    raise ValueError(f"{label} residual length changed from {expected} to {size}")
        return (r, layout.ids, layout.scales.copy()) if details else r

    def _make_residual_layout(self, lengths):
        ids, scales = [], []
        blocks = self.components + self.connections
        labels = self._component_labels + self._connection_labels
        for block, label, length in zip(blocks, labels, lengths):
            part_ids, part_scales = self._metadata(block, label, length)
            ids.extend(part_ids)
            scales.extend(part_scales)
        if len(set(ids)) != len(ids):
            raise ValueError("Duplicate residual IDs in global assembly")
        return _ResidualLayout(lengths, tuple(ids), np.asarray(scales))

    def bind(self, t, y):
        """trial hook 실행 (provider에 현재 시도 상태 결합). 진단 함수도 상태를 바꿀 때 부른다."""
        for hook in self.trial_hooks:
            hook(t, y, self.context)

    def _trial_context(self, t, y):
        if self.trial_hooks:
            self.bind(t, y)
        if not self.thermal_links:
            return self.context
        rates = dict(self.context.heat_rates)
        for link in self.thermal_links:
            exchange = link.evaluate(t, y, self.context)
            a_key, b_key = link.rate_keys
            rates[a_key], rates[b_key] = exchange.to_a, exchange.to_b
        return self.context.with_heat_rates(rates)

    @staticmethod
    def _metadata(source_object, source, length):
        ids_method = getattr(source_object, "residual_ids", None)
        scale_method = getattr(source_object, "residual_scales", None)
        declared_ids = ids_method() if callable(ids_method) else None
        declared_scales = scale_method() if callable(scale_method) else None
        ids = tuple(f"{source}.R[{i}]" for i in range(length)) if declared_ids is None else tuple(declared_ids)
        scales = np.ones(length) if declared_scales is None else np.asarray(declared_scales, dtype=float)
        if len(ids) != length or len(set(ids)) != len(ids) or any(not isinstance(i, str) or not i for i in ids):
            raise ValueError(f"{source}: residual IDs must be unique and match residual length")
        if scales.shape != (length,) or not np.all(np.isfinite(scales)) or np.any(scales <= 0):
            raise ValueError(f"{source}: residual scales must be positive and match residual length")
        return ids, scales

    def residual_ids(self, t=0.0, y=None, ydot=None):
        y = self.registry.initial_state() if y is None else y
        ydot = np.zeros(self.registry.size) if ydot is None else ydot
        return self.residual_details(t, y, ydot)[1]

    def residual_scales(self, t=0.0, y=None, ydot=None):
        y = self.registry.initial_state() if y is None else y
        ydot = np.zeros(self.registry.size) if ydot is None else ydot
        return self.residual_details(t, y, ydot)[2]

    def diagnose_jacobian(self, t, y, ydot, *, cj=0.0):
        """Rank/condition of diag(1/s_R)(F_y+cj F_ydot)diag(s_y)."""
        y = np.asarray(y, dtype=float)
        ydot = np.asarray(ydot, dtype=float)
        if not np.isfinite(cj):
            raise ValueError("cj must be finite")
        _, ids, residual_scales = self.residual_details(t, y, ydot)
        state_scales = self.registry.scale_vector()
        scaled_y = y / state_scales

        def scaled_residual(z):
            delta = (z - scaled_y) * state_scales
            return self.residual(t, y + delta, ydot + cj * delta) / residual_scales

        jacobian = finite_difference_jacobian(scaled_residual, scaled_y,
                                               step_scales=1.0)
        singular_values = np.linalg.svd(jacobian, compute_uv=False)
        tolerance = max(jacobian.shape) * np.finfo(float).eps * singular_values[0]
        rank = int(np.count_nonzero(singular_values > tolerance))
        condition = (float(singular_values[0] / singular_values[-1])
                     if singular_values[-1] > 0 else float("inf"))
        return JacobianDiagnostic(rank, y.size, condition, singular_values, ids)

    def validate_for_solve(self, t, y, ydot, *, cj, jacobian_sparsity=None):
        """Check the local iteration matrix before time integration.

        With a sparsity pattern, check structural rank and sparse numerical
        factorization. Its condition number and singular values are not computed.
        """
        if jacobian_sparsity is None:
            diagnostic = self.diagnose_jacobian(t, y, ydot, cj=cj)
            if diagnostic.rank != diagnostic.size:
                raise ValueError(
                    f"DAE iteration Jacobian is rank deficient at t={t}: "
                    f"rank {diagnostic.rank}/{diagnostic.size} (cj={cj})"
                )
            return diagnostic

        if not np.isfinite(cj):
            raise ValueError("cj must be finite")
        y = np.asarray(y, dtype=float)
        ydot = np.asarray(ydot, dtype=float)
        _, ids, residual_scales = self.residual_details(t, y, ydot)
        state_scales = self.registry.scale_vector()
        scaled_y = y / state_scales

        def scaled_residual(z):
            delta = (z - scaled_y) * state_scales
            return self.residual(t, y + delta, ydot + cj * delta) / residual_scales

        jacobian = finite_difference_jacobian(
            scaled_residual, scaled_y, step_scales=1.0,
            sparsity=jacobian_sparsity,
        )
        jacobian.eliminate_zeros()
        rank = sparse.csgraph.structural_rank(jacobian)
        if rank != y.size:
            raise ValueError(
                f"DAE iteration Jacobian is structurally rank deficient at t={t}: "
                f"rank {rank}/{y.size} (cj={cj})"
            )
        try:
            splu(jacobian)
        except RuntimeError as exc:
            raise ValueError(
                f"DAE iteration Jacobian is numerically singular at t={t} (cj={cj})"
            ) from exc
        return JacobianDiagnostic(y.size, y.size, None, None, ids)

    @staticmethod
    def _residual_part(values, source):
        values = np.asarray(values, dtype=float)
        if values.ndim != 1:
            raise ValueError(f"{source} residual must be a 1-D vector")
        if not np.all(np.isfinite(values)):
            raise FloatingPointError(f"Non-finite residual from {source}")
        return values

    def outputs(self, t, y):
        y = np.asarray(y, dtype=float)
        if y.shape != (self.registry.size,):
            raise ValueError(f"Expected y shape ({self.registry.size},)")
        trial_y = y.view()
        trial_y.setflags(write=False)
        self.bind(t, trial_y)
        trial_context = self._trial_context(t, trial_y)
        out = {}
        for comp in self.components:
            values = comp.outputs(t, trial_y, trial_context)
            if out.keys() & values.keys():
                raise ValueError("Duplicate output names in global assembly")
            out.update(values)
        return out
