"""residual 벡터를 유한차분해 야코비안 행렬을 구한다."""
from dataclasses import dataclass

import numpy as np
from scipy import sparse


@dataclass(frozen=True)
class _SparseColoring:
    pattern: sparse.csc_matrix
    groups: tuple[np.ndarray, ...]


def prepare_sparsity(sparsity):
    """Snapshot the pattern and color it once for repeated finite differences."""
    if isinstance(sparsity, _SparseColoring):
        return sparsity
    # Some SciPy versions share indices even during dtype conversion. Keep this copy private.
    pattern = sparse.csc_matrix(sparsity, dtype=bool, copy=True)
    pattern.sum_duplicates()
    pattern.eliminate_zeros()
    row_colors = [set() for _ in range(pattern.shape[0])]
    groups = {}
    for column in range(pattern.shape[1]):
        rows = pattern.indices[pattern.indptr[column]:pattern.indptr[column + 1]]
        if not rows.size:
            continue
        unavailable = set().union(*(row_colors[row] for row in rows))
        color = 0
        while color in unavailable:
            color += 1
        groups.setdefault(color, []).append(column)
        for row in rows:
            row_colors[row].add(color)
    return _SparseColoring(pattern, tuple(np.asarray(columns) for columns in groups.values()))


def finite_difference_jacobian(fun, x, *, rel_step=None, step_scales=1.0,
                               sparsity=None, base_residual=None):
    """Compute a dense Jacobian, or a colored sparse Jacobian when a pattern is given.

    ``sparsity[i, j]`` must be true for every possible nonzero derivative.
    Columns with disjoint residual rows are perturbed in one function call.
    Pass ``prepare_sparsity(sparsity)`` to reuse coloring, and ``base_residual``
    when the caller already evaluated ``fun(x)`` at this exact trial.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or not x.size or not np.all(np.isfinite(x)):
        raise ValueError("Jacobian state must be a nonempty finite 1-D vector")
    f0 = np.array(fun(x) if base_residual is None else base_residual, dtype=float, copy=True)
    if f0.ndim != 1:
        raise ValueError("Jacobian residual must be a 1-D vector")
    m, n = f0.size, x.size
    step_factor = np.sqrt(np.finfo(float).eps) if rel_step is None else float(rel_step)
    steps = step_factor * np.maximum(step_scales, np.abs(x))
    if np.shape(steps) != x.shape or np.any(steps <= 0) or not np.all(np.isfinite(steps)):
        raise ValueError("Finite-difference steps must be positive, finite and match the state")
    if sparsity is not None:
        return _sparse_jacobian(fun, x, f0, steps, sparsity)
    J = np.empty((m, n), dtype=float)
    for j, h in enumerate(steps):
        trial = x.copy()
        trial[j] += h
        try:
            fj = np.asarray(fun(trial), dtype=float)
        except FloatingPointError:
            fj = np.full_like(f0, np.nan)
        # 양의 방향에서 residual을 계산할 수 없으면 원래 값의 반대쪽에서 다시 평가한다.
        if not np.all(np.isfinite(fj)):
            trial[j] = x[j] - h
            fj = np.asarray(fun(trial), dtype=float)
        if fj.shape != f0.shape:
            raise ValueError("Jacobian residual shape changed during finite differences")
        if trial[j] == x[j]:
            raise FloatingPointError("Finite-difference perturbation cannot change the state")
        # 반올림과 차분 방향을 반영하도록 실제로 적용된 변화량을 분모에 쓴다.
        J[:, j] = (fj - f0) / (trial[j] - x[j])
    return J


def _sparse_jacobian(fun, x, f0, steps, sparsity):
    coloring = prepare_sparsity(sparsity)
    pattern = coloring.pattern
    if pattern.shape != (f0.size, x.size):
        raise ValueError("Jacobian sparsity must match residual and state dimensions")

    def evaluate(trial):
        try:
            values = np.asarray(fun(trial), dtype=float)
        except FloatingPointError:
            return None
        if values.shape != f0.shape:
            raise ValueError("Jacobian residual shape changed during finite differences")
        return values if np.all(np.isfinite(values)) else None

    data = np.empty(pattern.nnz)
    for columns in coloring.groups:
        trial = x.copy()
        trial[columns] += steps[columns]
        if np.any(trial[columns] == x[columns]):
            raise FloatingPointError("Finite-difference perturbation cannot change the state")
        values = evaluate(trial)
        if values is None:
            # A grouped perturbation can cross a model boundary. Retry each
            # column separately and use the negative direction when needed.
            candidates = []
            for column in columns:
                single = x.copy()
                single[column] += steps[column]
                result = evaluate(single)
                if result is None:
                    single[column] = x[column] - steps[column]
                    result = evaluate(single)
                if result is None or single[column] == x[column]:
                    raise FloatingPointError(
                        f"Finite-difference perturbation failed for column {column}"
                    )
                candidates.append((column, single[column] - x[column], result.copy()))
        else:
            candidates = [(column, trial[column] - x[column], values)
                          for column in columns]
        for column, delta, result in candidates:
            entries = slice(pattern.indptr[column], pattern.indptr[column + 1])
            rows = pattern.indices[entries]
            data[entries] = (result[rows] - f0[rows]) / delta
    return sparse.csc_matrix((data, pattern.indices.copy(), pattern.indptr.copy()), shape=pattern.shape)
