"""Regression coverage for early history publication and native transient results."""
import json
from dataclasses import replace

import numpy as np
import pytest

from hamster.results import Dataset, export_csv, plot_dataset, read_dataset
from system import transient
from system.result_storage import result_directory
from system.simulation import _flatten_outputs


@pytest.fixture(scope="module")
def s2_result(tmp_path_factory):
    return transient.run_transient_scenario(
        "06_S2_PCC_input.yaml", "benchmark_30s",
        assumptions=["config/assumptions/mhtgr350_literature_estimates.yaml",
                     "config/calibration/s0_pressure_loss_K.yaml"],
        settings_override={"t_end_s": 60.0, "output_every": 100},
        output_dir=tmp_path_factory.mktemp("native-s2"), log=lambda *_: None,
    )


def test_native_s2_keeps_full_history_for_verification_and_export(s2_result, tmp_path):
    result = s2_result.result
    states = read_dataset(s2_result.paths["meta"], series="states")
    outputs = read_dataset(s2_result.paths["meta"])
    assert isinstance(states.values, np.memmap)
    assert states.values.flags.f_contiguous or states.values.strides[0] == states.values.itemsize
    assert outputs.meta["artifact_status"] == "complete"
    assert set(outputs.meta["timings_s"]) >= {"integration", "raw", "conservation", "ranges", "judgement-and-outputs"}
    np.testing.assert_array_equal(states.time, result.t)
    np.testing.assert_array_equal(states.values, result.y)
    np.testing.assert_array_equal(states.boundary_time, sorted(result.left_limits))
    assert 57.0 in states.boundary_time
    for boundary_index, boundary in enumerate(states.boundary_time):
        left = result.left_limits[boundary]
        np.testing.assert_array_equal(states.boundary_values[boundary_index], left)
        expected = _flatten_outputs(s2_result.built.system.outputs(np.nextafter(boundary, -np.inf), left))
        np.testing.assert_array_equal(outputs.boundary_values[boundary_index], [expected[k] for k in outputs.names])
    assert s2_result.judgement == transient.judge(s2_result)

    variable = "core.power.P_total"
    full = read_dataset(export_csv(outputs, tmp_path / "full.csv", names=[variable], every=1))
    sparse = read_dataset(export_csv(outputs, tmp_path / "sparse.csv", names=[variable], every=10_000))
    np.testing.assert_array_equal(full.time, result.t)
    np.testing.assert_array_equal(full.values[:, 0], outputs.values[:, outputs.names.index(variable)])
    assert len(sparse.time) < len(full.time)
    for t in (0.0, 57.0, 60.0):
        assert t in sparse.time
    assert full.time[full.time.searchsorted(57.0) - 1] in sparse.time
    assert sparse.values.min() == full.values.min()
    assert sparse.values.max() == full.values.max()


def test_interrupted_check_keeps_raw_history(s2_result, tmp_path, monkeypatch):
    report = replace(s2_result, timings={}, paths={}, judgement={}, ranges={})
    raw_path = tmp_path / "case_raw.json"

    def interrupt(*args, **kwargs):
        reopened = read_dataset(raw_path)
        assert reopened.meta["artifact_status"] == "raw"
        assert reopened.meta["judgement"] is None
        np.testing.assert_array_equal(reopened.time, report.result.t)
        raise KeyboardInterrupt

    monkeypatch.setattr(transient, "_check_balance", interrupt)
    with pytest.raises(KeyboardInterrupt):
        transient._finish_report(report, tmp_path, "case", lambda *_: None)
    assert not (tmp_path / "case_meta.json").exists()
    assert not (tmp_path / "case_outputs.npy").exists()


def test_two_writers_use_distinct_result_locations(tmp_path):
    with result_directory(tmp_path, "test") as first:
        with result_directory(tmp_path, "test") as second:
            assert first == tmp_path
            assert second.parent == tmp_path and second != first
        (first / "test_raw.json").write_text(json.dumps({"artifact_status": "raw"}), encoding="utf-8")
    with result_directory(tmp_path, "test") as third:
        assert third.parent == tmp_path and third not in (first, second)


def test_native_graph_keeps_left_boundary_and_peak_when_reducing_samples(tmp_path, monkeypatch):
    from matplotlib.figure import Figure

    time = np.arange(9_000, dtype=float)
    values = np.zeros((len(time), 1))
    values[4_003, 0] = 42.0
    dataset = Dataset(tmp_path / "test_outputs.npy", ["x"], time, values, {}, {},
                      np.array([6_001.0]), np.array([[-32.0]]))
    plotted = {}

    def capture(figure, *args, **kwargs):
        line = figure.axes[0].lines[0]
        plotted.update(time=np.asarray(line.get_xdata()) * 3600, values=np.asarray(line.get_ydata()))

    monkeypatch.setattr(Figure, "savefig", capture)
    plot_dataset(dataset, ["x"], tmp_path / "graph.png")
    assert len(plotted["time"]) < len(time) // 2
    assert 42 in plotted["values"]
    at_boundary = np.isclose(plotted["time"], 6_001.0, rtol=0, atol=1e-9)
    np.testing.assert_array_equal(plotted["values"][at_boundary], [-32.0, 0.0])
