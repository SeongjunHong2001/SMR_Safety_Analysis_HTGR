"""Saved-history analysis must preserve physical axes, sample times and failure states."""
import json
import numpy as np
import pytest

from hamster.results import plot_dataset, read_dataset


def make_data(tmp_path, body='0,300,10\n0.2,301,12\n2,299,11\n'):
    path = tmp_path / 'case_outputs.csv'
    path.write_text('time_s,T,Q\n' + body, encoding='utf-8')
    (tmp_path / 'case_meta.json').write_text(json.dumps({
        'files': {'outputs': path.name}, 'output_units_inferred': {'T': 'K', 'Q': 'W'}
    }), encoding='utf-8')
    return path


def test_saved_nonuniform_times_and_meta_entry(tmp_path):
    path = make_data(tmp_path)
    ds = read_dataset(path.with_name('case_meta.json'))
    assert ds.time.tolist() == [0, 0.2, 2]
    assert ds.values.shape == (3, 2)
    assert ds.units['T'] == 'K'


@pytest.mark.parametrize('body', ['0,300,10\n0,301,12\n', '0,nan,10\n', '0,300\n', ''])
def test_bad_histories_are_rejected(tmp_path, body):
    with pytest.raises(ValueError):
        read_dataset(make_data(tmp_path, body))


def test_graph_separates_units_and_retains_real_times(tmp_path, monkeypatch):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib.figure import Figure
    captured = {}
    save = Figure.savefig

    def inspect(fig, *args, **kwargs):
        captured['axes'] = fig.axes
        return save(fig, *args, **kwargs)

    monkeypatch.setattr(Figure, 'savefig', inspect)
    ds = read_dataset(make_data(tmp_path))
    out = plot_dataset(ds, ['T', 'Q'], tmp_path / 'plot.png', celsius=True)
    axes = captured['axes']
    assert len(axes) == 2
    np.testing.assert_allclose(axes[0].lines[0].get_xdata(), [0, 0.2, 2])
    np.testing.assert_allclose(axes[0].lines[0].get_ydata(), [26.85, 27.85, 25.85])
    np.testing.assert_allclose(axes[1].lines[0].get_ydata(), [10, 12, 11])
    assert out.read_bytes().startswith(b'\x89PNG')


def test_normalized_graph_overlays_units_and_aligns_events(tmp_path, monkeypatch):
    from matplotlib.figure import Figure

    path = make_data(tmp_path, '0,300,10\n3600,310,14\n7200,320,12\n')
    ds = read_dataset(path)
    ds.meta['events'] = [{'name': 'sg_isolation', 'fired_at': 3600.0}]
    captured = {}
    save = Figure.savefig

    def inspect(fig, *args, **kwargs):
        captured['axes'] = fig.axes
        return save(fig, *args, **kwargs)

    monkeypatch.setattr(Figure, 'savefig', inspect)
    plot_dataset(ds, ['T', 'Q'], tmp_path / 'normalized.png', normalize=True)
    ax, = captured['axes']
    t_line, q_line, event_line = ax.lines
    np.testing.assert_allclose(t_line.get_xdata(), [0, 1, 2])
    np.testing.assert_allclose(t_line.get_ydata(), [0, 0.5, 1])
    np.testing.assert_allclose(q_line.get_ydata(), [0, 1, 0.5])
    np.testing.assert_allclose(event_line.get_xdata(), [1, 1])
    assert ax.get_xlabel() == 'Time [h]'
    assert ax.get_ylabel() == 'Normalized (0–1)'
    assert event_line.get_label() == 'Steam-generator secondary isolation'
    np.testing.assert_allclose(ds.values[:, 0], [300, 310, 320])


@pytest.mark.parametrize(
    ('mode', 'expected'),
    [('normalize', [0, 0.5, 1]), ('delta', [-500, -450, -400])],
)
def test_plot_uses_requested_range_and_line_only_style(tmp_path, monkeypatch, mode, expected):
    from matplotlib.figure import Figure

    ds = read_dataset(make_data(tmp_path, '0,800,0\n0.2,300,1\n2,350,2\n5,400,3\n7200,900,4\n'))
    ds.meta['events'] = [
        {'name': 'sg_isolation', 'fired_at': 0.0},
        {'name': 'scram_insertion_start', 'fired_at': 1.0},
    ]
    ds.names[0] = 'core.solid.T_fuel_max'
    ds.units[ds.names[0]] = ds.units.pop('T')
    captured = {}
    original = Figure.savefig

    def inspect(fig, *args, **kwargs):
        captured['ax'] = fig.axes[0]
        return original(fig, *args, **kwargs)

    monkeypatch.setattr(Figure, 'savefig', inspect)
    plot_dataset(ds, [ds.names[0]], tmp_path / 'window.png', time_range=(0.1, 5.5), line_only=True,
                 **{mode: True})
    ax = captured['ax']
    data, event = ax.lines
    assert ax.get_xlim() == pytest.approx((0.1, 5.5))
    assert ax.get_xlabel() == 'Time [s]'
    assert data.get_label() == 'Peak fuel temperature (compact center)'
    assert data.get_marker() == 'None' and data.get_linestyle() == '-'
    np.testing.assert_allclose(data.get_xdata(), [0.2, 2, 5])
    np.testing.assert_allclose(data.get_ydata(), expected)
    assert event.get_label() == 'Control rod insertion starts'


@pytest.mark.parametrize('bounds', [(-1, 1), (0, 3), (2, 1), (0.3, 0.5)])
def test_plot_rejects_invalid_or_empty_time_range(tmp_path, bounds):
    ds = read_dataset(make_data(tmp_path))
    with pytest.raises(ValueError):
        plot_dataset(ds, ['T'], tmp_path / 'invalid.png', time_range=bounds)


def test_normalization_of_constant_and_extreme_values(tmp_path, monkeypatch):
    from matplotlib.figure import Figure

    ds = read_dataset(make_data(tmp_path, '0,300,-1e308\n1,300,1e308\n'))
    captured = {}
    original = Figure.savefig

    def inspect(fig, *args, **kwargs):
        captured['lines'] = fig.axes[0].lines
        return original(fig, *args, **kwargs)

    monkeypatch.setattr(Figure, 'savefig', inspect)
    plot_dataset(ds, ['T', 'Q'], tmp_path / 'constant.png', normalize=True)
    np.testing.assert_array_equal(captured['lines'][0].get_ydata(), [0, 0])
    np.testing.assert_array_equal(captured['lines'][1].get_ydata(), [0, 1])


def test_result_menu_searches_in_korean_and_saves_normalized_graph(tmp_path, monkeypatch, capsys):
    from hamster.terminal import explore

    path = tmp_path / 's2_outputs.csv'
    path.write_text('time_s,core.solid.T_fuel_max,core.power.P_total\n0,300,100\n1,400,140\n5,500,180\n',
                    encoding='utf-8')
    answers = iter(['3', '연료 온도', '1', '10초, 1분', '0초, 2초', '3', '2', '0', '0'])
    monkeypatch.setattr('builtins.input', lambda _prompt: next(answers))
    explore(path)

    text = capsys.readouterr().out
    assert '최고 연료 온도' in text
    assert '0–1 정규화' in text
    assert '선택 가능한 시간 범위 0.0 ~ 5.0초' in text
    assert '안에서 시작 시간과 끝 시간' in text
    image, = (tmp_path / 'figures').glob('*.png')
    assert image.read_bytes().startswith(b'\x89PNG')


def test_nearly_constant_absolute_plot_does_not_magnify_roundoff(tmp_path, monkeypatch):
    from matplotlib.figure import Figure
    captured = {}
    original = Figure.savefig

    def inspect(fig, *args, **kwargs):
        captured['limits'] = fig.axes[0].get_ylim()
        return original(fig, *args, **kwargs)

    monkeypatch.setattr(Figure, 'savefig', inspect)
    ds = read_dataset(make_data(tmp_path, '0,300,10\n1,300.000000001,10\n'))
    plot_dataset(ds, ['T'], tmp_path / 'steady.png')
    low, high = captured['limits']
    assert high - low > 0.1


def test_single_sample_is_supported(tmp_path):
    ds = read_dataset(make_data(tmp_path, '0,300,10\n'))
    assert plot_dataset(ds, ['T'], tmp_path / 'single.png', delta=True).is_file()


def test_menu_default_and_no_accidental_demo(monkeypatch, capsys):
    from main import main
    monkeypatch.setattr('builtins.input', lambda _: '0')
    assert main(['--no-banner']) == 0
    text = capsys.readouterr().out
    assert 'HAMSTER' in text or 'S0' in text
    assert '[DEMO only]' not in text
    assert '[5]' not in text


def test_open_path_without_desktop_opener_prints_path(tmp_path, monkeypatch, capsys):
    from hamster import terminal

    monkeypatch.setattr(terminal.shutil, 'which', lambda _: None)
    path = tmp_path / 'results'

    terminal.open_path(path)

    output = capsys.readouterr().out
    assert str(path.resolve()) in output
    assert '파일 탐색기' in output


@pytest.mark.parametrize('flag', ['--log-every-steps', '--log-every-seconds'])
def test_log_interval_cli_overrides_are_removed(flag):
    from main import main
    with pytest.raises(SystemExit) as error:
        main(['--demo', flag, '10'])
    assert error.value.code == 2


def test_cancelled_run_retains_log_and_manifest(tmp_path, monkeypatch):
    from hamster import terminal

    class InterruptedPipe:
        def __iter__(self):
            raise KeyboardInterrupt

        def close(self):
            pass

    class Process:
        stdout = InterruptedPipe()
        returncode = None

        def poll(self):
            return None

        def terminate(self):
            self.returncode = 1

        def wait(self):
            return self.returncode

    monkeypatch.setattr(terminal, 'RESULTS', tmp_path)
    monkeypatch.setattr(terminal.subprocess, 'Popen', lambda *a, **k: Process())
    from system.scenarios import discover_scenarios
    entry = next(e for e in discover_scenarios() if e.filename == 'steady_state.yaml')
    terminal.execute(entry, 'core_benchmark')
    manifest = next(tmp_path.rglob('execution.json'))
    assert json.loads(manifest.read_text(encoding='utf-8'))['status'] == 'cancelled'
    assert manifest.with_name('run.log').is_file()
