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
