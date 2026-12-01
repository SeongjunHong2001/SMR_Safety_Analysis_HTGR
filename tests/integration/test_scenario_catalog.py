"""Scenario menus follow files and YAML conditions, including additions and broken drafts."""
import json
import os
import shutil
import subprocess
import sys

import pytest
import yaml

from system.builder import ROOT, load_inputs
from system.scenarios import discover_scenarios, resolve_scenario_path
from system.simulation import run_scenario


def write_scenario(config, filename, **updates):
    data = {'name': 'internal_name_not_filename', 'title': '사용자 조건', 'id': 'S0',
            'conditions': {'alpha': {'description': '첫 조건'}, 'beta': {'description': '둘째 조건'}},
            'default_condition': 'alpha', 'solution': {'method': 'solve_steady_state'}}
    data.update(updates)
    path = config / 'scenarios' / filename
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(data, allow_unicode=True), encoding='utf-8')
    return path


def test_discovery_refreshes_files_and_isolates_bad_inputs(tmp_path):
    write_scenario(tmp_path, 'custom.yml')
    write_scenario(tmp_path, 'drafts/future.yaml', title='사고 준비')
    folder = tmp_path / 'scenarios'
    (folder / 'broken.yaml').write_text('conditions: [', encoding='utf-8')
    (folder / 'README.md').write_text('not a scenario', encoding='utf-8')
    entries = {entry.filename: entry for entry in discover_scenarios(tmp_path)}
    assert set(entries) == {'custom.yml', 'drafts/future.yaml', 'broken.yaml'}
    assert entries['custom.yml'].runnable
    assert not entries['drafts/future.yaml'].runnable
    assert '입력 오류' in entries['broken.yaml'].reason
    new = write_scenario(tmp_path, 'added.yaml')
    assert 'added.yaml' in {entry.filename for entry in discover_scenarios(tmp_path)}
    new.unlink()
    assert 'added.yaml' not in {entry.filename for entry in discover_scenarios(tmp_path)}


def test_file_extension_ambiguity_and_path_escape(tmp_path):
    write_scenario(tmp_path, 'case.yaml')
    write_scenario(tmp_path, 'case.yml')
    with pytest.raises(ValueError, match='Ambiguous'):
        resolve_scenario_path('case', tmp_path)
    assert resolve_scenario_path('case.yml', tmp_path).suffix == '.yml'
    with pytest.raises(ValueError, match='inside'):
        resolve_scenario_path('../outside.yaml', tmp_path)


@pytest.mark.parametrize('updates', [{'status': 'disabled'}, {'id': 'future'},
                                    {'default_condition': 'missing'}, {'conditions': []},
                                    {'solution': {'method': 'transient'}}])
def test_invalid_or_unsupported_entries_are_not_launchable(tmp_path, updates):
    write_scenario(tmp_path, 'case.yaml', **updates)
    entry, = discover_scenarios(tmp_path)
    assert not entry.runnable and entry.reason


def test_menu_uses_added_filename_and_yaml_condition(tmp_path, monkeypatch, capsys):
    from hamster import terminal
    write_scenario(tmp_path, 'extra.yml')
    monkeypatch.setattr(terminal, 'discover_scenarios', lambda: discover_scenarios(tmp_path))
    answers = iter(['1', '2', '0'])
    monkeypatch.setattr(terminal, 'ask', lambda _: next(answers))
    calls = []
    monkeypatch.setattr(terminal, 'execute', lambda entry, condition, **kw: calls.append((entry.filename, condition)))
    terminal.browse_scenarios()
    assert calls == [('extra.yml', 'beta')]
    text = capsys.readouterr().out
    assert '[1] extra.yml [실행 대상]' in text
    assert '사용자 조건' not in text
    assert 'internal_name_not_filename' not in text


@pytest.mark.parametrize('filename,power,flow', [
    ('power_80_percent.yaml', 350000000, 157.1),
    ('power_50_percent.yaml', 350000000, 157.1),
])
def test_event_examples_start_at_the_rated_operating_point(filename, power, flow):
    from system.builder import build_system
    inputs = load_inputs(filename)
    assert inputs.condition['reactor']['thermal_power_W'] == power
    assert inputs.condition['circulator']['mass_flow_kg_s'] == flow
    assert inputs.condition['circulator']['boundary_type'] == 'prescribed_mass_flow'
    assert not inputs.calibrated_junctions
    assert inputs.scenario['solution']['hold_transient']['t_end_s'] == 400
    assert inputs.scenario['events'][0]['at_s'] == 400
    assert inputs.scenario['solution']['transient']['t_end_s'] == 600
    assert inputs.scenario['terminal']['calibration_files']['system_loop']
    built = build_system(inputs)
    assert built.parts['main_circulator'].m_dot_set == flow
    assert built.system.registry.size == 498          # HS-11·HS-13 열구조체 포함 (S0 system_loop과 같음)


@pytest.mark.parametrize('method, runner', [('solve_steady_state', '--scenario'), ('transient', '--transient')])
def test_execution_command_and_calibration_come_from_selected_yaml(tmp_path, monkeypatch, method, runner):
    from hamster import terminal
    terminal_settings = {'calibration_files': {'beta': ['a.yaml', 'b.yaml']}}
    if method == 'transient':
        terminal_settings['assumption_files'] = 'literature.yaml'
    write_scenario(tmp_path, 'nested/custom.yml', terminal=terminal_settings,
                   solution={'method': method}, conditions={'beta': {'end_time_s': 100}}, default_condition='beta')
    entry, = discover_scenarios(tmp_path)
    commands = []

    class Process:
        stdout = iter(())
        def wait(self):
            return 0

    # Use a real empty stream because the runner closes it on exit.
    import io
    def launch(command, **kw):
        commands.append(command)
        process = Process()
        process.stdout = io.StringIO('')
        return process

    monkeypatch.setattr(terminal, 'RESULTS', tmp_path / 'results')
    monkeypatch.setattr(terminal, 'ask', lambda _: 'y')
    monkeypatch.setattr(terminal.subprocess, 'Popen', launch)
    terminal.execute(entry, 'beta')
    command, = commands
    assert command[command.index(runner) + 1] == 'nested/custom.yml'
    assert command[command.index('--condition') + 1] == 'beta'
    if method == 'transient':
        assert command[command.index('--assumptions') + 1] == 'literature.yaml'
    assert command[-4:] == ['--calibration', 'a.yaml', '--calibration', 'b.yaml']
    assert json.loads(next((tmp_path / 'results').rglob('execution.json')).read_text(encoding='utf-8'))['status'] == 'completed'


def test_draft_is_rejected_by_cli_runner_even_with_s0_model(tmp_path):
    write_scenario(tmp_path, 'drafts/case.yaml')
    with pytest.raises(NotImplementedError, match='준비 중'):
        run_scenario('drafts/case.yaml', config_dir=tmp_path, write=False)


def test_real_runner_opens_renamed_nested_yml_and_saves_matching_result(tmp_path):
    config = tmp_path / 'config'
    shutil.copytree(ROOT / 'config', config)
    path = config / 'scenarios' / 'variants' / 'new_case.yml'
    path.parent.mkdir()
    shutil.copyfile(config / 'scenarios' / 'steady_state.yaml', path)
    inputs = load_inputs('variants/new_case.yml', 'core_benchmark', config_dir=config)
    assert inputs.scenario_name == 'variants/new_case'
    out = tmp_path / 'results'
    result = subprocess.run([sys.executable, str(ROOT / 'main.py'), '--scenario', 'variants/new_case.yml',
                             '--condition', 'core_benchmark', '--config-dir', str(config),
                             '--output-dir', str(out), '--no-hold'], cwd=ROOT, capture_output=True,
                            text=True, encoding='utf-8', env={**os.environ, 'PYTHONIOENCODING': 'utf-8'}, timeout=120)
    assert result.returncode == 0, result.stdout + result.stderr
    meta = json.loads((out / 'variants__new_case_core_benchmark_meta.json').read_text(encoding='utf-8'))
    assert meta['scenario'] == 'variants/new_case' and meta['passed']
    assert (out / meta['files']['outputs']).is_file()
