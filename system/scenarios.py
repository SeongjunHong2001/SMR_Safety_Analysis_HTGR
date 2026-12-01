"""File-based scenario discovery shared by the CLI and terminal menu."""
from dataclasses import dataclass
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def scenario_directory(config_dir=None):
    return (Path(config_dir) if config_dir is not None else ROOT / 'config') / 'scenarios'


def resolve_scenario_path(scenario, config_dir=None):
    directory = scenario_directory(config_dir).resolve()
    requested = directory / scenario
    candidates = ([requested] if requested.suffix.lower() in ('.yaml', '.yml') else
                  [requested.with_name(requested.name + suffix) for suffix in ('.yaml', '.yml')])
    matches = []
    for candidate in candidates:
        resolved = candidate.resolve()
        if not resolved.is_relative_to(directory):
            raise ValueError('Scenario path must stay inside the scenarios directory')
        if resolved.is_file():
            matches.append(resolved)
    if len(matches) > 1:
        raise ValueError(f'Ambiguous scenario {scenario!r}; specify .yaml or .yml')
    if not matches:
        raise FileNotFoundError(f'Scenario file not found: {requested}')
    return matches[0]


def scenario_key(path, config_dir=None):
    return Path(path).resolve().relative_to(scenario_directory(config_dir).resolve()).with_suffix('').as_posix()


def result_prefix(scenario, condition):
    # A nested scenario still writes its files directly into its run directory.
    parts = [value.replace('\\', '/').replace('/', '__') for value in (scenario, condition)]
    return '_'.join(parts)


def scenario_status_reason(data, filename):
    status = data.get('status', 'ready')
    if 'drafts' in Path(filename).parts[:-1] or status == 'draft':
        return str(data.get('status_reason') or '준비 중인 시나리오')
    if status == 'disabled':
        return str(data.get('status_reason') or '사용 중지된 시나리오')
    if status != 'ready':
        raise ValueError(f'Unknown scenario status: {status}')
    return ''


def terminal_file_list(value, key):
    if isinstance(value, str):
        value = [value]
    if not isinstance(value, list) or any(not isinstance(path, str) or not path.strip() for path in value):
        raise ValueError(f'{key} must be a path or a list of paths')
    return value


@dataclass(frozen=True)
class ScenarioEntry:
    filename: str
    data: dict
    reason: str = ''

    @property
    def runnable(self):
        return not self.reason


def discover_scenarios(config_dir=None):
    directory = scenario_directory(config_dir).resolve()
    entries = []
    for path in sorted(directory.rglob('*')):
        if not path.is_file() or path.suffix.lower() not in ('.yaml', '.yml'):
            continue
        filename = path.relative_to(directory).as_posix()
        data, reason = {}, ''
        try:
            if not path.resolve().is_relative_to(directory):
                raise ValueError('Scenario file points outside the scenarios directory')
            data = yaml.safe_load(path.read_text(encoding='utf-8'))
            if not isinstance(data, dict):
                raise ValueError('YAML top level must be a mapping')
            reason = scenario_status_reason(data, filename)
            method = (data.get('solution') or {}).get('method') if not reason else None
            terminal = data.get('terminal') or {}
            if reason:
                pass
            elif not isinstance(terminal, dict) or not isinstance(terminal.get('calibration_files', {}), dict):
                raise ValueError('terminal and terminal.calibration_files must be mappings')
            elif method == 'transient' and 'assumption_files' not in terminal:
                reason = (f"과도 대표 사례: python main.py --transient {Path(filename).with_suffix('').as_posix()} "
                          "--condition <조건> (docs/model.md 과도 모델 절)")
            elif (method not in {'solve_steady_state', 'steady_then_transient', 'transient'} or
                  (method == 'solve_steady_state' and data.get('id') != 'S0')):
                reason = '현재 실행기가 지원하지 않는 시나리오 종류·풀이 방법'
            else:
                conditions = data.get('conditions')
                if not isinstance(conditions, dict) or not conditions:
                    raise ValueError('conditions must be a nonempty mapping')
                if any(not isinstance(k, str) or not isinstance(v, dict) for k, v in conditions.items()):
                    raise ValueError('Each condition must be a named mapping')
                default = data.get('default_condition')
                if default is not None and default not in conditions:
                    raise ValueError('default_condition is not present in conditions')
                terminal_file_list(terminal.get('assumption_files', []), 'terminal.assumption_files')
        except (OSError, ValueError, TypeError, AttributeError, yaml.YAMLError) as exc:
            reason = f'입력 오류: {exc}'
            if not isinstance(data, dict):
                data = {}
        entries.append(ScenarioEntry(filename, data, reason))
    return sorted(entries, key=lambda entry: (not entry.runnable, entry.filename.casefold()))
