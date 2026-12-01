"""Interactive terminal menus; simulation stays in the existing command-line runner."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from uuid import uuid4

from hamster.results import describe, plot_dataset, read_dataset, statistics, unit_of
from solvers import IntegrationFailure
from system.scenarios import discover_scenarios, result_prefix, scenario_directory, terminal_file_list

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'output' / 'results'


def ask(prompt):
    return input(prompt).strip()


def open_path(path):
    path = str(Path(path).resolve())
    if os.name == 'nt':
        os.startfile(path)
    else:
        opener = 'open' if sys.platform == 'darwin' else 'xdg-open'
        executable = shutil.which(opener)
        if executable is None:
            print(f'파일 열기 도구({opener})를 찾을 수 없습니다. 파일 탐색기에서 다음 경로를 여세요: {path}')
            return
        subprocess.Popen([executable, path])


def choose_variables(ds):
    query = ask('변수 검색어 (예: T_he, p_sys, Q_, 공백=전체): ').lower()
    matches = [(i, n) for i, n in enumerate(ds.names, 1) if query in n.lower()]
    if not matches:
        print('일치하는 변수가 없습니다.')
        return []
    print(f'검색 결과 {len(matches)}개')
    for start in range(0, len(matches), 50):
        for i, name in matches[start:start + 50]:
            print(f'  {i:4d}. {name} [{unit_of(ds, name)}]')
        if start + 50 < len(matches) and ask('더 보기? [y/N]: ').lower() != 'y':
            break
    raw = ask('변수 번호 (쉼표로 구분, 최대 12개, 공백=취소): ')
    if not raw:
        return []
    indices = list(dict.fromkeys(int(v.strip()) for v in raw.split(',')))
    if len(indices) > 12 or any(i < 1 or i > len(ds.names) for i in indices):
        raise ValueError('변수 번호 범위를 확인하세요 (최대 12개).')
    return [ds.names[i - 1] for i in indices]


def explore(path):
    ds = read_dataset(path)
    describe(ds)
    while True:
        print('\n[1] 요약·판정  [2] 변수 검색·통계  [3] 그래프 저장·열기  [4] 결과 폴더 열기  [0] 돌아가기')
        choice = ask('결과 메뉴 > ')
        try:
            if choice == '0':
                return
            if choice == '1':
                describe(ds)
            elif choice in ('2', '3'):
                names = choose_variables(ds)
                if not names:
                    continue
                statistics(ds, names)
                if choice == '3':
                    delta = ask('초기값 대비 변화량으로 표시? [y/N]: ').lower() == 'y'
                    celsius = ask('온도 K를 섭씨로 표시? [Y/n]: ').lower() != 'n'
                    dest = ds.path.parent / 'figures' / f'{ds.path.stem}_{datetime.now():%Y%m%d_%H%M%S}_{uuid4().hex[:6]}.png'
                    print(f'그래프 저장: {plot_dataset(ds, names, dest, delta=delta, celsius=celsius)}')
                    if ask('저장한 그래프 열기? [Y/n]: ').lower() != 'n':
                        open_path(dest)
            elif choice == '4':
                open_path(ds.path.parent)
            else:
                print('메뉴 번호를 입력하세요.')
        except (ValueError, KeyError, OSError) as exc:
            print(f'결과 처리 오류: {exc}')


def browse_results():
    paths = sorted(RESULTS.rglob('*.csv'), key=lambda p: p.stat().st_mtime, reverse=True)
    if not paths:
        print('저장된 결과가 없습니다. 시나리오 계산을 먼저 실행하세요.')
        return
    for i, p in enumerate(paths, 1):
        print(f'  {i:3d}. {p.relative_to(RESULTS)}')
    raw = ask('결과 파일 번호 (공백=취소) > ')
    if not raw:
        return
    index = int(raw)
    if not 1 <= index <= len(paths):
        raise ValueError('결과 파일 번호 범위를 확인하세요.')
    explore(paths[index - 1])


def browse_scenarios():
    while True:
        entries = discover_scenarios()
        print(f'\n시나리오 폴더: {scenario_directory()}')
        if not entries:
            print('시나리오 YAML 파일이 없습니다.')
            return
        for i, entry in enumerate(entries, 1):
            status = '실행 대상' if entry.runnable else '실행 불가'
            print(f'  [{i}] {entry.filename} [{status}]')
            if entry.reason:
                print(f'      {entry.reason}')
        print('  [0] 돌아가기')
        raw = ask('시나리오 번호 > ')
        if raw in ('', '0'):
            return
        try:
            index = int(raw)
            if not 1 <= index <= len(entries):
                raise ValueError('시나리오 번호 범위를 확인하세요.')
            entry = entries[index - 1]
            if not entry.runnable:
                print(f'실행할 수 없습니다: {entry.reason}')
                continue
            conditions = entry.data['conditions']
            names = list(conditions)
            default = entry.data.get('default_condition') or names[0]
            if len(names) == 1:
                condition = names[0]
            else:
                for i, name in enumerate(names, 1):
                    marker = ' (기본)' if name == default else ''
                    print(f"  [{i}] {name}{marker} — {conditions[name].get('description', '')}")
                raw = ask('조건 번호 (공백=기본, 0=취소) > ')
                if raw == '0':
                    continue
                index = int(raw) if raw else names.index(default) + 1
                if not 1 <= index <= len(names):
                    raise ValueError('조건 번호 범위를 확인하세요.')
                condition = names[index - 1]
            execute(entry, condition)
        except (ValueError, KeyError, TypeError, OSError) as exc:
            print(f'시나리오 오류: {exc}')


def execute(entry, condition):
    if not entry.runnable:
        raise ValueError(entry.reason)
    if condition not in entry.data['conditions']:
        raise ValueError(f'Unknown condition: {condition}')
    scenario = Path(entry.filename).with_suffix('').as_posix()
    prefix = result_prefix(scenario, condition)
    run_dir = RESULTS / f'{datetime.now():%Y%m%d_%H%M%S}_{prefix}_{uuid4().hex[:6]}'
    solution = entry.data['solution']
    device_transient = solution['method'] == 'transient'
    runner = '--transient' if device_transient else '--scenario'
    command = [sys.executable, '-u', str(ROOT / 'main.py'), runner, entry.filename,
               '--condition', condition, '--output-dir', str(run_dir), '--no-banner']
    terminal = entry.data.get('terminal') or {}
    assumption_files = terminal_file_list(terminal.get('assumption_files', []), 'terminal.assumption_files')
    for filename in assumption_files:
        command += ['--assumptions', filename]
    calibration_files = terminal_file_list(terminal.get('calibration_files', {}).get(condition, []),
                                           'terminal.calibration_files.<condition>')
    if calibration_files:
        calibrated = ask(f'보정 파일 적용? {", ".join(calibration_files)} [Y/n]: ').lower() != 'n'
        if calibrated:
            for filename in calibration_files:
                command += ['--calibration', filename]
    print(f'\n시나리오: {entry.filename} / {condition}')
    if device_transient:
        end = entry.data['conditions'][condition].get('end_time_s', (solution.get('transient') or {}).get('t_end_s'))
        print(f'계산: 정상해 → 과도 방정식 재확인 → 장치 사건 과도 ({end}초까지) → 수지·판정')
    else:
        hold = solution.get('hold_transient')
        hold_text = f"{hold.get('t_end_s', '?')}초 유지" if isinstance(hold, dict) else '유지 계산 없음'
        if solution.get('transient'):
            hold_text += f" → 이벤트 과도 {solution['transient']['t_end_s']}초까지 (초기 SG U 고정)"
        print(f'계산: 정상해 → 과도 방정식 재확인 → {hold_text} → 수지·판정')
    if assumption_files:
        print(f'가정 파일: {", ".join(assumption_files)}')
    for event in entry.data.get('events') or []:
        print(f"이벤트: t={event['at_s']:g} s, {event['duration_s']:g}초 동안 "
              f"출력 {100*event['target_fraction']:g}%로 변경")
    for target, spec in (entry.data.get('inputs') or {}).items():
        print(f"입력: {target}, {spec.get('interpolation', 'linear')}, "
              f"{len(spec['data'])}개 시간–값 점 [{spec['unit']}]")
    print(f'결과: {run_dir}\nCtrl+C: 계산 중단')
    print(f'진행 로그: 수용 스텝 기준, 설정 파일: {ROOT / "config" / "simulation.yaml"}')
    run_dir.mkdir(parents=True)
    record = {'command': command, 'started_local': datetime.now().astimezone().isoformat(), 'status': 'running'}
    manifest = run_dir / 'execution.json'
    manifest.write_text(json.dumps(record, ensure_ascii=False, indent=2), encoding='utf-8')
    proc = None
    try:
        with (run_dir / 'run.log').open('w', encoding='utf-8') as log:
            proc = subprocess.Popen(command, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, encoding='utf-8', errors='replace',
                                    env={**os.environ, 'PYTHONIOENCODING': 'utf-8'},
                                    creationflags=subprocess.CREATE_NEW_PROCESS_GROUP if os.name == 'nt' else 0)
            try:
                for line in proc.stdout:
                    print(line, end='', flush=True)
                    log.write(line)
                    log.flush()
                code = proc.wait()
                record.update(status='completed' if code == 0 else 'failed', exit_code=code)
            except KeyboardInterrupt:
                if proc.poll() is None:
                    proc.terminate()
                proc.wait()
                record.update(status='cancelled', exit_code=proc.returncode)
                print('\n계산을 중단했습니다. 실행 기록과 로그를 보존했습니다.')
    except OSError:
        record['status'] = 'failed'
        raise
    finally:
        if proc is not None and proc.stdout is not None:
            proc.stdout.close()
        record['finished_local'] = datetime.now().astimezone().isoformat()
        manifest.write_text(json.dumps(record, ensure_ascii=False, indent=2), encoding='utf-8')
    path = run_dir / f'{prefix}_outputs.csv'
    if path.exists() and record['status'] != 'cancelled':
        explore(path)
    elif record['status'] == 'failed':
        print(f'실행 실패. 로그를 확인하세요: {run_dir / "run.log"}')


def main(*, banner=True):
    if banner:
        from hamster.banner import print_banner
        print_banner()
    print('\nHAMSTER 시나리오 실행·결과 분석 터미널')
    try:
        while True:
            print('\n[1] 시나리오 폴더에서 선택·실행')
            print('[2] 시나리오 폴더 열기')
            print('[3] 저장된 결과 조회·변수 검색·그래프')
            print('[4] 합성 DAE 데모 (환경 점검용)')
            print('[0] 종료')
            choice = ask('HAMSTER > ')
            try:
                if choice == '0':
                    return 0
                if choice == '1':
                    browse_scenarios()
                elif choice == '2':
                    open_path(scenario_directory())
                elif choice == '3':
                    browse_results()
                elif choice == '4':
                    from main import run_demo
                    run_demo()
                else:
                    print('메뉴 번호를 입력하세요.')
            except (OSError, ValueError, KeyError, IntegrationFailure) as exc:
                print(f'오류: {exc}')
    except (EOFError, KeyboardInterrupt):
        print('\nHAMSTER 종료')
        return 0
