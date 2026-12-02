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

from hamster.result_labels import variable_label
from hamster.results import (
    describe, export_csv, matching_variables, parse_time_seconds, plot_dataset, read_dataset, statistics, time_window,
    unit_of,
)
from solvers import IntegrationFailure
from system.result_storage import write_json
from system.scenarios import discover_scenarios, result_prefix, scenario_directory, terminal_file_list

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'output' / 'results'


def ask(prompt):
    return input(prompt).strip()


def open_path(path):
    path = str(Path(path).resolve())
    try:
        if os.name == 'nt':
            os.startfile(path)
            return
        opener = 'open' if sys.platform == 'darwin' else 'xdg-open'
        executable = shutil.which(opener)
        if executable is not None:
            subprocess.Popen([executable, path])
            return
    except OSError:
        pass
    print(f'자동으로 열 수 없습니다. 파일 탐색기에서 열어 주세요.\n  {path}')


def choose_variables(ds):
    query = ask('찾을 항목을 입력하세요 (예시 연료 온도, 압력, 유량 / Enter 전체 보기) > ')
    matches = matching_variables(ds, query)
    if not matches:
        print('일치하는 변수가 없습니다.')
        return []
    print(f'찾은 항목 {len(matches)}개')
    page_size = 20
    shown = 0
    for start in range(0, len(matches), page_size):
        page = matches[start:start + page_size]
        for i, name in enumerate(page, start + 1):
            print(f'  [{i}] {variable_label(name)} [{unit_of(ds, name)}]')
        shown = start + len(page)
        if shown == len(matches) or ask('다음 목록을 볼까요? [1] 더 보기 / [Enter] 항목 선택 > ') != '1':
            break
    raw = ask('표시된 항목 번호를 고르세요 (예시 1, 3 / 최대 12개 / Enter 취소) > ')
    if raw in ('', '0'):
        return []
    try:
        indices = list(dict.fromkeys(int(v.strip()) for v in raw.split(',')))
    except ValueError as exc:
        raise ValueError('항목 번호를 쉼표로 구분해 입력하세요. 예시 1, 3') from exc
    if len(indices) > 12 or any(i < 1 or i > shown for i in indices):
        raise ValueError('목록에 표시된 번호에서 최대 12개까지 선택하세요.')
    return [matches[i - 1] for i in indices]


def choose_time_range(ds):
    first, last = float(ds.time[0]), float(ds.time[-1])
    hour_range = f' (약 {first / 3600:g} ~ {last / 3600:g}시간)' if last >= 7200 else ''
    print(f'선택 가능한 시간 범위 {first} ~ {last}초{hour_range}')
    while True:
        raw = ask('시작, 끝 시간 입력 (예시 30초, 2시간 / Enter 전체 구간) > ')
        if not raw:
            return None
        bounds = raw.split(',')
        if len(bounds) != 2:
            print('시작 시간과 끝 시간을 쉼표로 구분해 주세요. 숫자만 입력하면 초입니다.')
            continue
        try:
            start, end = (parse_time_seconds(value) if value.strip() else None for value in bounds)
            time_window(ds, (start, end))
        except ValueError as exc:
            print(exc)
            continue
        return start, end


def explore(path):
    ds = read_dataset(path)
    describe(ds, brief=True)
    while True:
        print('\n[1] 계산 요약  [2] 항목 값 확인  [3] 그래프 그리기  [4] 결과 폴더 열기  [0] 돌아가기')
        if ds.path.suffix == '.npy':
            print('[5] CSV 내보내기')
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
                if choice == '2':
                    statistics(ds, names)
                    continue
                time_range = choose_time_range(ds)
                print('\n[1] 원래 값 (기본)')
                print('[2] 계산 시작값에서 달라진 양')
                print('[3] 0–1 정규화 (선택 구간의 항목별 최솟값 0, 최댓값 1)')
                print('    값이 일정한 항목은 0에 표시합니다.')
                print('[0] 돌아가기')
                mode = ask('그래프 표시 방식 > ') or '1'
                if mode == '0':
                    continue
                if mode not in ('1', '2', '3'):
                    raise ValueError('표시 방식은 1, 2, 3 중에서 선택하세요.')
                celsius = False
                if mode != '3' and any(unit_of(ds, name) == 'K' for name in names):
                    temp_unit = ask('온도 단위 [1] 섭씨 °C (기본) / [2] 켈빈 K > ') or '1'
                    if temp_unit not in ('1', '2'):
                        raise ValueError('온도 단위는 1 또는 2를 선택하세요.')
                    celsius = temp_unit == '1'
                line_mode = ask('그리기 방식 [1] 선과 점 (기본) / [2] 선만 그리기 > ') or '1'
                if line_mode not in ('1', '2'):
                    raise ValueError('그리기 방식은 1 또는 2를 선택하세요.')
                filename = f'{ds.path.stem}_{datetime.now():%Y%m%d_%H%M%S}_{uuid4().hex[:6]}.png'
                dest = plot_dataset(ds, names, ds.path.parent / 'figures' / filename,
                                    delta=mode == '2', celsius=celsius, normalize=mode == '3',
                                    time_range=time_range, line_only=line_mode == '2')
                print(f'그래프 저장 위치\n  {dest}')
                if ask('저장한 그래프를 열까요? [Enter] 열기 / [0] 건너뛰기 > ') in ('', '1'):
                    open_path(dest)
            elif choice == '4':
                open_path(ds.path.parent)
            elif choice == '5' and ds.path.suffix == '.npy':
                interval = ask('수용 스텝 간격 (Enter = 설정값, 1 = 전체 시점) > ')
                filename = f'{ds.path.stem}_{datetime.now():%Y%m%d_%H%M%S}_{uuid4().hex[:6]}.csv'
                destination = export_csv(ds, ds.path.parent / filename, every=int(interval) if interval else None)
                print(f'CSV 저장 위치 {destination}')
            else:
                print('메뉴 번호를 입력하세요.')
        except (ValueError, KeyError, OSError) as exc:
            print(f'결과 처리 오류: {exc}')


def browse_results():
    entries = [(p, '주요 계산 결과' if p.name.endswith('_outputs.csv') else
                '전체 계산 상태' if p.name.endswith('_states.csv') else '계산 결과')
               for p in RESULTS.rglob('*.csv')]
    for path in RESULTS.rglob('*_states.npy'):
        prefix = path.name[:-len('_states.npy')]
        meta = path.with_name(f'{prefix}_meta.json')
        if meta.is_file():
            entries.extend([(meta, '주요 계산 결과'), (path, '전체 계산 상태')])
        elif path.with_name(f'{prefix}_raw.json').is_file():
            entries.append((path, '원시 이력 / 최종 판정 미기록'))
    entries.sort(key=lambda entry: entry[0].stat().st_mtime, reverse=True)
    if not entries:
        print('저장된 결과가 없습니다. 시나리오 계산을 먼저 실행하세요.')
        return
    for i, (p, kind) in enumerate(entries, 1):
        print(f'  [{i}] {kind} · {p.relative_to(RESULTS)}')
    raw = ask('열어 볼 결과의 번호 (Enter 돌아가기) > ')
    if raw in ('', '0'):
        return
    index = int(raw)
    if not 1 <= index <= len(entries):
        raise ValueError('결과 파일 번호 범위를 확인하세요.')
    explore(entries[index - 1][0])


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
    write_json(manifest, record)
    final_meta = run_dir / f'{prefix}_meta.json'
    raw_meta = run_dir / f'{prefix}_raw.json'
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
        if device_transient:
            record.update(artifact_status='none', judgement=None)
            if final_meta.is_file():
                data = json.loads(final_meta.read_text(encoding='utf-8'))
                record.update(artifact_status='complete', judgement=data['judgement']['pass'])
            elif raw_meta.is_file():
                record['artifact_status'] = 'raw'
        write_json(manifest, record)
    path = final_meta if device_transient else run_dir / f'{prefix}_outputs.csv'
    if path.exists() and record['status'] != 'cancelled':
        explore(path)
    elif record['status'] == 'failed':
        print(f'실행 실패. 로그를 확인하세요: {run_dir / "run.log"}')
    if device_transient and raw_meta.is_file() and not final_meta.is_file():
        print(f'저장된 원시 이력: {raw_meta}')


def main(*, banner=True):
    if banner:
        from hamster.banner import print_banner
        print_banner()
    print('\nHAMSTER 시나리오 실행·결과 분석 터미널')
    try:
        while True:
            print('\n[1] 시나리오 폴더에서 선택·실행')
            print('[2] 시나리오 폴더 열기')
            print('[3] 저장된 결과 보기·그래프')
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
