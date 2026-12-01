"""Inspect saved CSV time histories and plot selected variables without rerunning physics."""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

if __package__:
    from .result_labels import COMMON_VARIABLES, event_label, variable_label
else:
    from result_labels import COMMON_VARIABLES, event_label, variable_label

_LEGACY_UNITS = {
    'core.power.P_total': 'W',
    'p_sys': 'Pa',
    'relief_valve.x': '1',
    'rpv.T': 'K',
    'sg.wall.T': 'K',
    'sg.retained_secondary.T': 'K',
}


@dataclass
class Dataset:
    path: Path
    names: list[str]
    time: np.ndarray
    values: np.ndarray
    units: dict
    meta: dict


def read_dataset(path) -> Dataset:
    path = Path(path).resolve()
    meta = {}
    if path.name.endswith('_meta.json'):
        meta = json.loads(path.read_text(encoding='utf-8'))
        path = path.with_name(meta['files']['outputs'])
    meta_path = None
    for suffix in ('_states.csv', '_outputs.csv'):
        if path.name.endswith(suffix):
            meta_path = path.with_name(path.name[:-len(suffix)] + '_meta.json')
    if meta_path and meta_path.is_file():
        meta = json.loads(meta_path.read_text(encoding='utf-8'))
    with path.open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.reader(f))
    if not rows or rows[0][0:1] != ['time_s'] or len(rows[0]) < 2:
        raise ValueError('CSV must start with time_s and contain at least one variable')
    if len(set(rows[0])) != len(rows[0]):
        raise ValueError('Duplicate CSV column names')
    if len(rows) < 2 or any(len(row) != len(rows[0]) for row in rows[1:]):
        raise ValueError('CSV is empty or has inconsistent row lengths')
    data = np.asarray(rows[1:], dtype=float)
    if not np.all(np.isfinite(data)) or np.any(np.diff(data[:, 0]) <= 0):
        raise ValueError('CSV requires finite values and strictly increasing time')
    units = dict(meta.get('units', {}))
    units.update(meta.get('output_units_inferred', {}))
    return Dataset(path, rows[0][1:], data[:, 0], data[:, 1:], units, meta)


def unit_of(dataset: Dataset, name: str) -> str:
    unit = dataset.units.get(name)
    if unit:
        return unit
    # Older result metadata omits some units, including reactor thermal power.
    known_unit = _LEGACY_UNITS.get(name.split('[', 1)[0])
    if known_unit:
        return known_unit
    # Demo files have no metadata. Other unknown units remain explicit.
    if name.startswith('demo.'):
        return 'K' if name.endswith('_T_K') else 'W' if name.endswith('_W') else '?'
    return '?'


def matching_variables(dataset: Dataset, query: str) -> list[str]:
    words = query.casefold().split()
    units = {'K': '온도', 'Pa': '압력', 'kg/s': '유량', 'W': '열률 열전달 출력'}
    names = list(dict.fromkeys((*COMMON_VARIABLES, *dataset.names)))
    available = set(dataset.names)
    matches = []
    for name in names:
        if name in available:
            unit = unit_of(dataset, name)
            searchable = f'{variable_label(name)} {name} {unit} {units.get(unit, "")}'.casefold()
            if all(word in searchable for word in words):
                matches.append(name)
    return matches


def describe(dataset: Dataset, *, brief=False) -> None:
    print(f'\n결과 파일 {dataset.path}')
    print(f'변수 {len(dataset.names)}개 / 저장 시점 {len(dataset.time)}개 / '
          f'{dataset.time[0]:g} ~ {dataset.time[-1]:g}초')
    if brief:
        return
    if len(dataset.time) == 1:
        print('단일 시점 결과입니다. 시간 변화는 확인할 수 없습니다.')
    else:
        print('저장 시점의 실제 시간값을 사용합니다. 간격은 일정하지 않을 수 있습니다.')
    m = dataset.meta
    if not m:
        return
    print(f"조건: {m.get('scenario')} / {m.get('condition')}")
    device_run = m.get('judgement')
    passed = device_run['pass'] if device_run is not None else m.get('passed')
    print(f"수행한 검사: {'PASS' if passed else 'FAIL'} / "
          f"정상 유지 검사: {'수행' if m.get('hold_verified') else '미수행'}")
    print('검사 통과는 독립 물리 검증 완료를 뜻하지 않습니다.')
    transient = m.get('event_transient')
    if device_run is not None:
        for event in m.get('events', []):
            at = event.get('fired_at')
            status = f'{at:g} s' if at is not None else '미발생'
            print(f"이벤트: {event_label(event['name'])} ({event['action']}) — {status}")
        print(f"보존 검사: {device_run['conservation_pass']} / 범위 검사: {device_run['range_pass']}")
    elif transient:
        for event in transient['events']:
            target = (f"출력 {event['target_fraction']*100:g}%" if 'target_fraction' in event else
                      f"{event['target']} = {event['target_value']:g} {event['unit']}")
            print(f"이벤트: {event['at_s']:g}초부터 {event['duration_s']:g}초 동안 {target}로 변경")
        print('이벤트 전 정상 유지와 이벤트 후 응답을 포함합니다. SG U는 초기 정상해 값으로 고정합니다.')
    else:
        print('S0 시간 이력은 무외란 유지 계산입니다. 사고 응답이 아닙니다.')
    criteria = device_run['acceptance'] if device_run is not None else m.get('acceptance', {})
    for key, row in criteria.items():
        value = row.get('computed_max', row.get('computed'))
        print(f"  {key}: {value:.6g} <= {row['limit']:.6g} "
              f"({'PASS' if row['pass'] else 'FAIL'})")
        if row.get('scope') == 'whole_history':
            print(f"    전체 저장 이력 중 최댓값, 발생 시각 {row['time_s']:g} s")
    for key, row in m.get('numerical_acceptance', {}).items():
        verdict = '미수행' if row['pass'] is None else 'PASS' if row['pass'] else 'FAIL'
        print(f'  {key}: {verdict}')
    print('최종 시점 요약 (SI):' if transient or device_run is not None else '정상해 요약 (SI):')
    values = m.get('summary_final', {}) if device_run is not None else m.get('summary', {})
    for key, value in values.items():
        label = 'compact_center_temperature_max_K' if key == 'fuel_temperature_max_K' else key
        print(f'  {label}: {value:.6g}' if isinstance(value, (int, float)) else f'  {label}: {value}')
    print('fuel_temperature_max_K는 컴팩트 중심온도 추정값입니다 (TRISO 커널 온도 아님).')


def statistics(dataset: Dataset, names: list[str]) -> None:
    for name in names:
        v = dataset.values[:, dataset.names.index(name)]
        lo, hi = int(np.argmin(v)), int(np.argmax(v))
        print(f'{variable_label(name)} [{unit_of(dataset, name)}]\n'
              f'  처음 {v[0]:.8g} / 마지막 {v[-1]:.8g} / 변화량 {v[-1]-v[0]:.6g}\n'
              f'  최솟값 {v[lo]:.8g} ({dataset.time[lo]:g}초) / '
              f'최댓값 {v[hi]:.8g} ({dataset.time[hi]:g}초)')


def _minmax(values: np.ndarray) -> np.ndarray:
    # Scaling first also handles a range that would overflow when subtracting its extrema.
    magnitude = float(np.max(np.abs(values)))
    if magnitude == 0:
        return np.zeros_like(values)
    scaled = values / magnitude
    lo, hi = scaled.min(), scaled.max()
    if hi - lo <= 16 * np.finfo(float).eps:
        return np.zeros_like(values)
    return (scaled - lo) / (hi - lo)


def parse_time_seconds(value: str) -> float:
    """Read a time in seconds, minutes, or hours. A bare number means seconds."""
    match = re.fullmatch(r'([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)\s*(s|초|min|분|h|시간)?',
                         value.strip().lower())
    if match is None:
        raise ValueError('시간은 숫자와 단위로 입력하세요. 예시 30초, 5분, 2시간')
    number, unit = match.groups()
    seconds = float(number) * {'min': 60, '분': 60, 'h': 3600, '시간': 3600}.get(unit, 1)
    if not math.isfinite(seconds):
        raise ValueError('유한한 시간값을 입력하세요.')
    return seconds


def time_window(dataset: Dataset, time_range=None) -> tuple[float, float, slice]:
    """Validate optional bounds in seconds and select the saved samples between them."""
    first, last = float(dataset.time[0]), float(dataset.time[-1])
    start, end = (None, None) if time_range is None else time_range
    start = first if start is None else float(start)
    end = last if end is None else float(end)
    if not (first <= start <= end <= last):
        raise ValueError(f'{first} ~ {last}초 안에서 시작 시간과 끝 시간을 순서대로 입력하세요.')
    left = int(dataset.time.searchsorted(start))
    right = int(dataset.time.searchsorted(end, side='right'))
    if left == right:
        raise ValueError('이 구간에 저장된 시점이 없습니다. 시간 범위를 넓혀 주세요.')
    return start, end, slice(left, right)


def plot_dataset(dataset: Dataset, names: list[str], destination, *, show=False,
                 celsius=False, delta=False, normalize=False, time_range=None, line_only=False) -> Path:
    """Plot saved samples in the requested time range, with bounds given in seconds."""
    if not names or len(set(names)) != len(names):
        raise ValueError('Select one or more distinct variables')
    if any(name not in dataset.names for name in names):
        raise ValueError('Unknown variable in selection')
    if delta and normalize:
        raise ValueError('Choose either change from the initial value or normalization')
    start, end, samples = time_window(dataset, time_range)
    time_scale, time_unit = (3600, 'h') if end >= 7200 else (1, 's')
    time = dataset.time[samples] / time_scale
    if line_only and len(time) < 2:
        raise ValueError('선만 그리려면 구간에 저장 시점이 두 개 이상 있어야 합니다.')
    try:
        import matplotlib
        if not show:
            matplotlib.use('Agg')
        from matplotlib import pyplot as plt
        from matplotlib.ticker import ScalarFormatter
    except ImportError as exc:
        raise ValueError('Plotting requires: python -m pip install -r requirements.txt') from exc
    line_style = {'marker': 'None'} if line_only else {
        'marker': '.', 'markersize': 3, 'markevery': max(1, math.ceil(len(time) / 80)),
    }
    groups = {'normalized': names} if normalize else {}
    if not normalize:
        for name in names:
            unit = unit_of(dataset, name)
            # Keep unknown units separate in plots of physical values.
            groups.setdefault(unit if unit != '?' else name, []).append(name)
    fig, axes = plt.subplots(len(groups), 1, squeeze=False,
                             figsize=(11, max(3.5, 3.2 * len(groups))), layout='constrained')
    try:
        for ax, selected in zip(axes[:, 0], groups.values()):
            unit = unit_of(dataset, selected[0])
            plotted = []
            for name in selected:
                source = dataset.values[:, dataset.names.index(name)]
                v = source[samples]
                if normalize:
                    v = _minmax(v)
                elif delta:
                    v = v - source[0]
                elif celsius and unit == 'K':
                    v = v - 273.15
                plotted.append(v)
                ax.plot(time, v, label=variable_label(name, korean=False), **line_style)
            if normalize:
                ylabel = 'Normalized (0–1)'
            else:
                display_unit = '°C' if celsius and unit == 'K' else unit
                change = 'Change ' if delta else ''
                ylabel = f'{change}[{display_unit}]'
            ax.set_ylabel(ylabel)
            ax.set_xlabel(f'Time [{time_unit}]')
            if time_range is not None and start < end:
                ax.set_xlim(start / time_scale, end / time_scale)
            ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
            if normalize:
                ax.set_ylim(-0.03, 1.03)
                ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
            elif delta:
                ax.ticklabel_format(axis='y', style='sci', scilimits=(-3, 4), useOffset=False)
            else:
                # A steady hold can vary at roundoff level. Do not magnify that
                # noise into a full-height apparent physical transient.
                all_values = np.concatenate(plotted)
                low, high = float(all_values.min()), float(all_values.max())
                minimum_span = max(abs(low), abs(high), 1.0) * 0.001
                if high - low < minimum_span:
                    midpoint = low + (high - low) / 2
                    ax.set_ylim(midpoint - minimum_span / 2, midpoint + minimum_span / 2)
            ax.grid(True, alpha=0.25)
            for event in (dataset.meta.get('event_transient') or {}).get('events', []):
                at = event['at_s']
                until = at + event['duration_s']
                if start <= at <= end:
                    ax.axvline(at / time_scale, color='gray', linestyle='--', linewidth=1,
                               label=f'Input change starts ({at / time_scale:g} {time_unit})')
                if start <= until <= end:
                    ax.axvline(until / time_scale, color='gray', linestyle=':', linewidth=1,
                               label=f'Input change ends ({until / time_scale:g} {time_unit})')
            for event in dataset.meta.get('events', []):
                at = event.get('fired_at')
                if at is not None and start <= at <= end:
                    ax.axvline(at / time_scale, color='gray', linestyle='--', linewidth=1,
                               label=event_label(event['name'], korean=False))
            ax.legend(fontsize=8, loc='upper left', bbox_to_anchor=(1, 1))
        title = ' / '.join(str(dataset.meta.get(k) or '') for k in ('scenario', 'condition')).strip(' /')
        if normalize:
            title_suffix = 'Min–max normalization'
        elif delta:
            title_suffix = 'Change from initial value'
        else:
            title_suffix = ''
        fig.suptitle(' | '.join(filter(None, (title or dataset.path.stem, title_suffix))))
        destination = Path(destination).resolve()
        if destination.suffix.lower() not in {'.png', '.svg', '.pdf'}:
            raise ValueError('Plot extension must be .png, .svg or .pdf')
        destination.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(destination, dpi=160)
        if show:
            plt.show()
        return destination
    finally:
        plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description='저장한 HTGR 계산 결과 보기 및 그래프 저장')
    parser.add_argument('file', help='결과 CSV 또는 판정 JSON 파일')
    parser.add_argument('--list', action='store_true', help='그래프 변수 목록 표시')
    parser.add_argument('--filter', default='', help='변수 검색어 (예시 연료 온도, p_sys)')
    parser.add_argument('--variables', nargs='+', help='목록의 괄호 안에 표시된 CSV 변수명')
    parser.add_argument('--save', help='그래프를 저장할 PNG, SVG 또는 PDF 경로')
    parser.add_argument('--show', action='store_true', help='그래프 창 열기')
    parser.add_argument('--celsius', action='store_true', help='온도를 섭씨로 표시')
    parser.add_argument('--start', help='그래프 시작 시간 (예시 30s, 2h)')
    parser.add_argument('--end', help='그래프 끝 시간 (예시 60s, 10h)')
    parser.add_argument('--line-only', action='store_true', help='점 없이 선만 표시')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--delta', action='store_true', help='초기값 대비 변화량 표시')
    mode.add_argument('--normalize', action='store_true', help='변수별 최솟값 0, 최댓값 1로 정규화')
    args = parser.parse_args(argv)
    try:
        ds = read_dataset(args.file)
        describe(ds)
        if args.list:
            for name in matching_variables(ds, args.filter):
                print(f'  {variable_label(name)} [{unit_of(ds, name)}] ({name})')
        if args.variables:
            if any(name not in ds.names for name in args.variables):
                raise ValueError('Unknown variable; use --list to inspect available names')
            statistics(ds, args.variables)
            dest = args.save or ds.path.parent / 'figures' / (ds.path.stem + '.png')
            time_range = None
            if args.start is not None or args.end is not None:
                start = parse_time_seconds(args.start) if args.start is not None else None
                end = parse_time_seconds(args.end) if args.end is not None else None
                time_range = (start, end)
            path = plot_dataset(ds, args.variables, dest, show=args.show, celsius=args.celsius,
                                delta=args.delta, normalize=args.normalize, time_range=time_range,
                                line_only=args.line_only)
            print(f'그래프 저장 위치 {path}')
        elif args.save or args.show or args.start is not None or args.end is not None or args.line_only:
            raise ValueError('그래프 옵션을 사용하려면 --variables로 표시할 항목을 지정하세요.')
        return 0
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f'Result error: {exc}', file=__import__('sys').stderr)
        return 2


if __name__ == '__main__':
    raise SystemExit(main())
