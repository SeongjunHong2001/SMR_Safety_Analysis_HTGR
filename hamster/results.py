"""Inspect saved CSV time histories and plot selected variables without rerunning physics."""
from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np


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
    # Demo files have no metadata. Other unknown units remain explicit.
    if name.startswith('demo.'):
        return 'K' if name.endswith('_T_K') else 'W' if name.endswith('_W') else '?'
    return '?'


def describe(dataset: Dataset) -> None:
    print(f'\n파일: {dataset.path}')
    print(f'변수 {len(dataset.names)}개 / 저장 시점 {len(dataset.time)}개 / '
          f'{dataset.time[0]:g} ~ {dataset.time[-1]:g} s')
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
            print(f"이벤트: {event['name']} ({event['action']}) — {status}")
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
        print(f'{name} [{unit_of(dataset, name)}]\n'
              f'  initial={v[0]:.8g}, final={v[-1]:.8g}, change={v[-1]-v[0]:.6g}\n'
              f'  min={v[lo]:.8g} @ {dataset.time[lo]:g}s, '
              f'max={v[hi]:.8g} @ {dataset.time[hi]:g}s')


def plot_dataset(dataset: Dataset, names: list[str], destination, *, show=False,
                 celsius=False, delta=False) -> Path:
    if not names or len(set(names)) != len(names):
        raise ValueError('Select one or more distinct variables')
    if any(name not in dataset.names for name in names):
        raise ValueError('Unknown variable in selection')
    try:
        import matplotlib
        if not show:
            matplotlib.use('Agg')
        from matplotlib import pyplot as plt
        from matplotlib.ticker import ScalarFormatter
    except ImportError as exc:
        raise ValueError('Plotting requires: python -m pip install -r requirements.txt') from exc
    groups = {}
    for name in names:
        unit = unit_of(dataset, name)
        # Do not put quantities of unknown dimension on the same axis.
        groups.setdefault(unit if unit != '?' else name, []).append(name)
    fig, axes = plt.subplots(len(groups), 1, squeeze=False,
                             figsize=(11, max(3.5, 3.2 * len(groups))), layout='constrained')
    try:
        for ax, selected in zip(axes[:, 0], groups.values()):
            unit = unit_of(dataset, selected[0])
            plotted = []
            for name in selected:
                v = dataset.values[:, dataset.names.index(name)].copy()
                if celsius and unit == 'K':
                    v -= 273.15
                if delta:
                    v -= v[0]
                plotted.append(v)
                label = name.replace('T_fuel_max', 'T_compact_center_max')
                ax.plot(dataset.time, v, marker='.', label=label)
            display_unit = 'degC' if celsius and unit == 'K' else unit
            ax.set_ylabel(('Change [' if delta else '[') + display_unit + ']')
            ax.set_xlabel('Time [s]')
            ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
            if delta:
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
                ax.axvline(event['at_s'], color='gray', linestyle='--', linewidth=1,
                           label=f"event {event['at_s']:g}s")
                ax.axvline(event['at_s'] + event['duration_s'], color='gray', linestyle=':', linewidth=1)
            for event in dataset.meta.get('events', []):
                if event.get('fired_at') is not None:
                    ax.axvline(event['fired_at'], color='gray', linestyle='--', linewidth=1,
                               label=event['name'])
            ax.legend(fontsize=8, loc='best')
        fig.suptitle(dataset.path.stem + (' | change from initial value' if delta else ''))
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
    parser = argparse.ArgumentParser(description='Inspect and plot HTGR saved time histories')
    parser.add_argument('file', help='states.csv, outputs.csv or meta.json')
    parser.add_argument('--list', action='store_true', help='list matching variables')
    parser.add_argument('--filter', default='', help='case-insensitive variable substring')
    parser.add_argument('--variables', nargs='+', help='exact CSV column names')
    parser.add_argument('--save', help='PNG, SVG or PDF destination')
    parser.add_argument('--show', action='store_true', help='open the graph window')
    parser.add_argument('--celsius', action='store_true')
    parser.add_argument('--delta', action='store_true', help='plot change from initial value')
    args = parser.parse_args(argv)
    try:
        ds = read_dataset(args.file)
        describe(ds)
        if args.list:
            for name in ds.names:
                if args.filter.lower() in name.lower():
                    print(f'  {name} [{unit_of(ds, name)}]')
        if args.variables:
            if any(name not in ds.names for name in args.variables):
                raise ValueError('Unknown variable; use --list to inspect available names')
            statistics(ds, args.variables)
            dest = args.save or ds.path.parent / 'figures' / (ds.path.stem + '.png')
            print(f'Graph: {plot_dataset(ds, args.variables, dest, show=args.show, celsius=args.celsius, delta=args.delta)}')
        elif args.save or args.show:
            raise ValueError('--save/--show requires --variables')
        return 0
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f'Result error: {exc}', file=__import__('sys').stderr)
        return 2


if __name__ == '__main__':
    raise SystemExit(main())
