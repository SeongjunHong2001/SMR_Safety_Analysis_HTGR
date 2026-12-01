"""Specified power ramps after a verified steady-state history."""
from dataclasses import dataclass
import math
import time

import numpy as np

from solvers import DASSL, IntegrationResult

INPUT_UNITS = {'core.power': 'W', 'main_circulator.mass_flow': 'kg/s'}


@dataclass(frozen=True)
class InputSignal:
    target: str
    unit: str
    data: tuple
    interpolation: str = 'linear'

    def __post_init__(self):
        if not isinstance(self.data, (list, tuple)) or any(
                not isinstance(row, (list, tuple)) or len(row) != 2 or
                any(isinstance(value, bool) for value in row) for row in self.data):
            raise ValueError(f'{self.target}: data must contain numeric [time_s, value] pairs')
        points = np.asarray(self.data, dtype=float)
        if points.ndim != 2 or points.shape[1] != 2 or len(points) < 2:
            raise ValueError(f'{self.target}: data must contain at least two [time_s, value] pairs')
        if not np.all(np.isfinite(points)) or points[0, 0] != 0 or np.any(np.diff(points[:, 0]) <= 0):
            raise ValueError(f'{self.target}: times must start at zero and strictly increase; values must be finite')
        if self.target not in INPUT_UNITS or self.unit != INPUT_UNITS[self.target]:
            raise ValueError(f'Unsupported target or unit: {self.target} [{self.unit}]')
        if np.any(points[:, 1] < 0) or (self.target.endswith('mass_flow') and np.any(points[:, 1] <= 0)):
            raise ValueError(f'{self.target}: power must be nonnegative and prescribed flow must be positive')
        if self.interpolation not in {'linear', 'previous', 'half_cosine'}:
            raise ValueError(f'{self.target}: interpolation must be linear, previous or half_cosine')
        object.__setattr__(self, 'data', tuple(tuple(float(v) for v in row) for row in points))

    def __call__(self, t):
        times, values = zip(*self.data)
        i = int(np.searchsorted(times, t, side='right')) - 1
        if i < 0:
            return float(values[0])
        if i >= len(times) - 1 or self.interpolation == 'previous':
            return float(values[i])
        x = (t - times[i]) / (times[i + 1] - times[i])
        if self.interpolation == 'half_cosine':
            x = 0.5 * (1 - math.cos(math.pi * x))
        return float(values[i] + (values[i + 1] - values[i]) * x)

    @property
    def initial_W(self):
        return float(self.data[0][1])

    @property
    def changes(self):
        return [float(self.data[i if self.interpolation == 'previous' else i - 1][0])
                for i in range(1, len(self.data)) if self.data[i][1] != self.data[i - 1][1]]

    @property
    def jumps(self):
        return self.changes if self.interpolation == 'previous' else []

    def metadata(self):
        return {'unit': self.unit, 'interpolation': self.interpolation,
                'after_last': 'hold', 'data': [list(row) for row in self.data]}


@dataclass(frozen=True)
class PowerSchedule:
    initial_W: float
    events: tuple

    def __call__(self, t):
        fraction = 1.0
        for event in self.events:
            if t <= event['at_s']:
                break
            x = min(1.0, (t - event['at_s']) / event['duration_s'])
            fraction += (event['target_fraction'] - fraction) * 0.5 * (1 - math.cos(math.pi * x))
            if x < 1:
                break
        return self.initial_W * fraction


def event_settings(inputs, settings):
    scenario = inputs.scenario
    if scenario['solution']['method'] != 'steady_then_transient':
        if scenario.get('events') or scenario.get('inputs'):
            raise ValueError('Nonempty events or inputs require solution.method: steady_then_transient')
        return None
    if scenario.get('controllers'):
        raise NotImplementedError('Feedback controllers are not implemented')
    config = scenario['solution'].get('transient')
    if not isinstance(config, dict):
        raise ValueError('solution.transient must be a mapping')
    result = dict(config)
    allowed = {'t_end_s', 'dt_initial_s', 'rtol', 'atol', 'max_step_s', 'max_order', 'acceptance', 'method'}
    if set(result) - allowed:
        raise ValueError(f'Unknown solution.transient keys: {sorted(set(result) - allowed)}')
    for key in ('t_end_s', 'dt_initial_s', 'rtol', 'atol', 'max_step_s'):
        value = float(result[key])
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f'solution.transient.{key} must be positive and finite')
        result[key] = value
    initial = {'core.power': float(inputs.condition['reactor']['thermal_power_W'])}
    if inputs.closed_loop:
        initial['main_circulator.mass_flow'] = float(inputs.condition['circulator']['mass_flow_kg_s'])
    signals, normalized = {}, []
    definitions = scenario.get('inputs') or {}
    if not isinstance(definitions, dict):
        raise ValueError('inputs must be a mapping of supported target names')
    for target, spec in definitions.items():
        if target not in initial or not isinstance(spec, dict):
            raise ValueError(f'Unsupported input target for this model: {target}')
        if set(spec) - {'unit', 'interpolation', 'after_last', 'data'}:
            raise ValueError(f'{target}: unknown input fields')
        if spec.get('after_last', 'hold') != 'hold':
            raise ValueError(f'{target}: after_last must be hold')
        signal = InputSignal(target, spec.get('unit'), spec['data'],
                             spec.get('interpolation', 'linear'))
        if not math.isclose(signal.data[0][1], initial[target], rel_tol=1e-12, abs_tol=1e-10):
            raise ValueError(f'{target}: first value must match the initial steady operating input')
        if signal.data[-1][0] > result['t_end_s']:
            raise ValueError(f'{target}: data time exceeds transient end time')
        if signal.jumps and max(signal.jumps) >= result['t_end_s']:
            raise ValueError(f'{target}: final step must occur before transient end time')
        signals[target] = signal
        for i in range(1, len(signal.data)):
            a, b = signal.data[i - 1], signal.data[i]
            if a[1] != b[1]:
                normalized.append({'type': 'input_change', 'target': target, 'unit': signal.unit,
                                   'at_s': float(b[0] if signal.interpolation == 'previous' else a[0]),
                                   'duration_s': 0.0 if signal.interpolation == 'previous' else float(b[0]-a[0]),
                                   'initial_value': float(a[1]), 'target_value': float(b[1])})
    events = scenario.get('events') or []
    if not isinstance(events, list):
        raise ValueError('events must be a list')
    previous_end, fraction = 0.0, 1.0
    points = [(0.0, initial['core.power'])]
    for event in events:
        if not isinstance(event, dict) or event.get('type') != 'power_ramp':
            raise ValueError('Only legacy power_ramp events are supported; use inputs for table controls')
        if 'core.power' in signals:
            raise ValueError('core.power has conflicting writers in inputs and events')
        if set(event) - {'type', 'at_s', 'duration_s', 'target_fraction'}:
            raise ValueError('Unknown power_ramp event key')
        row = {'type': 'power_ramp', **{k: float(event[k]) for k in ('at_s', 'duration_s', 'target_fraction')}}
        if any(not math.isfinite(row[k]) for k in ('at_s', 'duration_s', 'target_fraction')):
            raise ValueError('Event values must be finite')
        if row['at_s'] <= 0 or row['at_s'] < previous_end or row['duration_s'] <= 0 or row['target_fraction'] < 0:
            raise ValueError('Power ramps need positive start/duration, nonnegative power and no overlap')
        if row['at_s'] > points[-1][0]:
            points.append((row['at_s'], initial['core.power'] * fraction))
        previous_end = row['at_s'] + row['duration_s']
        if previous_end >= result['t_end_s']:
            raise ValueError('Transient end time must be after every ramp ends')
        fraction = row['target_fraction']
        points.append((previous_end, initial['core.power'] * fraction))
        normalized.append(row)
    if events:
        signals['core.power'] = InputSignal('core.power', 'W', tuple(points), 'half_cosine')
    if not signals:
        raise ValueError('At least one input signal or power ramp is required')
    changes = [t for signal in signals.values() for t in signal.changes]
    if not changes or min(changes) <= 0:
        raise ValueError('Inputs require a positive initial steady hold before the first change')
    if settings.hold is None or settings.hold.t_end_s != min(changes):
        raise ValueError('hold_transient.t_end_s must equal the first event at_s or input change time')
    limits = result.get('acceptance')
    if not isinstance(limits, dict) or set(limits) != {'mass_error_rel_max', 'energy_error_rel_max'}:
        raise ValueError('Transient acceptance requires mass_error_rel_max and energy_error_rel_max')
    result['acceptance'] = {k: float(v) for k, v in limits.items()}
    if any(not math.isfinite(v) or v <= 0 for v in result['acceptance'].values()):
        raise ValueError('Transient acceptance limits must be positive and finite')
    result['signals'], result['events'] = signals, sorted(normalized, key=lambda row: row['at_s'])
    result['boundaries'] = sorted({float(row[0]) for signal in signals.values() for row in signal.data
                                   if settings.hold.t_end_s < row[0] <= result['t_end_s']} | {result['t_end_s']})
    if initial['core.power'] <= 0:
        raise ValueError('Event scenarios require positive initial reactor power')
    DASSL(dt=result['dt_initial_s'], rtol=result['rtol'], atol=result['atol'],
          max_step=result['max_step_s'], max_order=result.get('max_order', 5), method=result.get('method', 'DASSL'))
    return result


@dataclass
class EventResult:
    built: object
    result: IntegrationResult
    schedule: InputSignal
    signals: dict
    events: list
    balance: dict
    whole_balance: dict
    segments: list
    wall_s: float
    initial_summary: dict
    final_summary: dict
    extrema: dict

    def metadata(self):
        return {'events': self.events, 'inputs': {k: v.metadata() for k, v in self.signals.items()}, 'initial_power_W': self.schedule.initial_W,
                'initial_summary': self.initial_summary, 'final_summary': self.final_summary,
                'extrema': self.extrema, 'segments': self.segments, 'wall_s': self.wall_s, 'method': self.result.method,
                'post_event_balance': self.balance, 'whole_history_balance': self.whole_balance,
                'sg_U_fixed_W_m2K': self.initial_summary.get('sg_overall_U_W_m2K'),
                't_end_s': float(self.result.t[-1]),
                'accepted_steps': len(self.result.orders), 'rejected_steps': self.result.rejected_steps}
