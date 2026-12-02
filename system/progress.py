"""Terminal progress based on actual solver events; no changes to solver steps."""
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
import hashlib
import time
import yaml


@dataclass(frozen=True)
class ProgressOptions:
    every_steps: int
    settings_file: str = ''
    settings_sha256: str = ''

    def __post_init__(self):
        if isinstance(self.every_steps, bool) or not isinstance(self.every_steps, int) or self.every_steps <= 0:
            raise ValueError('progress_logging.every_steps must be a positive integer')


def load_progress_options(config_dir=None):
    root = Path(__file__).resolve().parents[1]
    path = ((Path(config_dir) if config_dir is not None else root / 'config') / 'simulation.yaml').resolve()
    raw = path.read_bytes()
    try:
        data = yaml.safe_load(raw.decode('utf-8-sig'))
    except yaml.YAMLError as exc:
        raise ValueError(f'{path}: invalid simulation settings YAML: {exc}') from exc
    if not isinstance(data, dict) or set(data) != {'progress_logging'}:
        raise ValueError(f'{path}: expected progress_logging mapping')
    progress = data['progress_logging']
    if not isinstance(progress, dict) or set(progress) != {'every_steps'}:
        raise ValueError(f'{path}: progress_logging accepts only every_steps')
    return ProgressOptions(progress['every_steps'], str(path), hashlib.sha256(raw).hexdigest())


class IntegrationProgress:
    def __init__(self, log, options=None, label='hold', step_offset=0, *, residual_ids=()):
        self.log = log
        self.options = options if options is not None else load_progress_options()
        self.label = label
        self.started = time.perf_counter()
        self.step_offset = step_offset
        self.residual_ids = tuple(residual_ids)

    def __call__(self, event):
        phase, t = event['phase'], event['t']
        prefix = f'  [{self.label}]'
        if phase in ('initializing', 'preflight'):
            self.log(f'{prefix} {phase}: t={t:g} s')
            return
        now = time.perf_counter()
        if phase == 'rejected':
            status = 'RETRY' if event.get('will_retry', True) else 'FAILED'
            index = event.get('residual_index')
            reason = event['reason']
            if index is not None and 0 <= index < len(self.residual_ids):
                reason += f' equation={self.residual_ids[index]}'
            self.log(f"{prefix} {status} step={self.step_offset + event['steps']} t={t:.6g} s -> {event['attempted_t']:.6g} s "
                     f"dt={event['step']:.3g} s order={event['order']} "
                     f"rejected={event['rejected_steps']}: {reason}")
            return
        if phase == 'started':
            self.log(f"{prefix} start: {t:g} -> {event['t_end']:g} s")
            return
        if phase != 'accepted':
            return
        steps = self.step_offset + event['steps']
        if steps % self.options.every_steps != 0:
            if t == event['t_end']:
                self.log(f'{prefix} completed: step={steps} t={t:g} s')
            return
        percent = 100 * (t - event['t_start']) / (event['t_end'] - event['t_start'])
        lte = '' if event['error_norm'] is None else f"LTE={event['error_norm']:.2e} "
        self.log(f"{prefix} step={steps} t={t:.6g}/{event['t_end']:g} s ({percent:.1f}%) "
                 f"dt={event['step']:.3g} s order={event['order']} "
                 f"{lte}Newton={event['newton_iterations']} "
                 f"rejected={event['rejected_steps']} wall={now-self.started:.1f} s")


@contextmanager
def result_phase(log, timings, name, *, total=None):
    label = f"  [results/{name}]"
    started = time.perf_counter()
    log(f"{label} started" + (f": {total:,} rows" if total is not None else ""))
    interval = max(1, (total or 0) // 20)

    def progress(processed):
        if total is not None and total > 20 and processed < total and processed % interval == 0:
            log(f"{label} {processed:,}/{total:,} rows, {time.perf_counter() - started:.1f} s")

    try:
        yield progress
    except BaseException:
        log(f"{label} interrupted after {time.perf_counter() - started:.2f} s")
        raise
    else:
        elapsed = time.perf_counter() - started
        timings[name] = elapsed
        log(f"{label} finished: {elapsed:.2f} s")
