"""실행 진입점.

기본(인자 없음 또는 --menu)은 HAMSTER 터미널 메뉴를 연다.
--demo는 실제 원자로가 아닌 3변수 Demo DAE를 계산한다 (output/results/demo_dae.csv).
--scenario steady_state 는 config에서 실제 장치 모델로 S0 정상상태를 조립·풀이한다 (system/simulation.py).
--transient <시나리오> --condition <조건> 은 정상 초기화 → 과도 이전 → 사건 재시작 적분 (system/transient.py).
미정 입력이 있으면 파일·키·시나리오를 적고 종료 코드 2로 실패한다.
"""
import argparse
import csv
import sys
from pathlib import Path
import yaml
from examples.demo_system import make_demo_system
from solvers import DASSL, IntegrationFailure
from solvers.newton import NewtonOptions
from system.progress import IntegrationProgress, load_progress_options


def run_demo(config_path='config/solver.yaml', write_output=True):
    progress_options = load_progress_options()
    root = Path(__file__).resolve().parent
    config_path = Path(config_path)
    if not config_path.is_absolute():
        config_path = root / config_path
    config = yaml.safe_load(config_path.read_text(encoding='utf-8'))['solver']
    system = make_demo_system()
    options = NewtonOptions(max_iter=config['newton_max_iter'],
                            atol=config['newton_atol'], rtol=config['newton_rtol'])
    step_options = {
        key: config[key] for key in ('rtol', 'atol', 'min_step', 'max_step', 'max_steps', 'max_retries')
        if key in config
    }
    solver = DASSL(dt=config['dt'], max_order=config.get('max_order', 5), method=config.get('method', 'DASSL'),
                   newton_options=options, residual_scale=system.residual_scales(),
                   **step_options)
    result = solver.solve(system.residual,
                          t_span=(config['t_start'], config['t_end']),
                          y0=system.registry.initial_state(),
                          differential_mask=system.registry.differential_mask(),
                          preflight=system.validate_for_solve,
                          progress=IntegrationProgress(lambda message: print(message, flush=True),
                                                       progress_options, label='demo'))
    if write_output:
        out = root / 'output' / 'results'
        out.mkdir(parents=True,exist_ok=True)
        filepath = out / 'demo_dae.csv'
        with filepath.open('w',encoding='utf-8',newline='') as f:
            writer = csv.writer(f)
            writer.writerow(['time_s','demo.hot_T_K','demo.cold_T_K','demo.q_dot_W'])
            for t, state in zip(result.t,result.y):
                writer.writerow([t,*state])
        print(f"[DEMO only] wrote: {filepath}")
    print(f"[DEMO only] Method: {result.method}")
    print(f"Steps: {len(result.orders)} accepted, {result.rejected_steps} rejected; "
          f"max order used: {max(result.orders)}")
    print(f"Final t: {result.t[-1]:.3f}s; final y: {result.y[-1]}")
    return result

def run_scenario_cli(args):
    """--scenario: success 0, invalid/unsupported input 2, numerical/verdict failure 3."""
    from models._inputs import ModelInputMissing
    from solvers import IntegrationFailure
    from solvers.newton import NewtonFailure
    from system.simulation import SimulationFailure, run_scenario
    try:
        report = run_scenario(args.scenario, args.condition, assumptions=args.assumptions or (),
                              config_dir=args.config_dir, hold=not args.no_hold, output_dir=args.output_dir)
    except (ModelInputMissing, NotImplementedError, FileNotFoundError, KeyError, ValueError, yaml.YAMLError) as exc:
        print(f"[{args.scenario}] not run — missing input or implementation:", file=sys.stderr)
        print(exc, file=sys.stderr)
        return 2
    except (SimulationFailure, NewtonFailure, IntegrationFailure, FloatingPointError) as exc:
        print(f"[{args.scenario}] numerical solve failed: {exc}", file=sys.stderr)
        return 3
    print("  final summary (SI):" if report.event_transient else "  summary (SI):")
    for key, value in report.summary.items():
        print(f"    {key}: {value:.6g}" if isinstance(value, float) else f"    {key}: {value}")
    for key, row in report.checks.get("acceptance", {}).items():
        print(f"  acceptance {key}: {row['computed']:.6g} <= {row['limit']:.6g} -> {'PASS' if row['pass'] else 'FAIL'}")
    for key, row in report.checks.get("numerical_acceptance", {}).items():
        if row["pass"] is None:
            print(f"  numerical {key}: SKIPPED")
        else:
            print(f"  numerical {key}: {row['computed']:.3g} <= {row['limit']:.3g} -> "
                  f"{'PASS' if row['pass'] else 'FAIL'}")
    meta = report.steady.built.describe()
    if meta["assumptions"] or meta["calibration"]:
        print(f"  [가정] {len(meta['assumptions'])} provisional input(s), {len(meta['calibration'])} calibrated K value(s) "
              "used — see *_meta.json")
    return 0 if report.checks["passed"] else 3


def run_transient_cli(args):
    """--transient: success 0, invalid input 2, numerical/verdict failure 3."""
    from models._inputs import ModelInputMissing
    from solvers import IntegrationFailure
    from solvers.newton import NewtonFailure
    from system.simulation import SimulationFailure
    from system.transient import run_transient_scenario
    try:
        progress_dir = args.config_dir
        if progress_dir is not None and not (Path(progress_dir) / 'simulation.yaml').exists():
            progress_dir = None
        report = run_transient_scenario(args.transient, args.condition, assumptions=args.assumptions or (),
                                        config_dir=args.config_dir, output_dir=args.output_dir,
                                        progress_options=load_progress_options(progress_dir))
    except (ModelInputMissing, NotImplementedError, FileNotFoundError, KeyError, ValueError, yaml.YAMLError) as exc:
        print(f"[{args.transient}] not run — missing input or implementation:", file=sys.stderr)
        print(exc, file=sys.stderr)
        return 2
    except (SimulationFailure, NewtonFailure, IntegrationFailure, FloatingPointError) as exc:
        print(f"[{args.transient}] numerical solve failed: {exc}", file=sys.stderr)
        return 3
    except OSError as exc:
        print(f"[{args.transient}] result I/O failed: {exc}", file=sys.stderr)
        return 3
    j = report.judgement
    print(f"  judgement: {'PASS' if j['pass'] else 'FAIL'} (conservation {j['conservation_pass']}, "
          f"ranges {j['range_pass']}, events {j.get('events_pass', True)}, acceptance {[k for k, v in j['acceptance'].items() if not v['pass']] or 'ok'})")
    vs = report.verification_status()
    print(f"  code_complete {vs['code_complete']}, data_validated {vs['data_validated']} "
          f"({len(vs['unvalidated_inputs_[가정]'])} [가정]/test_only input(s))")
    return 0 if j['pass'] else 3


def run_calibration_cli(args):
    """--calibrate: success 0, invalid input 2, numerical/calibration failure 3."""
    from models._inputs import ModelInputMissing
    from solvers import IntegrationFailure
    from solvers.newton import NewtonFailure
    from system.builder import load_inputs, validate_project_scope
    from system.calibration import CalibrationError, calibrate_pressure_losses, write_calibration
    from system.simulation import SimulationFailure
    try:
        inputs = load_inputs(args.scenario or 'steady_state', args.condition or 'system_loop',
                             config_dir=args.config_dir, assumptions=args.assumptions or ())
        validate_project_scope(inputs)
        print(f"[K calibration] {inputs.scenario_name}/{inputs.condition_name}")
        cal = calibrate_pressure_losses(inputs)
    except (ModelInputMissing, NotImplementedError, FileNotFoundError, KeyError, ValueError, yaml.YAMLError) as exc:
        print("[K calibration] failed:", file=sys.stderr)
        print(exc, file=sys.stderr)
        return 2
    except (CalibrationError, SimulationFailure, NewtonFailure, IntegrationFailure, FloatingPointError) as exc:
        print(f"[K calibration] numerical solve failed: {exc}", file=sys.stderr)
        return 3
    print(f"  {'segment':26s} {'target Pa':>10s} {'irrev. Pa':>10s}  K_form increment")
    for seg in cal.segments:
        ks = ', '.join(f"{j}={cal.K[j]:+.4g}" for j in seg.k_junctions)
        print(f"  {seg.name:26s} {seg.design_Pa:10.0f} {cal.losses[seg.name]['irreversible']:10.1f}  {ks}")
    sm = cal.summary
    print(f"  circulator rise {sm['circulator_pressure_rise_Pa']:.0f} Pa = irreversible {sm['sum_irreversible_Pa']:.0f}"
          f" + reversible (gravity, acceleration) {sm['reversible_net_Pa']:.0f}  (PSID 91000)")
    write_calibration(cal, args.calibration_out)
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description='HTGR primary-system simulation')
    parser.add_argument('--demo', action='store_true', help='Run dummy heater/cooler DAE')
    parser.add_argument('--menu', action='store_true', help='Open HAMSTER terminal menu (default)')
    parser.add_argument('--no-banner', action='store_true', help='Hide HAMSTER startup banner')
    parser.add_argument('--solver-config', default='config/solver.yaml', help='demo solver settings')
    parser.add_argument('--scenario', help='scenario file name under <config-dir>/scenarios (e.g. steady_state)')
    parser.add_argument('--transient', help='transient scenario under <config-dir>/scenarios (e.g. transient_cases)')
    parser.add_argument('--condition', help='conditions.<name> (default: scenario default_condition)')
    parser.add_argument('--config-dir', default=None, help='directory with geometry.yaml, operation.yaml, scenarios/')
    parser.add_argument('--assumptions', action='append',
                        help='[가정] file filling null inputs (repeatable); see docs/config_schema.md')
    parser.add_argument('--calibration', action='append',
                        help='calibration file (e.g. config/calibration/s0_pressure_loss_K.yaml), repeatable')
    parser.add_argument('--calibrate', action='store_true',
                        help='calibrate junction K to the PSID loss allocation (S0 system_loop) and write a file')
    parser.add_argument('--calibration-out', default='config/calibration/s0_pressure_loss_K.yaml')
    parser.add_argument('--output-dir', default=None, help='default output/results')
    parser.add_argument('--no-hold', action='store_true', help='skip the hold (no-disturbance) integration check')
    args = parser.parse_args(argv)
    if args.menu and (args.demo or args.scenario or args.calibrate or args.transient):
        parser.error('--menu cannot be combined with --demo, --scenario, --transient or --calibrate')
    if args.scenario and args.demo:
        parser.error('--demo and --scenario are exclusive')
    if args.transient and (args.scenario or args.demo or args.calibrate or args.no_hold):
        parser.error('--transient cannot be combined with --scenario, --demo, --calibrate or --no-hold')
    if args.calibrate and (args.demo or args.calibration):
        parser.error('--calibrate cannot be combined with --demo or --calibration')
    if not (args.scenario or args.calibrate or args.transient) and any((args.condition, args.config_dir, args.assumptions,
                                                                        args.calibration, args.output_dir, args.no_hold)):
        parser.error('scenario options require --scenario, --transient (or --calibrate)')
    args.assumptions = (args.assumptions or []) + (args.calibration or [])
    if args.calibrate:
        return run_calibration_cli(args)
    if args.transient:
        return run_transient_cli(args)
    if args.scenario:
        return run_scenario_cli(args)
    if args.demo or (not args.menu and args.solver_config != 'config/solver.yaml'):
        try:
            run_demo(args.solver_config)
        except (OSError, ValueError) as exc:
            print(f'Demo settings error: {exc}', file=sys.stderr)
            return 2
        except IntegrationFailure as exc:
            print(f'Demo numerical solve failed: {exc}', file=sys.stderr)
            return 3
        return 0
    from hamster.terminal import main as terminal_main
    return terminal_main(banner=not args.no_banner)


if __name__ == '__main__':
    raise SystemExit(main())
