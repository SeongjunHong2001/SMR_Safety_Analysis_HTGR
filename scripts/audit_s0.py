"""Reproducible S0 audit: both domains, dense/sparse agreement and time refinement.

Run from the repository root: python scripts/audit_s0.py
This power perturbation is a numerical experiment, not an LOFC scenario.
"""
from dataclasses import replace
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from solvers import DASSL
from system.builder import build_system
from system.simulation import jacobian_pattern, run_scenario, solve_steady, summary, transfer_state
from validation.conservation import transient_balance


def power_ramp(t):
    fraction = 0.5 * (1 - np.cos(np.pi * np.clip(t / 0.5, 0, 1)))
    return 3.5e8 * (1 + 0.1 * fraction)


def perturbation(report, *, rtol, max_step):
    ver = report.transient
    built = build_system(ver.built.inputs, mode="transient", U_sg=ver.U_sg, power=power_ramp)
    system, reg = built.system, built.system.registry
    y = transfer_state(ver.built, ver.y, built)
    pattern = jacobian_pattern(system, 0, y, np.zeros_like(y))
    result = DASSL(dt=0.025, rtol=rtol, atol=rtol, max_step=max_step,
                   residual_scale=system.residual_scales()).solve(
        system.residual, t_span=(0, 3), y0=y, differential_mask=reg.differential_mask(),
        jacobian_sparsity=pattern)
    balance = transient_balance(built, result.t, result.y)
    values = summary(built, result.t[-1], result.y[-1])
    initial = summary(built, 0, result.y[0])
    assert values["fuel_temperature_max_K"] > initial["fuel_temperature_max_K"]
    assert values["p_sys_Pa"] > initial["p_sys_Pa"]
    assert balance["mass_error_rel_max"] < 1e-8
    print(f"ramp rtol={rtol:g}: mass={balance['mass_error_rel_max']:.3g}, "
          f"energy max/end={balance['energy_error_rel_max']:.3g}/{balance['energy_error_rel_end']:.3g}", flush=True)
    return {"rtol": rtol, "max_step_s": max_step, "accepted_steps": len(result.orders),
                           "rejected_steps": result.rejected_steps,
                           "mass_error_rel_max": balance["mass_error_rel_max"],
                           "energy_error_rel_max": balance["energy_error_rel_max"],
                           "energy_error_rel_end": balance["energy_error_rel_end"], "summary": values,
                           "final_state": result.y[-1].tolist(), "times_s": result.t.tolist()}


def source_digest():
    """Resume only computations made with identical code and YAML inputs."""
    files = [ROOT / "main.py", Path(__file__).resolve()]
    for directory in ("solvers", "system", "models", "physics", "interfaces", "validation"):
        files.extend((ROOT / directory).rglob("*.py"))
    for directory in ("config", "data"):
        files.extend((ROOT / directory).rglob("*.yaml"))
    digest = hashlib.sha256()
    for path in sorted(files):
        digest.update(path.relative_to(ROOT).as_posix().encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def differences(a, b, scale):
    return {"scaled_max": float(np.max(np.abs(np.asarray(a["final_state"]) - b["final_state"]) / scale)),
            "fuel_temperature_K": abs(a["summary"]["fuel_temperature_max_K"] - b["summary"]["fuel_temperature_max_K"]),
            "pressure_Pa": abs(a["summary"]["p_sys_Pa"] - b["summary"]["p_sys_Pa"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume", action="store_true", help="reuse completed phases if code and inputs are unchanged")
    args = parser.parse_args()
    path = ROOT / "output/results/s0_numerical_audit.json"
    digest = source_digest()
    result = {"source_sha256": digest, "power_ramp": {}}
    if args.resume and path.is_file():
        result = json.loads(path.read_text(encoding="utf-8"))
        if result.get("source_sha256") != digest:
            parser.error("saved audit uses different code/inputs; run again without --resume")

    def save():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")

    if "core" not in result:
        core = run_scenario("steady_state", "core_benchmark")
        result["core"] = core.metadata()
        save()
    # Rebuild the loop's state even on resume; the expensive completed hold and
    # perturbation phases are reused only after the source/input digest matches.
    loop = run_scenario("steady_state", "system_loop",
                         assumptions=["config/calibration/s0_pressure_loss_K.yaml"],
                         hold="loop" not in result, write="loop" not in result)
    if "loop" not in result:
        result["loop"] = loop.metadata()
        save()
    if "dense_sparse_steady_scaled_difference" not in result:
        dense = solve_steady(loop.steady.built, replace(loop.settings, sparse_jacobian=False))
        result["dense_sparse_steady_scaled_difference"] = float(np.max(np.abs(dense.y - loop.steady.y)
                                                      / loop.steady.built.system.registry.scale_vector()))
        save()
    print(f"dense/sparse steady: {result['dense_sparse_steady_scaled_difference']:.3g}", flush=True)
    ramp = result["power_ramp"]
    ramp["description"] = "+10% cosine ramp over 0.5 s; integrate to 3 s; fixed flow and SG U"
    for label, rtol, step in (("coarse", 1e-5, 0.5), ("medium", 1e-6, 0.05), ("fine", 1e-7, 0.025)):
        if label not in ramp:
            ramp[label] = perturbation(loop, rtol=rtol, max_step=step)
            save()
        print(f"{label}: fuel={ramp[label]['summary']['fuel_temperature_max_K']:.8f} K, "
              f"pressure={ramp[label]['summary']['p_sys_Pa']:.8f} Pa", flush=True)
    scale = loop.transient.built.system.registry.scale_vector()
    cm, mf = differences(ramp["coarse"], ramp["medium"], scale), differences(ramp["medium"], ramp["fine"], scale)
    ramp.update(coarse_to_medium=cm, medium_to_fine=mf)
    result["checks"] = {
        "s0": result["core"]["passed"] and result["loop"]["passed"],
        "dense_sparse": result["dense_sparse_steady_scaled_difference"] < 1e-5,
        "temperature_refined": mf["fuel_temperature_K"] < 0.02 and mf["fuel_temperature_K"] < cm["fuel_temperature_K"],
        "pressure_refined": mf["pressure_Pa"] < 5 and mf["pressure_Pa"] < cm["pressure_Pa"],
        "energy_refined": ramp["fine"]["energy_error_rel_max"] < ramp["medium"]["energy_error_rel_max"]
                          < ramp["coarse"]["energy_error_rel_max"] and ramp["fine"]["energy_error_rel_end"] < 3e-4,
    }
    result["passed"] = all(result["checks"].values())
    save()  # Preserve evidence, including failures, before returning a verdict.
    print(f"coarse/medium: {cm}; medium/fine: {mf}", flush=True)
    print(f"{'PASS' if result['passed'] else 'FAIL'}: {path}")
    return 0 if result["passed"] else 3


if __name__ == "__main__":
    sys.exit(main())
