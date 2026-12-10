#!/usr/bin/env python3
"""Check direct exit status and diagnostics from the native GPU lifecycle probe."""

import argparse
import os
import shlex
import subprocess
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument("--launcher", default="", help="optional one-rank launcher prefix")
    parser.add_argument("--cublas", action="store_true", help="require cuBLAS failure injection cases")
    args = parser.parse_args()

    executable = args.executable.resolve(strict=True)
    launcher = shlex.split(args.launcher)
    args.work_dir.mkdir(parents=True, exist_ok=False)
    factor = "cublasDgetrfBatched"
    solve = "cublasDgetrsBatched"
    cases = [("mapped", "mapped", None, None, [factor, solve])]
    if args.cublas:
        cases.extend([
            ("factor-status", "mapped", factor, f"{factor} failed with status 13", [factor]),
            ("solve-status", "mapped", solve, f"{solve} failed with status 13", [factor, solve]),
        ])
    else:
        cases.append(("missing-info", "missing-info", None,
                      "LUDecompBatched_GPU requires info mapped on the selected device", []))

    failures = 0
    vendor_prefix = "GPU_LIFECYCLE_VENDOR "
    for name, scenario, injected, diagnostic, calls in cases:
        env = os.environ.copy()
        env.pop("XNET_TEST_CUBLAS_FAILURE", None)
        if injected:
            env["XNET_TEST_CUBLAS_FAILURE"] = injected
        command = [*launcher, str(executable), scenario]
        print(f"{name} command: {shlex.join(command)}", flush=True)
        log = args.work_dir / f"{name}.log"
        with log.open("w", encoding="utf-8") as output:
            try:
                status = subprocess.run(command, env=env, stdout=output, stderr=subprocess.STDOUT,
                                        timeout=120, check=False).returncode
            except subprocess.TimeoutExpired:
                status = "timeout"
        # List-directed Fortran output can add blanks between arguments.
        lines = [" ".join(line.split()) for line in log.read_text(errors="replace").splitlines()]
        reached_device = lines.count(f"GPU_LIFECYCLE_PROBE on device {scenario}") == 1
        passed = sum(line.startswith("GPU_LIFECYCLE_PROBE PASS residual ") for line in lines)
        vendor_calls = [line[len(vendor_prefix):] for line in lines if line.startswith(vendor_prefix)]
        if diagnostic is None:
            correct = status == 0 and passed == 1
        else:
            correct = status == 1 and passed == 0 and lines.count(f"XNet error: {diagnostic}") == 1
        correct = correct and reached_device and vendor_calls == (calls if args.cublas else [])
        print(f"{'PASS' if correct else 'FAIL'} {name} status={status} ({log})", flush=True)
        failures += not correct
    return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
