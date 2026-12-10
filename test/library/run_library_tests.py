#!/usr/bin/env python3
"""Run real archive consumers and compare with the same-revision legacy caller."""

from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
import tempfile
from pathlib import Path


def run(command: list[str], cwd: Path, log: Path, stdin: str | None = None,
        expect_failure: bool = False, environment: dict[str, str] | None = None) -> str:
    result = subprocess.run(
        command, cwd=cwd, input=stdin, text=True, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, timeout=180, check=False, env=environment,
    )
    log.write_text(result.stdout + f"\nPROCESS_EXIT_STATUS {result.returncode}\n")
    if expect_failure:
        if result.returncode == 0:
            raise RuntimeError(f"{command[0]} unexpectedly returned success; see {log}")
    elif result.returncode:
        raise RuntimeError(f"{command[0]} exited {result.returncode}; see {log}")
    return result.stdout


def check_zero_electrons(xnet_exe: Path, data: Path, table: Path, work: Path) -> None:
    """A supplied positive Ye must not conceal a pure-neutron composition."""
    supplied_values = (0.0, 0.5) if 'n' in (data / 'sunet').read_text().split() else (0.0,)
    for supplied_ye in supplied_values:
        case = work / f"{data.name}-zero-electrons-{supplied_ye}"
        case.mkdir()
        (case / data.name).symlink_to(data, target_is_directory=True)
        (case / table.name).symlink_to(table)
        (case / "ab_neutrons").write_text(f"Pure neutrons\nn 1.0\nye {supplied_ye}\n")
        (case / "thermo").write_text("Constant conditions\n0.0\n0.1\n0.0\n"
                                    "0.0 1.75 1.0e7 0.5\n0.1 1.75 1.0e7 0.5\n")
        (case / "controls.nml").write_text(
            f"&xnet_controls\n data_dir='{data.name}', idiag=-2, t9nse=11.0,\n"
            " inab_files(1)='ab_neutrons', thermo_files(1)='thermo',\n/\n")
        output = run([str(xnet_exe)], case, case / "xnet.log", expect_failure=True)
        if "Initial composition must have positive electron fraction" not in output:
            raise RuntimeError(f"zero-electron input failed for the wrong reason; see {case / 'xnet.log'}")
    print("PASS standalone rejects zero-electron composition", flush=True)


def check_convergence_controls(api_exe: Path, xnet_exe: Path, data: Path, table: Path, work: Path) -> None:
    """Exercise the same convergence controls through both public entry points."""
    bad_norm = "BDF iconvc must be between 0 and 3"
    zero_floors = "BDF requires yacc or ymin to be positive"
    cases = [
        (1, 0, "0.0", "0.0", ""),
        (1, -1, "0.0", "0.0", ""),
        (1, 4, "0.0", "0.0", ""),
        (3, -1, "1.0e-7", "1.0e-30", bad_norm),
        (3, 4, "1.0e-7", "1.0e-30", bad_norm),
    ]
    for norm in range(4):
        cases.extend([
            (3, norm, "1.0e-7", "0.0", ""),
            (3, norm, "0.0", "1.0e-7", ""),
            (3, norm, "0.0", "0.0", zero_floors),
        ])

    failures = []
    for solver, norm, yacc, ymin, diagnostic in cases:
        case = work / f"convergence-{solver}-{norm}-{yacc}-{ymin}"
        case.mkdir()
        (case / data.name).symlink_to(data, target_is_directory=True)
        (case / table.name).symlink_to(table)
        (case / "thermo").write_text(
            "Convergence controls check\n0.0\n1.0e-4\n0.0\n"
            "0.0 1.75 1.0e7 0.5\n1.0e-4 1.75 1.0e7 0.5\n"
        )
        abundance = f"{data.name}/ab_co"
        if solver == 1:
            # Keep BE's relative correction defined with ymin=0 and zero floors.
            abundance = "ab_all"
            species = (data / "sunet").read_text().split()
            (case / abundance).write_text(
                "All species present\n" + "".join(f"{name} 1.0e-3\n" for name in species)
            )
        (case / "controls.nml").write_text(
            f"&xnet_controls\n isolv={solver}, iconvc={norm}, yacc={yacc}, ymin={ymin},\n"
            f" kitmx=10, idiag=0, data_dir='{data.name}',\n"
            f" inab_files(1)='{abundance}', thermo_files(1)='thermo',\n/\n"
        )
        api_log = case / "api.log"
        xnet_log = case / "xnet.log"
        try:
            output = run([str(api_exe), data.name, str(solver), "0", "convergence-controls"],
                         case, api_log, stdin=f"{norm} {yacc} {ymin}\n")
            expected = "CONVERGENCE_INIT 1 " + diagnostic if diagnostic else "CONVERGENCE_INIT 0"
            records = [line.rstrip() for line in output.splitlines() if line.startswith("CONVERGENCE_INIT")]
            if records != [expected]:
                raise RuntimeError(f"expected {expected!r}, got {records!r}; see {api_log}")
        except RuntimeError as error:
            failures.append(str(error))

        try:
            output = run([str(xnet_exe)], case, xnet_log, expect_failure=bool(diagnostic))
            if diagnostic:
                lines = [line.strip() for line in output.splitlines()]
                if f"XNet error: {diagnostic}" not in lines or list(case.glob("net_diag*")):
                    raise RuntimeError(f"standalone did not reject controls before evolution; see {xnet_log}")
            elif not any(line.startswith("End ") for line in (case / "net_diag01").read_text().splitlines()):
                raise RuntimeError(f"standalone did not finish the valid trajectory; see {xnet_log}")
        except (RuntimeError, OSError) as error:
            failures.append(str(error))

    if failures:
        raise RuntimeError("Convergence controls failures:\n" + "\n".join(failures))
    print(f"PASS {len(cases)} convergence control combinations through standalone and library", flush=True)


def check_fatal_burns(failure_exe: Path, xnet_exe: Path, data: Path, table: Path, work: Path) -> None:
    """Use real controls/networks to reach integrator-reported and outer step-limit failure."""
    for solver, solver_name in ((1, "BE"), (3, "BDF")):
        for mode in ("step_limit", "integrator"):
            case = work / f"fatal-{solver_name.lower()}-{mode}"
            case.mkdir()
            (case / data.name).symlink_to(data, target_is_directory=True)
            (case / table.name).symlink_to(table)
            public_output = run([str(failure_exe), data.name, str(solver), mode],
                                case, case / "api.log")
            if "HOST_RECEIVED_FATAL_BURN" not in public_output:
                raise RuntimeError(f"API did not return the intended failure; see {case / 'api.log'}")
            if any(line.startswith("End") for line in public_output.splitlines()):
                raise RuntimeError(f"API wrote a successful final state; see {case / 'api.log'}")
            if list(case.glob("ab_fail_*")) or list(case.glob("th_fail_*")):
                raise RuntimeError(f"API wrote standalone failure files in {case}")

            # Run the standalone executable with the same failure-control choices and public C/O input.
            standalone = case / "standalone"
            standalone.mkdir()
            (standalone / data.name).symlink_to(data, target_is_directory=True)
            (standalone / table.name).symlink_to(table)
            (standalone / "thermo").write_text(
                "Constant-condition fatal-burn check\n0.0\n0.1\n0.0\n"
                "0.0 1.75 1.0e7 0.5\n0.1 1.75 1.0e7 0.5\n"
            )
            controls = ["&xnet_controls", f"isolv={solver},", "idiag=0, t9nse=11.0,",
                        f"data_dir='{data.name}',", f"inab_files(1)='{data.name}/ab_co',",
                        "thermo_files(1)='thermo',"]
            if solver == 3:
                controls += ["kitmx=10, iconvc=3, ymin=1.0e-99,"]
            if mode == "step_limit":
                controls += ["kstmx=1,"]
            else:
                if solver == 1:
                    # BE reaches the strict relative-convergence failure with a negative selector.
                    controls += ["tolc=1.0e-30, kitmx=1, iconvc=-1,"]
                else:
                    controls += ["tolc=1.0e-100, yacc=1.0e-100,"]
            (standalone / "controls.nml").write_text("\n".join([*controls, "/", ""]))
            standalone_output = run([str(xnet_exe)], standalone, standalone / "xnet.log",
                                    expect_failure=True)
            if "[XNet] Evolution failed to converge" not in standalone_output:
                raise RuntimeError(f"standalone stopped on an earlier path; see {standalone / 'xnet.log'}")
            expected_files = {"ab_fail_001_001_001", "th_fail_001_001_001"}
            observed_files = {p.name for p in standalone.glob("*_fail_*")}
            if observed_files != expected_files:
                raise RuntimeError(f"standalone failure filenames changed in {standalone}: {observed_files}")
            diagnostic = "\n".join(p.read_text() for p in standalone.glob("net_diag*"))
            if any(line.startswith("End") for line in diagnostic.splitlines()):
                raise RuntimeError(f"standalone wrote successful final output in {standalone}")
            integrator_failed = f"{solver_name} TS Fail" in diagnostic
            if integrator_failed != (mode == "integrator"):
                raise RuntimeError(f"standalone reached the wrong numerical failure path in {standalone}")
            print(f"PASS {solver_name} {mode}: API reports zone/IDs/attempts; standalone terminates/files unchanged",
                  flush=True)


def states(output: str) -> dict[str, list[list[float | int]]]:
    result: dict[str, list[list[float | int]]] = {}
    extents: dict[str, tuple[int, int]] = {}
    current: list[list[float | int]] | None = None
    expected_species = expected_lanes = 0
    for line in output.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "STATE":
            if len(parts) != 4 or parts[1] in result:
                raise RuntimeError(f"invalid state header: {line}")
            expected_species, expected_lanes = map(int, parts[2:])
            extents[parts[1]] = (expected_species, expected_lanes)
            current = []
            result[parts[1]] = current
        elif parts[0] == "ZONE":
            if current is None or len(parts) != 11:
                raise RuntimeError(f"invalid zone record: {line}")
            zone = int(parts[1])
            if zone != len(current) + 1:
                raise RuntimeError(f"out-of-order zone: {line}")
            current.append([*map(float, parts[2:6]), *map(int, parts[6:])])
        elif parts[0] == "X":
            if current is None or len(parts) != expected_species + 2:
                raise RuntimeError(f"invalid composition record: {line}")
            zone = int(parts[1])
            if zone != len(current) or zone > expected_lanes:
                raise RuntimeError(f"out-of-order composition: {line}")
            current[-1].extend(map(float, parts[2:]))
    for label, rows in result.items():
        species, lanes = extents[label]
        if len(rows) != lanes or any(len(row) != species + 9 for row in rows):
            raise RuntimeError(f"incomplete state {label}")
        if not rows or any(not all(math.isfinite(v) for v in row) for row in rows):
            raise RuntimeError(f"missing or nonfinite state {label}")
    return result


def check_metadata(output: str, names: list[str]) -> None:
    metadata = [line.split()[1:] for line in output.splitlines() if line.startswith("META ")]
    if [row[0] for row in metadata] != names:
        raise RuntimeError("public metadata names/order differ from sunet")
    for row in metadata:
        if len(row) != 5 or not all(math.isfinite(float(value)) for value in row[1:]):
            raise RuntimeError(f"invalid public metadata: {row}")
        a, z = map(float, row[1:3])
        if not (a > 0 and 0 <= z <= a):
            raise RuntimeError(f"invalid public A/Z: {row}")


def compare(api: dict, reference: dict, label: str) -> None:
    if label not in api or label not in reference or len(api[label]) != len(reference[label]):
        raise RuntimeError(f"missing/mismatched {label} state")
    for lane, (observed, expected) in enumerate(zip(api[label], reference[label]), start=1):
        if len(observed) != len(expected):
            raise RuntimeError(f"{label} lane {lane}: state extent differs")
        for column, (actual, legacy) in enumerate(zip(observed, expected), start=1):
            # Both paths call the same serial archive with the same data and arithmetic.
            # Full-precision decimal output round-trips each binary64 value.
            if actual != legacy:
                raise RuntimeError(
                    f"{label} lane {lane} column {column}: API {actual!r} != legacy {legacy!r}"
                )


def check_nse(public_output: str, legacy_output: str, species: int, enabled: bool) -> None:
    public_rows = [line.split()[1:] for line in public_output.splitlines() if line.startswith("NSE ")]
    legacy_rows = [line.split()[1:] for line in legacy_output.splitlines() if line.startswith("NSE ")]
    expected = ["first", "second", "third", "first_copy", "repeat", "reinitialize"] if enabled else []
    if [row[0] for row in public_rows] != expected:
        raise RuntimeError("missing or out-of-order public NSE query results")
    if [row[0] for row in legacy_rows] != [label for label in expected if label not in ("first_copy", "reinitialize")]:
        raise RuntimeError("missing or out-of-order direct NSE results")
    public = {row[0]: list(map(float, row[1:])) for row in public_rows}
    legacy = {row[0]: list(map(float, row[1:])) for row in legacy_rows}
    for label, composition in public.items():
        if len(composition) != species or not all(math.isfinite(value) and value >= 0 for value in composition):
            raise RuntimeError(f"invalid public NSE composition: {label}")
        reference = legacy["first" if label in ("first_copy", "reinitialize") else label]
        if composition != reference:
            raise RuntimeError(f"{label}: public NSE species differ from direct A*ynse")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--api", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--failure", type=Path, required=True)
    parser.add_argument("--cleanup", type=Path, help="host-only simulated GPU cleanup failure test")
    parser.add_argument("--host-openmp", type=Path, help="application OpenMP caller; checks teams of two and four")
    parser.add_argument("--xnet", type=Path, required=True)
    parser.add_argument("--net-setup", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, default=Path("build/runs"))
    args = parser.parse_args()
    executables = [p.resolve(strict=True) for p in (args.api, args.reference, args.net_setup, args.failure, args.xnet)]
    api_exe, reference_exe, setup_exe, failure_exe, xnet_exe = executables
    root = Path(__file__).resolve().parents[2]
    table = root / "tools/starkiller-helmholtz/helm_table.dat"
    if not table.is_file():
        raise RuntimeError(f"missing production EOS table: {table}")
    args.work_dir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="library-", dir=args.work_dir.resolve()))
    print(f"Library consumer work: {work}", flush=True)
    networks = {}
    for network in ("alpha", "SN160"):
        data_name = f"Data_{network}"
        source = root / "test" / data_name
        destination = work / data_name
        shutil.copytree(source, destination, symlinks=False)
        run([str(setup_exe)], destination, work / f"net_setup_{network}.log",
            stdin=f"Public {network} embedding-library tests\n")
        for required in ("sunet", "netwinv", "nets3", "nets4", "match_data"):
            if not (destination / required).is_file():
                raise RuntimeError(f"net_setup did not produce {destination / required}")
        networks[network] = destination
    if args.host_openmp:
        host_exe = args.host_openmp.resolve(strict=True)
        for threads in (2, 4):
            case = work / f"host-openmp-{threads}"
            case.mkdir()
            (case / "Data_SN160").symlink_to(networks["SN160"], target_is_directory=True)
            (case / table.name).symlink_to(table)
            environment = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE")
            output = run([str(host_exe), "Data_SN160"], case, case / "host.log", environment=environment)
            if f"HOST_OPENMP_CHECKS_PASSED {threads}" not in output:
                raise RuntimeError(f"application OpenMP checks did not finish; see {case / 'host.log'}")
            print(f"PASS serialized API calls preserve application OpenMP teams of {threads}", flush=True)
    if args.cleanup:
        case = work / "cleanup"
        case.mkdir()
        (case / "Data_alpha").symlink_to(networks["alpha"], target_is_directory=True)
        (case / table.name).symlink_to(table)
        output = run([str(args.cleanup.resolve(strict=True))], case, case / "cleanup.log")
        if "GPU_CLEANUP_RETRY_CHECKS_PASSED" not in output:
            raise RuntimeError(f"cleanup retry checks did not finish; see {case / 'cleanup.log'}")
        print("PASS production API cleanup retries with simulated GPU failures and real CPU workspaces", flush=True)
    for network, solver, heat in (
        ("alpha", 1, 0), ("alpha", 1, 1), ("alpha", 3, 0),
        ("SN160", 1, 1), ("SN160", 3, 1),
    ):
        label = f"{network}-{'be' if solver == 1 else 'bdf'}-heat{heat}"
        case = work / label
        case.mkdir()
        data = networks[network]
        (case / data.name).symlink_to(data, target_is_directory=True)
        (case / table.name).symlink_to(table)
        command_args = [data.name, str(solver), str(heat)]
        public_output = run([str(api_exe), *command_args], case, case / "api.log")
        if "API_CHECKS_PASSED" not in public_output:
            raise RuntimeError(f"public caller did not complete checks; see {case / 'api.log'}")
        legacy_output = run([str(reference_exe), *command_args], case, case / "legacy.log")
        check_metadata(public_output, (data / "sunet").read_text().split())
        public_metadata = [line for line in public_output.splitlines() if line.startswith("META ")]
        legacy_metadata = [line for line in legacy_output.splitlines() if line.startswith("META ")]
        if public_metadata != legacy_metadata:
            raise RuntimeError(f"public A/Z or energy metadata differ from legacy nuclear data: {label}")
        public_states, legacy_states = states(public_output), states(legacy_output)
        timings = [line.split() for line in public_output.splitlines() if line.startswith("TIMING ")]
        if len(timings) != 6 or any(
            len(row) != 15 or any(not math.isfinite(float(v)) or float(v) < 0 for v in row[2:])
            for row in timings
        ):
            raise RuntimeError(f"invalid per-call timings; see {case / 'api.log'}")
        if set(public_states) != {"first", "repeat", "short", "inactive", "no_aux", "reinitialize"}:
            raise RuntimeError(f"missing public burn calls; see {case / 'api.log'}")
        public_steps = [line.split()[1:] for line in public_output.splitlines() if line.startswith("STEPS ")]
        legacy_steps = [line.split()[1:] for line in legacy_output.splitlines() if line.startswith("STEPS ")]
        step_labels = ["first", "repeat", "short", "inactive", "no_aux"]
        if ([row[0] for row in legacy_steps] != step_labels or
                any(len(row) != 2 for row in public_steps + legacy_steps)):
            raise RuntimeError(f"missing/malformed accepted step counts: {label}")
        if public_steps != legacy_steps:
            raise RuntimeError(f"public accepted step counts differ from direct full_net: {label}")
        for state in ("first", "repeat", "short", "inactive", "no_aux"):
            compare(public_states, legacy_states, state)
        compare(public_states, {"reinitialize": public_states["first"]}, "reinitialize")
        check_nse(public_output, legacy_output, len(public_metadata), network == "SN160")
        first = public_states["first"][0]
        repeated = public_states["repeat"][0]
        if first[9:] == repeated[9:]:
            raise RuntimeError(f"{label}: successive burns did not evolve composition")
        if heat and not first[0] > 1.7e9:
            raise RuntimeError(f"{label}: self-heating did not increase temperature")
        if network == "SN160" and not first[3] > 0:
            raise RuntimeError(f"{label}: weak-reaction neutrino loss not exercised")
        nse_result = "; NSE/copy/reinitialize pass" if network == "SN160" else ""
        print(f"PASS {label}: five burn calls equal direct full_net; lifecycle/validation/metadata pass{nse_result}",
              flush=True)
    check_zero_electrons(xnet_exe, networks["SN160"], table, work)
    check_zero_electrons(xnet_exe, networks["alpha"], table, work)
    check_fatal_burns(failure_exe, xnet_exe, networks["alpha"], table, work)
    check_convergence_controls(api_exe, xnet_exe, networks["alpha"], table, work)
    print("Real serial CPU library consumer checks passed", flush=True)


if __name__ == "__main__":
    main()
