#!/usr/bin/env python3
"""Qualify serial, two-rank MPI, and two-thread OpenMP zone semantics."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import struct
import subprocess
import sys
from typing import Mapping, Sequence


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPOSITORY_ROOT / "test" / "regression"))

from xnet_regression import (  # noqa: E402
    ALPHA_SPECIES,
    FinalState,
    ParsingFailure,
    parse_diagnostic,
)


EXPECTED_ZONES = tuple(range(1, 11))
FIXTURE_DIRECTORY = Path(__file__).with_name("parallel_zones")
NETWORK_INPUTS = ("sunet", "netsu", "netweak", "netwinv")
PROCESS_OUTPUT_FILES = (
    "xnet.command.json",
    "xnet.stdout.txt",
    "xnet.stderr.txt",
    "xnet.status.txt",
)
FORTRAN_OMITTED_EXPONENT = re.compile(
    r"^([+-]?(?:\d+(?:\.\d*)?|\.\d+))([+-]\d{3,})$"
)


class QualificationFailure(RuntimeError):
    """The qualification setup, execution, inventory, or comparison failed."""


@dataclass(frozen=True)
class ProcessResult:
    command: tuple[str, ...]
    work_directory: Path
    return_code: int
    stdout: str
    stderr: str


@dataclass(frozen=True)
class AsciiEndpoint:
    zone: int
    energy_generation_rate: float
    neutrino_loss_rate: float
    timestep: float


@dataclass(frozen=True)
class ConfigurationResult:
    states: tuple[FinalState, ...]
    ascii_endpoints: tuple[AsciiEndpoint, ...]


def _resolve_executable(path: Path, label: str) -> Path:
    executable = path.expanduser().resolve()
    if not executable.is_file() or not os.access(executable, os.X_OK):
        raise QualificationFailure(f"{label} is not an executable file: {executable}")
    return executable


def _validate_fixture() -> None:
    required = [FIXTURE_DIRECTORY / "controls.nml"]
    for zone in EXPECTED_ZONES:
        required.extend(
            (
                FIXTURE_DIRECTORY / f"abundance_{zone:02d}",
                FIXTURE_DIRECTORY / f"thermo_{zone:02d}",
            )
        )
    missing = [path for path in required if not path.is_file()]
    if missing:
        raise QualificationFailure(
            "qualification fixture is incomplete: " + ", ".join(map(str, missing))
        )

    for prefix in ("abundance", "thermo"):
        payloads = {
            (FIXTURE_DIRECTORY / f"{prefix}_{zone:02d}").read_bytes()
            for zone in EXPECTED_ZONES
        }
        if len(payloads) != len(EXPECTED_ZONES):
            raise QualificationFailure(
                f"qualification {prefix} inputs are not all distinguishable"
            )


def prepare_work_directory(work_directory: Path) -> Path:
    """Stage one isolated, writable execution directory."""

    _validate_fixture()
    work_directory = work_directory.resolve()
    if work_directory.exists():
        if not work_directory.is_dir() or any(work_directory.iterdir()):
            raise QualificationFailure(
                f"work directory must be absent or empty: {work_directory}"
            )
    else:
        work_directory.mkdir(parents=True)

    shutil.copy2(FIXTURE_DIRECTORY / "controls.nml", work_directory / "controls.nml")
    data_directory = work_directory / "Data_alpha"
    data_directory.mkdir()
    source_data = REPOSITORY_ROOT / "test" / "Data_alpha"
    for filename in NETWORK_INPUTS:
        source = source_data / filename
        if not source.is_file():
            raise QualificationFailure(f"required network input is missing: {source}")
        (data_directory / filename).symlink_to(source.resolve())

    helm_table = REPOSITORY_ROOT / "tools" / "starkiller-helmholtz" / "helm_table.dat"
    if not helm_table.is_file():
        raise QualificationFailure(f"required Helmholtz table is missing: {helm_table}")
    (work_directory / helm_table.name).symlink_to(helm_table.resolve())

    input_directory = work_directory / "inputs"
    input_directory.mkdir()
    for zone in EXPECTED_ZONES:
        for prefix in ("abundance", "thermo"):
            source = FIXTURE_DIRECTORY / f"{prefix}_{zone:02d}"
            (input_directory / source.name).symlink_to(source.resolve())
    return work_directory


def _write_process_outputs(
    work_directory: Path,
    command: Sequence[str],
    stdout: str,
    stderr: str,
    status: str,
) -> None:
    (work_directory / PROCESS_OUTPUT_FILES[0]).write_text(
        json.dumps(list(command), indent=2) + "\n", encoding="utf-8"
    )
    (work_directory / PROCESS_OUTPUT_FILES[1]).write_text(stdout, encoding="utf-8")
    (work_directory / PROCESS_OUTPUT_FILES[2]).write_text(stderr, encoding="utf-8")
    (work_directory / PROCESS_OUTPUT_FILES[3]).write_text(status + "\n", encoding="utf-8")


def run_process(
    command: Sequence[Path | str],
    work_directory: Path,
    *,
    timeout_seconds: float,
    environment: Mapping[str, str] | None = None,
    expect_success: bool = True,
) -> ProcessResult:
    """Run a process group with a specified timeout and preserve its output files."""

    if timeout_seconds <= 0.0 or not math.isfinite(timeout_seconds):
        raise QualificationFailure("timeout must be a positive finite value")
    normalized_command = tuple(str(item) for item in command)
    try:
        process = subprocess.Popen(
            normalized_command,
            cwd=work_directory,
            env=None if environment is None else dict(environment),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            start_new_session=True,
        )
    except OSError as error:
        _write_process_outputs(
            work_directory, normalized_command, "", str(error), "launch-error"
        )
        raise QualificationFailure(
            f"could not launch {' '.join(normalized_command)}: {error}; "
            f"output files: {work_directory}"
        ) from error

    try:
        stdout, stderr = process.communicate(timeout=timeout_seconds)
    except subprocess.TimeoutExpired as error:
        os.killpg(process.pid, signal.SIGTERM)
        try:
            stdout, stderr = process.communicate(timeout=2.0)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            stdout, stderr = process.communicate()
        _write_process_outputs(
            work_directory, normalized_command, stdout, stderr, "timeout"
        )
        raise QualificationFailure(
            f"process timed out after {timeout_seconds:g} seconds; "
            f"output files: {work_directory}"
        ) from error

    _write_process_outputs(
        work_directory,
        normalized_command,
        stdout,
        stderr,
        f"return_code={process.returncode}",
    )
    if expect_success and process.returncode != 0:
        raise QualificationFailure(
            f"process returned {process.returncode}; output files: {work_directory}"
        )
    if not expect_success and process.returncode == 0:
        raise QualificationFailure(
            f"failure probe returned zero; output files: {work_directory}"
        )
    return ProcessResult(
        normalized_command, work_directory, process.returncode, stdout, stderr
    )


def validate_output_inventory(work_directory: Path) -> tuple[Path, ...]:
    """Require exactly ten ASCII/binary zone outputs and nonempty diagnostics."""

    expected_ev = {f"ev_parallel_zones_{zone:02d}" for zone in EXPECTED_ZONES}
    expected_ts = {f"ts_parallel_zones_{zone:02d}" for zone in EXPECTED_ZONES}
    actual_ev = {path.name for path in work_directory.glob("ev_parallel_zones_*")}
    actual_ts = {path.name for path in work_directory.glob("ts_parallel_zones_*")}
    if actual_ev != expected_ev:
        raise QualificationFailure(
            f"ASCII output inventory mismatch: {sorted(actual_ev)} != {sorted(expected_ev)}"
        )
    if actual_ts != expected_ts:
        raise QualificationFailure(
            f"binary output inventory mismatch: {sorted(actual_ts)} != {sorted(expected_ts)}"
        )
    for filename in (*actual_ev, *actual_ts):
        if (work_directory / filename).stat().st_size == 0:
            raise QualificationFailure(f"output is empty: {filename}")

    diagnostics = tuple(sorted(work_directory.glob("net_diag*")))
    if not diagnostics or any(path.stat().st_size == 0 for path in diagnostics):
        raise QualificationFailure(
            f"expected nonempty diagnostics, found {[path.name for path in diagnostics]}"
        )
    return diagnostics


def validate_initial_flux(work_directory: Path) -> None:
    """Require zero timestep-zero flux in each zone's native binary history.

    This check supports native-endian four-byte record markers and integers,
    and eight-byte reals, as used by the GNU qualification configurations.
    """

    for zone in EXPECTED_ZONES:
        path = work_directory / f"ts_parallel_zones_{zone:02d}"
        file_size = path.stat().st_size
        records: list[bytes] = []
        with path.open("rb") as stream:
            for _ in range(7):  # Six headers followed by the initial state.
                marker = stream.read(4)
                if len(marker) != 4:
                    raise QualificationFailure(f"missing initial binary record in {path}")
                length = struct.unpack("=i", marker)[0]
                if length < 0 or length > file_size:
                    raise QualificationFailure(f"unsupported binary record length in {path}")
                payload = stream.read(length)
                if len(payload) != length or stream.read(4) != marker:
                    raise QualificationFailure(f"malformed binary record in {path}")
                records.append(payload)
        if tuple(map(len, records[:4])) != (320, 76, 160, 160):
            raise QualificationFailure(f"unsupported binary history headers in {path}")
        if len(records[4]) < 4 or len(records[5]) < 4:
            raise QualificationFailure(f"missing binary species/flux dimensions in {path}")
        species = struct.unpack_from("=i", records[4])[0]
        fluxes = struct.unpack_from("=i", records[5])[0]
        if (
            species != len(ALPHA_SPECIES)
            or fluxes <= 0
            or len(records[4]) != 4 + 16 * species
            or len(records[5]) != 4 + 8 * fluxes
            or len(records[6]) != 4 + 8 * (6 + species + fluxes)
        ):
            raise QualificationFailure(f"unsupported binary history layout in {path}")
        if struct.unpack_from("=i", records[6])[0] != 0:
            raise QualificationFailure(f"first binary history step is not zero in {path}")
        initial_flux = struct.unpack_from(
            f"={fluxes}d", records[6], 4 + 8 * (6 + species)
        )
        if any(value != 0.0 for value in initial_flux):
            raise QualificationFailure(f"nonzero initial reaction flux for zone {zone}: {path}")


def _diagnostic_topology(
    paths: Sequence[Path],
) -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
    mpi_records: set[tuple[int, int]] = set()
    openmp_records: set[tuple[int, int]] = set()
    for path in paths:
        try:
            lines = path.read_text(encoding="utf-8").splitlines()
        except (OSError, UnicodeError) as error:
            raise QualificationFailure(f"could not read diagnostic topology {path}: {error}") from error
        for line in lines:
            fields = line.split()
            try:
                if fields and fields[0] == "MyId":
                    if len(fields) != 3:
                        raise ValueError
                    mpi_records.add((int(fields[1]), int(fields[2])))
                elif fields and fields[0] == "Thread":
                    if len(fields) != 4 or fields[2] != "of":
                        raise ValueError
                    openmp_records.add((int(fields[1]), int(fields[3])))
            except ValueError as error:
                raise QualificationFailure(
                    f"malformed worker-topology record in {path}: {line}"
                ) from error
    return mpi_records, openmp_records


def validate_mpi_topology(paths: Sequence[Path], expected_ranks: int) -> None:
    """Require every rank in the requested MPI launch without asserting zone assignment."""

    mpi_records, _ = _diagnostic_topology(paths)
    expected = {(rank, expected_ranks) for rank in range(expected_ranks)}
    if mpi_records != expected:
        raise QualificationFailure(
            f"MPI topology mismatch: reported={sorted(mpi_records)}, expected={sorted(expected)}"
        )


def validate_openmp_topology(paths: Sequence[Path], expected_threads: int) -> None:
    """Require the requested OpenMP team without asserting diagnostic assignment."""

    mpi_records, openmp_records = _diagnostic_topology(paths)
    expected = {(thread, expected_threads) for thread in range(1, expected_threads + 1)}
    if mpi_records != {(0, 1)} or openmp_records != expected:
        raise QualificationFailure(
            "OpenMP topology mismatch: "
            f"processes={sorted(mpi_records)}, threads={sorted(openmp_records)}, "
            f"expected_processes=[(0, 1)], expected_threads={sorted(expected)}"
        )


def _discover_diagnostic_groups(text: str, path: Path) -> tuple[tuple[int, ...], ...]:
    groups: list[tuple[int, ...]] = []
    current: list[int] = []
    for line in text.splitlines():
        if line.startswith("End"):
            fields = line.split()
            if len(fields) < 2 or not fields[1].isdigit():
                raise QualificationFailure(f"malformed End record in {path}: {line}")
            current.append(int(fields[1]))
        elif line.startswith("Counters:"):
            if not current:
                raise QualificationFailure(f"Counters record without final states in {path}")
            groups.append(tuple(current))
            current = []
    if current or not groups:
        raise QualificationFailure(f"incomplete or empty diagnostic grouping in {path}")
    return tuple(groups)


def normalize_worker_states(
    worker_states: Sequence[Sequence[FinalState]],
    expected_zones: Sequence[int] = EXPECTED_ZONES,
) -> tuple[FinalState, ...]:
    """Merge rank/thread results by global zone without assuming worker assignment."""

    expected_zones = tuple(expected_zones)
    by_zone: dict[int, FinalState] = {}
    duplicates: set[int] = set()
    for states in worker_states:
        for state in states:
            if state.zone in by_zone:
                duplicates.add(state.zone)
            else:
                by_zone[state.zone] = state
    if duplicates:
        raise QualificationFailure(f"duplicate final zones: {sorted(duplicates)}")
    actual = set(by_zone)
    expected = set(expected_zones)
    if actual != expected:
        raise QualificationFailure(
            f"final-zone inventory mismatch; missing={sorted(expected - actual)}, "
            f"unexpected={sorted(actual - expected)}"
        )
    return tuple(by_zone[zone] for zone in expected_zones)


def parse_worker_diagnostics(paths: Sequence[Path]) -> tuple[FinalState, ...]:
    worker_states: list[tuple[FinalState, ...]] = []
    for path in paths:
        try:
            text = path.read_text(encoding="utf-8")
            groups = _discover_diagnostic_groups(text, path)
            zones = tuple(zone for group in groups for zone in group)
            worker_states.append(parse_diagnostic(text, zones, ALPHA_SPECIES, groups))
        except (OSError, UnicodeError, ParsingFailure) as error:
            raise QualificationFailure(f"could not parse worker diagnostic {path}: {error}") from error
    return normalize_worker_states(worker_states)


def _endpoint_signature(state: FinalState) -> tuple[object, ...]:
    return (
        state.target_time,
        state.time,
        state.temperature_gk,
        state.density,
        state.electron_fraction,
        tuple(state.mass_fractions.items()),
    )


def compare_endpoint_states(
    actual: Sequence[FinalState], reference: Sequence[FinalState], label: str
) -> None:
    """Apply the batch regression's exact printed-endpoint equivalence policy."""

    actual_by_zone = {state.zone: state for state in actual}
    reference_by_zone = {state.zone: state for state in reference}
    if set(actual_by_zone) != set(reference_by_zone):
        raise QualificationFailure(f"{label} endpoint zone inventory differs from serial")
    differences = [
        zone
        for zone in reference_by_zone
        if _endpoint_signature(actual_by_zone[zone])
        != _endpoint_signature(reference_by_zone[zone])
    ]
    if differences:
        raise QualificationFailure(
            f"{label} endpoint values differ from serial in zones {differences}"
        )


def compare_ascii_endpoints(
    actual: Sequence[AsciiEndpoint],
    reference: Sequence[AsciiEndpoint],
    label: str,
) -> None:
    """Require exact per-zone energy, neutrino-loss, and timestep output."""

    actual_by_zone = {endpoint.zone: endpoint for endpoint in actual}
    reference_by_zone = {endpoint.zone: endpoint for endpoint in reference}
    if set(actual_by_zone) != set(reference_by_zone):
        raise QualificationFailure(f"{label} ASCII endpoint zone inventory differs")
    differences = [
        zone
        for zone in reference_by_zone
        if actual_by_zone[zone] != reference_by_zone[zone]
    ]
    if differences:
        raise QualificationFailure(
            f"{label} ASCII endpoint values differ from serial in zones {differences}"
        )


def compare_configuration_results(
    actual: ConfigurationResult, reference: ConfigurationResult, label: str
) -> None:
    compare_endpoint_states(actual.states, reference.states, label)
    compare_ascii_endpoints(actual.ascii_endpoints, reference.ascii_endpoints, label)


def _close(actual: float, expected: float, relative: float) -> bool:
    return math.isclose(actual, expected, rel_tol=relative, abs_tol=5.0e-99)


def _parse_fortran_float(token: str) -> float:
    """Parse Fortran real output, including a three-digit exponent without E."""

    normalized = token.replace("D", "E").replace("d", "e")
    if "e" not in normalized.lower():
        match = FORTRAN_OMITTED_EXPONENT.fullmatch(normalized)
        if match:
            normalized = f"{match.group(1)}E{match.group(2)}"
    return float(normalized)


def validate_ascii_association(
    work_directory: Path,
    states: Sequence[FinalState],
    *,
    filename_root: str = "ev_parallel_zones_",
    output_species: Sequence[str] = ALPHA_SPECIES,
    zone_width: int = 2,
) -> tuple[AsciiEndpoint, ...]:
    """Match each filename's final ASCII row to that global zone's diagnostic state."""

    endpoints: list[AsciiEndpoint] = []
    for state in states:
        path = work_directory / f"{filename_root}{state.zone:0{zone_width}d}"
        lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
        if len(lines) < 2:
            raise QualificationFailure(f"ASCII history has no final row: {path}")
        fields = lines[-1].split()
        expected_fields = 7 + len(output_species) + 2
        if len(fields) != expected_fields:
            raise QualificationFailure(f"malformed final ASCII row in {path}: {lines[-1]}")
        try:
            step = int(fields[0])
            time = _parse_fortran_float(fields[1])
            temperature = _parse_fortran_float(fields[2])
            density = _parse_fortran_float(fields[3])
            energy_generation_rate = _parse_fortran_float(fields[4])
            neutrino_loss_rate = _parse_fortran_float(fields[5])
            timestep = _parse_fortran_float(fields[6])
            mass_fractions = tuple(
                _parse_fortran_float(token)
                for token in fields[7 : 7 + len(output_species)]
            )
        except ValueError as error:
            raise QualificationFailure(f"non-numeric final ASCII row in {path}") from error
        if not all(
            math.isfinite(value)
            for value in (
                time,
                temperature,
                density,
                energy_generation_rate,
                neutrino_loss_rate,
                timestep,
                *mass_fractions,
            )
        ):
            raise QualificationFailure(f"non-finite final ASCII row in {path}")
        # The diagnostic End step is the batch-level maximum, while the ASCII
        # history step is the per-zone time-step counter.
        if step != state.counters.ts or not _close(time, state.time, 5.1e-8):
            raise QualificationFailure(f"time/step association mismatch for zone {state.zone}")
        if not _close(temperature, state.temperature_gk, 5.1e-4) or not _close(
            density, state.density, 5.1e-4
        ):
            raise QualificationFailure(f"thermodynamic association mismatch for zone {state.zone}")
        for species, actual in zip(output_species, mass_fractions, strict=True):
            if species not in state.mass_fractions:
                raise QualificationFailure(
                    f"unknown ASCII species {species} for zone {state.zone}"
                )
            expected = state.mass_fractions[species]
            if not _close(actual, expected, 5.1e-3):
                raise QualificationFailure(
                    f"composition association mismatch for zone {state.zone} species {species}"
                )
        endpoints.append(
            AsciiEndpoint(
                state.zone,
                energy_generation_rate,
                neutrino_loss_rate,
                timestep,
            )
        )
    return tuple(endpoints)


def run_configuration(
    label: str,
    command: Sequence[Path | str],
    work_directory: Path,
    timeout_seconds: float,
    environment: Mapping[str, str] | None = None,
    *,
    expected_mpi_ranks: int | None = None,
    expected_openmp_threads: int | None = None,
) -> ConfigurationResult:
    prepare_work_directory(work_directory)
    run_process(
        command,
        work_directory,
        timeout_seconds=timeout_seconds,
        environment=environment,
    )
    diagnostics = validate_output_inventory(work_directory)
    validate_initial_flux(work_directory)
    if expected_mpi_ranks is not None:
        validate_mpi_topology(diagnostics, expected_mpi_ranks)
    if expected_openmp_threads is not None:
        validate_openmp_topology(diagnostics, expected_openmp_threads)
    states = parse_worker_diagnostics(diagnostics)
    ascii_endpoints = validate_ascii_association(work_directory, states)
    if len({_endpoint_signature(state) for state in states}) != len(EXPECTED_ZONES):
        raise QualificationFailure(f"{label} did not retain distinguishable per-zone results")
    return ConfigurationResult(states, ascii_endpoints)


def run_qualification(arguments: argparse.Namespace) -> Path:
    serial = _resolve_executable(arguments.serial_executable, "serial executable")
    mpi = _resolve_executable(arguments.mpi_executable, "MPI executable")
    openmp = None
    if arguments.openmp_executable is not None:
        openmp = _resolve_executable(arguments.openmp_executable, "OpenMP executable")
    mpi_launcher = _resolve_executable(arguments.mpi_launcher, "MPI launcher")

    work_root = arguments.work_root.expanduser().resolve()
    if work_root.exists():
        if not work_root.is_dir() or any(work_root.iterdir()):
            raise QualificationFailure(f"work root must be absent or empty: {work_root}")
    else:
        work_root.mkdir(parents=True)

    serial_result = run_configuration(
        "serial", (serial,), work_root / "serial", arguments.timeout
    )
    mpi_command = (
        mpi_launcher,
        *arguments.mpi_launcher_argument,
        "-n",
        "2",
        mpi,
    )
    mpi_result = run_configuration(
        "MPI",
        mpi_command,
        work_root / "mpi",
        arguments.timeout,
        expected_mpi_ranks=2,
    )
    compare_configuration_results(mpi_result, serial_result, "MPI")

    if openmp is None:
        return work_root

    missing_abundance_directory = prepare_work_directory(
        work_root / "mpi-nonroot-missing-abundance"
    )
    # With three rank-strided batches, two ranks assign zones 5-8 to rank 1.
    (missing_abundance_directory / "inputs" / "abundance_05").unlink()
    run_process(
        mpi_command,
        missing_abundance_directory,
        timeout_seconds=arguments.timeout,
        expect_success=False,
    )

    openmp_environment = os.environ.copy()
    openmp_environment.update({"OMP_NUM_THREADS": "2", "OMP_DYNAMIC": "FALSE"})
    openmp_results: list[ConfigurationResult] = []
    for repetition in range(1, 4):
        result = run_configuration(
            f"OpenMP repetition {repetition}",
            (openmp,),
            work_root / f"openmp-{repetition}",
            arguments.timeout,
            openmp_environment,
            expected_openmp_threads=2,
        )
        compare_configuration_results(
            result, serial_result, f"OpenMP repetition {repetition}"
        )
        openmp_results.append(result)
    for repetition, result in enumerate(openmp_results[1:], start=2):
        compare_configuration_results(
            result,
            openmp_results[0],
            f"OpenMP repetition {repetition} repeatability",
        )

    summary = work_root / "qualification_summary.json"
    summary.write_text(
        json.dumps(
            {
                "fixture": "ten distinguishable zones, nzbatchmx=4",
                "comparison": "exact normalized diagnostic and ASCII endpoints by global zone",
                "serial": {"runs": 1, "workers": 1},
                "mpi": {
                    "runs": 1,
                    "ranks": 2,
                    "nonroot_missing_abundance_probe": "nonzero",
                },
                "openmp": {"runs": 3, "threads": 2, "OMP_DYNAMIC": "FALSE"},
                "inactive_final_batch_lanes": 2,
                "status": "passed",
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    return summary


def parse_arguments(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--serial-executable", type=Path, required=True)
    parser.add_argument("--mpi-executable", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--openmp-executable", type=Path)
    mode.add_argument(
        "--mpi-only", action="store_true", help="run only the serial and two-rank MPI comparison"
    )
    parser.add_argument(
        "--mpi-launcher", type=Path, default=Path(shutil.which("mpiexec") or "mpiexec")
    )
    parser.add_argument(
        "--mpi-launcher-argument",
        action="append",
        default=[],
        help="repeatable launcher option placed before -n (for example --oversubscribe)",
    )
    parser.add_argument("--work-root", type=Path, required=True)
    parser.add_argument("--timeout", type=float, default=60.0)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    arguments = parse_arguments(argv)
    try:
        result_path = run_qualification(arguments)
    except (QualificationFailure, OSError) as error:
        print(f"parallel-zone qualification failed: {error}", file=sys.stderr)
        return 1
    if arguments.mpi_only:
        print(
            f"Two MPI ranks matched serial output inventory and printed endpoints in all "
            f"{len(EXPECTED_ZONES)} zones; outputs: {result_path}"
        )
    else:
        print(f"parallel-zone qualification passed; summary: {result_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
