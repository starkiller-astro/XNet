#!/usr/bin/env python3
"""Run the MPI library consumer on several rank counts and compare rank results.

Each case gives rank 0 and the other ranks separate working directories. The
network inputs and helm_table.dat are placed only where a case says they are
visible, so a nonzero rank that opened a network file would fail.
"""

from __future__ import annotations

import argparse
import math
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NETWORK = ROOT / "test/Data_SN160"
TABLE = ROOT / "tools/starkiller-helmholtz/helm_table.dat"
ASCII_FILES = ("sunet", "netwinv", "netsu", "netweak")
PREPROCESSED_FILES = ("nets3", "nets4", "match_data", "net_desc")
XNET_INVALID = 1
MISSING_MESSAGE = f"INIT {XNET_INVALID} Missing network file: sunet"
DEVICE_MESSAGE = f"FAULT_INIT {XNET_INVALID} Supplied GPU device does not match the current application device"
TIMEOUT = 120


def visible_inputs(directory: Path, preprocessed: Path | None = None) -> Path:
    """Create directory/network with ASCII (or preprocessed) inputs and the EOS table."""
    network = directory / "network"
    network.mkdir(parents=True)
    source = preprocessed if preprocessed else NETWORK
    names = ASCII_FILES + (PREPROCESSED_FILES if preprocessed else ())
    for name in names:
        shutil.copyfile(source / name, network / name)
    (directory / TABLE.name).symlink_to(TABLE)
    return network


def launch(args: argparse.Namespace, executable: Path, ranks: int, root_dir: Path, other_dir: Path,
           iprocess: int, expected: int, prefix: Path,
           fault_rank: int = -1) -> list[dict[str, str | list[str]]]:
    """Run one case and return each rank's records."""
    command = [*shlex.split(args.mpiexec), "-n", str(ranks), *shlex.split(args.mpiexec_flags),
               str(executable), str(root_dir), str(other_dir), "network", str(iprocess),
               str(expected), str(prefix), str(fault_rank)]
    log = prefix.with_suffix(".launcher.log")
    try:
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                timeout=TIMEOUT, check=False)
    except subprocess.TimeoutExpired as error:
        output = error.stdout if isinstance(error.stdout, str) else ""
        log.write_text(f"{shlex.join(command)}\n{output}\nTIMEOUT {TIMEOUT} s\n")
        raise RuntimeError(f"{prefix.name}: no completion within {TIMEOUT} s; see {log}") from None
    log.write_text(f"{shlex.join(command)}\n{result.stdout}\nPROCESS_EXIT_STATUS {result.returncode}\n")
    if result.returncode:
        raise RuntimeError(f"{prefix.name}: launcher exited {result.returncode}; see {log}")
    records = []
    for rank in range(ranks):
        path = prefix.parent / f"{prefix.name}.{rank}"
        lines = path.read_text().splitlines()
        if "RESULT PASS" not in lines:
            raise RuntimeError(f"{prefix.name}: rank {rank} did not pass; see {path}")
        record: dict[str, str | list[str]] = {"path": str(path)}
        record["init"] = next(line for line in lines if line.startswith("INIT "))
        record["fault"] = next((line for line in lines if line.startswith("FAULT_INIT ")), "")
        # Burn and NSE records hold the scientific results to compare.
        record["results"] = [line for line in lines if line.split(" ", 1)[0] in
                             ("BURN", "ZONE", "X", "NSE", "NSE_X", "FINALIZE")]
        records.append(record)
    return records


# GPU results are not bitwise reproducible: atomic updates and reductions change the
# summation order. GPU comparisons use the GPU consumer's limits (README, "GPU consumer").
GPU_RTOL = {"temperature": 1e-7, "ye": 1e-7, "loss": 1e-6, "x": 1e-7}
GPU_XABS = 1e-12
largest: dict[str, float] = {}


def close(name: str, actual: float, expected: float, absolute: float = 0.0) -> bool:
    difference = abs(actual - expected)
    scale = max(abs(actual), abs(expected))
    # Report relative differences only where the absolute floor does not decide the check.
    if difference and scale > absolute:
        largest[name] = max(largest.get(name, 0.0), difference / scale)
    return math.isfinite(actual) and math.isfinite(expected) and \
        difference <= absolute + GPU_RTOL[name] * scale


def gpu_line_matches(line: str, expected: str) -> bool:
    """Compare one GPU result record with the GPU consumer's limits."""
    kind, *fields = line.split()
    expected_kind, *expected_fields = expected.split()
    if kind != expected_kind or len(fields) != len(expected_fields):
        return False
    if kind == "ZONE":
        # zone, temperature, Ye, restart timestep, neutrino loss, then five counters.
        values = [float(value) for value in fields[1:5]]
        reference = [float(value) for value in expected_fields[1:5]]
        return (fields[0] == expected_fields[0]
                and close("temperature", values[0], reference[0])
                and close("ye", values[1], reference[1])
                and math.isfinite(values[2]) and values[2] >= 0.0
                and close("loss", values[3], reference[3]))
    if kind in ("X", "NSE_X"):
        offset = 1 if kind == "X" else 0
        if fields[:offset] != expected_fields[:offset]:
            return False
        return all(close("x", float(value), float(reference), GPU_XABS)
                   for value, reference in zip(fields[offset:], expected_fields[offset:]))
    # Status records (BURN, NSE, FINALIZE) stay exact.
    return line == expected


def same_results(label: str, records: list[dict], reference: list[str], gpu: bool = False) -> None:
    for rank, record in enumerate(records):
        results = record["results"]
        if gpu:
            matches = len(results) == len(reference) and all(
                gpu_line_matches(line, expected) for line, expected in zip(results, reference))
        else:
            matches = results == reference
        if not matches:
            raise RuntimeError(f"{label}: rank {rank} results differ from the reference; see {record['path']}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True,
                        help="mpi_consumer linked to the library under test")
    parser.add_argument("--reference-executable", type=Path,
                        help="mpi_consumer linked to an MPI_MODE=OFF library, run on one rank")
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--ranks", default="1 2 4")
    parser.add_argument("--mpiexec", default="mpirun")
    parser.add_argument("--mpiexec-flags", default="")
    parser.add_argument("--gpu", action="store_true",
                        help="GPU library: also fail GPU setup on the last rank")
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    rank_counts = [int(value) for value in args.ranks.split()]
    args.work_dir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="mpi-", dir=args.work_dir.resolve()))
    print(f"MPI library work: {work}", flush=True)

    # Preprocess once on one rank; later cases copy these files.
    prepared = work / "prepared"
    empty = work / "empty"
    empty.mkdir()
    visible_inputs(prepared)
    first = launch(args, executable, 1, prepared, empty, 1, 0, work / "prepare")
    network = prepared / "network"
    for name in PREPROCESSED_FILES:
        if not (network / name).is_file():
            raise RuntimeError(f"preprocessing did not write {network / name}")
    reference = first[0]["results"]
    if args.reference_executable:
        reference_dir = work / "reference"
        visible_inputs(reference_dir, network)
        reference_records = launch(args, args.reference_executable.resolve(strict=True), 1,
                                   reference_dir, empty, 0, 0, work / "reference-off")
        reference = reference_records[0]["results"]
        same_results("one-rank preprocessing", first, reference, args.gpu)
        print("PASS one-rank results match the MPI_MODE=OFF library"
              + (" within the GPU limits" if args.gpu else ""), flush=True)
    # The reference must hold a successful burn of both zones, NSE query and finalization.
    kinds = [line.split()[0] for line in reference]
    statuses = [line.split() for line in reference if line.split()[0] in ("BURN", "NSE", "FINALIZE")]
    if statuses != [["BURN", "0"], ["NSE", "0"], ["FINALIZE", "0"]] or \
            kinds.count("ZONE") != 2 or kinds.count("X") != 2 or kinds.count("NSE_X") != 1:
        raise RuntimeError(f"reference results are incomplete or failed: {reference[:1]} ...")

    for ranks in rank_counts:
        # Every rank sees the same preprocessed files.
        shared = work / f"shared-np{ranks}"
        visible_inputs(shared, network)
        records = launch(args, executable, ranks, shared, shared, 0, 0, work / f"shared-np{ranks}")
        same_results(f"shared np={ranks}", records, reference, args.gpu)
        print(f"PASS np={ranks}: shared files, every rank matches the reference", flush=True)

        # Only rank 0 sees the ASCII inputs and EOS table, and every rank asks to preprocess.
        root_only = work / f"root-only-np{ranks}"
        visible_inputs(root_only)
        records = launch(args, executable, ranks, root_only, empty, 1, 0, work / f"root-only-np{ranks}")
        same_results(f"root-only np={ranks}", records, reference, args.gpu)
        print(f"PASS np={ranks}: all ranks pass iprocess=1, files visible to rank 0 only", flush=True)

        # Rank 0 cannot see the network; the other ranks can.
        hidden = work / f"root-missing-np{ranks}"
        visible_inputs(hidden, network)
        records = launch(args, executable, ranks, empty, hidden, 0, XNET_INVALID, work / f"root-missing-np{ranks}")
        # Every rank reports rank 0's failure, for the intended reason.
        for rank, record in enumerate(records):
            if record["init"].rstrip() != MISSING_MESSAGE:
                raise RuntimeError(f"root-missing np={ranks}: rank {rank} reported {record['init']!r}")
        print(f"PASS np={ranks}: rank 0 missing file reported on every rank: {records[0]['init']}", flush=True)

        if args.gpu and ranks > 1:
            # The last rank names a device other than its current one; every rank must fail
            # together, and the following normal initialization must succeed on every rank.
            fault = ranks - 1
            case = work / f"gpu-fault-np{ranks}"
            visible_inputs(case, network)
            records = launch(args, executable, ranks, case, case, 0, 0, case.with_name(case.name + "-out"),
                             fault_rank=fault)
            same_results(f"gpu-fault np={ranks}", records, reference, args.gpu)
            expected = f"FAULT_INIT {XNET_INVALID} XNet call failed on MPI rank {fault}"
            for rank, record in enumerate(records):
                wanted = DEVICE_MESSAGE if rank == fault else expected
                if record["fault"].rstrip() != wanted:
                    raise RuntimeError(f"gpu-fault np={ranks}: rank {rank} reported {record['fault']!r}")
            print(f"PASS np={ranks}: GPU setup failure on rank {fault} returned on every rank; "
                  f"{records[fault]['fault']}; reinitialization succeeded", flush=True)

    if args.gpu:
        summary = ", ".join(f"{name} {value:.2e}" for name, value in sorted(largest.items()))
        print(f"GPU comparisons: largest relative differences: {summary or 'none'}", flush=True)


if __name__ == "__main__":
    main()
