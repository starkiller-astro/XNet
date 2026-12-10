#!/usr/bin/env python3
"""Exercise prescribed-trajectory timestep exhaustion with a serial XNet executable."""

import argparse
from pathlib import Path
import re
import subprocess
import tempfile

from parallel_zones import prepare_work_directory

STEEP = """Steep trajectory in zone 3
0.0
1.0e-3
1.0e-12
0.0 1.2 1.0e7 0.5
1.0e-18 2.4 1.0e7 0.5
1.0e-3 2.4 1.0e7 0.5
"""


def run(executable, root, steep, idiag):
    work = prepare_work_directory(root / f"{'steep' if steep else 'normal'}-{idiag}")
    controls = work / "controls.nml"
    controls.write_text(controls.read_text().replace("iheat = 1", "iheat = 0")
                        .replace("idiag = 0", f"idiag = {idiag}"))
    if steep:
        trajectory = work / "inputs" / "thermo_03"
        trajectory.unlink()
        trajectory.write_text(STEEP)
    result = subprocess.run([str(executable)], cwd=work, capture_output=True, text=True, timeout=60)
    diagnostic = (work / "net_diag01").read_text()
    if steep:
        assert result.returncode != 0, f"idiag={idiag}: expected failure"
        assert "XNet error: Error in Thermo variations" in result.stdout, result.stdout
        assert re.search(r"Error in Thermo variations after\s+10 reductions\s+3\s", diagnostic), diagnostic
    else:
        assert result.returncode == 0, result.stdout + result.stderr
        assert "Error in Thermo variations" not in diagnostic
        for zone in range(1, 11):
            assert (work / f"ev_parallel_zones_{zone:02d}").is_file()
            assert (work / f"ts_parallel_zones_{zone:02d}").is_file()
    return work


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    executable = parser.parse_args().executable.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="xnet-thermo-limit-") as temp:
        root = Path(temp)
        for steep in (True, False):
            quiet = run(executable, root, steep, 0)
            verbose = run(executable, root, steep, 2)
            if not steep:
                for prefix in ("ev_parallel_zones_", "ts_parallel_zones_"):
                    for zone in range(1, 11):
                        filename = f"{prefix}{zone:02d}"
                        assert (quiet / filename).read_bytes() == (verbose / filename).read_bytes(), filename
    print("Thermodynamic timestep checks passed")


if __name__ == "__main__":
    main()
