"""Validation of the OpenMP ordering probe's process result."""
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).with_name("omp_tasks")))
from run_task_order_checks import probe_result  # noqa: E402


ARGS = SimpleNamespace(threads=4, delay=10, generations=3, require_offload=True)
REPORT = """XNET_TASK_PROBE form_control queue none
XNET_TASK_PROBE mode team
XNET_TASK_PROBE delay_generations 10 3
XNET_TASK_PROBE host_threads 4
XNET_TASK_PROBE offloaded T
XNET_TASK_PROBE stale_generations_elements_first 0 0 0
XNET_TASK_PROBE ordered PASS
"""


def test_valid_result():
    run = SimpleNamespace(stdout=REPORT, returncode=0)
    assert probe_result(run, "queue", "team", ARGS)[1] == "PASS"
    report = REPORT.replace("queue none", "queue no_depend").replace("0 0 0", "1 20 3").replace("PASS", "FAIL")
    run = SimpleNamespace(stdout=report, returncode=1)
    assert probe_result(run, "queue_no_depend", "team", ARGS)[1] == "FAIL"


@pytest.mark.parametrize(("report", "status", "message"), [
    (REPORT, 97, "observations require PASS and exit 0"),
    (REPORT.replace("10 3", "10 0"), 0, "unexpected delay_generations"),
    (REPORT.replace("queue none", "sync none"), 0, "unexpected form_control"),
    (REPORT.replace("offloaded T", "offloaded F"), 0, "GPU offload was required"),
    (REPORT.replace("host_threads 4", "host_threads 1"), 0, "unexpected host_threads"),
    (REPORT.replace("0 0 0", "0 1 3"), 0, "contradictory stale counts"),
    (REPORT.replace("0 0 0", "1 4097 2"), 1, "contradictory stale counts"),
    (REPORT.replace("PASS", "FAIL"), 1, "observations require PASS and exit 0"),
    (REPORT + "XNET_TASK_PROBE ordered PASS\n", 0, "duplicate"),
])
def test_invalid_result(report, status, message):
    run = SimpleNamespace(stdout=report, returncode=status)
    with pytest.raises(ValueError, match=message):
        probe_result(run, "queue", "team", ARGS)



def test_runner_rejects_existing_outputs(tmp_path):
    stale = tmp_path / "queue"
    stale.mkdir()
    (stale / "task_order_probe").touch()
    script = Path(__file__).with_name("omp_tasks") / "run_task_order_checks.py"
    result = subprocess.run(
        [sys.executable, str(script), "--work-dir", str(tmp_path), "--fc", "true"],
        capture_output=True, text=True, check=False,
    )
    assert result.returncode == 2
    assert "--work-dir must be new or empty" in result.stderr
