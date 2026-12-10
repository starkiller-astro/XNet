"""Prescribed-temperature SN231 log(ft) captures with the serial Helmholtz EOS."""

import math
from pathlib import Path
import shutil
import subprocess
from typing import NamedTuple

import pytest

from xnet_regression import validate_executable


ROOT = Path(__file__).resolve().parents[2]
STOP_TIME = 1.0e-8
DENSITY = 7.0e7
YE = 26.0 / 56.0
TEMPERATURE = 4.0
ETA = 2.8245988707608238
DETA = -1.0485292044799550
POS_CAPTURE = 1  # SN231 netweak n -> p, ft+
ELEC_CAPTURE = 2  # SN231 netweak p -> n, ft-


class Capture(NamedTuple):
    rate: float
    dlnrate: float
    phase: float
    dphase: float


# Direct Timmes EOS and independent energy-space quadrature, with the table
# factors for these two reactions. See issue #270 for the calculation.
# https://github.com/jaharris87/XNet/issues/270#issuecomment-7485748660
REFERENCE = {
    POS_CAPTURE: Capture(0.000168606982768, 1.75880468609, 0.166704878436, 0.412970410848),
    ELEC_CAPTURE: Capture(0.0144941021955, 0.558747725833, 21.4211159186, 11.8709380541),
}


def _run(
    executable: Path, timeout: float, directory: Path, temperature: float, weak_mode: int
) -> tuple[tuple[float, ...], dict[int, Capture]]:
    directory.mkdir()
    network = "Data_SN231_logft" if abs(weak_mode) == 2 else "Data_SN231"
    # The standalone reader writes net_desc and can create ab_blank here.
    shutil.copytree(ROOT / "test" / network, directory / network)
    (directory / "helm_table.dat").symlink_to(
        ROOT / "tools/starkiller-helmholtz/helm_table.dat"
    )
    (directory / "fe56.ab").write_text(f"pure Fe-56, Y=X/A\n fe56 {1.0 / 56.0:.17g}\n")
    (directory / "trajectory").write_text(
        f"prescribed Fe-56 state\n0.0\n{STOP_TIME}\n5.0e-9\n"
        f"0.0 {temperature} {DENSITY} {YE}\n{STOP_TIME} {temperature} {DENSITY} {YE}\n"
    )
    (directory / "controls.nml").write_text(
        "&xnet_controls\n"
        f" nzone=1, nzbatchmx=1, iweak0={weak_mode}, iprocess=1, iheat=0, iscrn=0,\n"
        " isolv=1, kstmx=40, idiag=5, itsout=2,\n"
        f" data_dir='{network}', inab_files(1)='fe56.ab', thermo_files(1)='trajectory',\n"
        "/\n"
    )
    result = subprocess.run(
        [str(validate_executable(executable))], cwd=directory, timeout=timeout,
        capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    history = (directory / "ev_1").read_text().splitlines()[1:]
    assert len(history) >= 2
    assert float(history[0].split()[1]) == 0.0
    assert float(history[-1].split()[1]) == pytest.approx(STOP_TIME, rel=1e-8, abs=0.0)

    # Read only the first rate evaluation, when composition is still pure Fe-56.
    eos = ()
    captures = {}
    with (directory / "net_diag01").open() as diagnostics:
        for line in diagnostics:
            if line.startswith("EOS "):
                if eos:
                    break
                eos = tuple(map(float, line.split()[1:]))
            elif eos and line.startswith("FFN rate, deriv., phase space: "):
                record, *values = line.split(":", 1)[1].split()
                reaction = int(record)
                if reaction in REFERENCE:
                    assert reaction not in captures
                    captures[reaction] = Capture(*map(float, values))
    assert len(eos) == 6
    assert eos[:3] == pytest.approx((temperature, DENSITY, YE), rel=1e-13, abs=0.0)
    return eos[3:], captures


@pytest.mark.parametrize("weak_mode", [-2, 2])
def test_logft_capture_reference(
    xnet_executable: Path, xnet_timeout: float, tmp_path: Path, weak_mode: int
) -> None:
    (_, eta, deta), captures = _run(
        xnet_executable, xnet_timeout, tmp_path / "center", TEMPERATURE, weak_mode
    )
    # Same tolerances as the direct Timmes EOS component fixture.
    assert abs(eta - ETA) <= 5e-6 + 2e-5 * abs(ETA)
    assert abs(deta - DETA) <= 1e-6 + 3e-4 * abs(DETA)
    assert captures.keys() == REFERENCE.keys()
    for reaction, expected in REFERENCE.items():
        actual = captures[reaction]
        assert actual.rate == pytest.approx(expected.rate, rel=3e-6, abs=0.0)
        assert actual.phase == pytest.approx(expected.phase, rel=3e-6, abs=0.0)
        assert actual.dlnrate == pytest.approx(expected.dlnrate, rel=3e-4, abs=0.0)
        assert actual.dphase == pytest.approx(expected.dphase, rel=3e-4, abs=0.0)


def test_logft_capture_derivatives_along_eos_path(
    xnet_executable: Path, xnet_timeout: float, tmp_path: Path
) -> None:
    (_, eta, _), center = _run(xnet_executable, xnet_timeout, tmp_path / "center", TEMPERATURE, -2)
    for step in (0.0004, 0.0002):
        (_, eta_plus, _), plus = _run(
            xnet_executable, xnet_timeout, tmp_path / f"plus-{step}", TEMPERATURE + step, -2
        )
        (_, eta_minus, _), minus = _run(
            xnet_executable, xnet_timeout, tmp_path / f"minus-{step}", TEMPERATURE - step, -2
        )
        assert eta_plus < eta < eta_minus
        for reaction in REFERENCE:
            dphase = (plus[reaction].phase - minus[reaction].phase) / (2.0 * step)
            dlnrate = (math.log(plus[reaction].rate) - math.log(minus[reaction].rate)) / (2.0 * step)
            assert center[reaction].dphase == pytest.approx(dphase, rel=2e-6, abs=0.0)
            assert center[reaction].dlnrate == pytest.approx(dlnrate, rel=2e-6, abs=0.0)


def test_ordinary_ffn_skips_eos_without_heating_or_screening(
    xnet_executable: Path, xnet_timeout: float, tmp_path: Path
) -> None:
    thermodynamics, captures = _run(
        xnet_executable, xnet_timeout, tmp_path / "ordinary", TEMPERATURE, 1
    )
    assert thermodynamics == (0.0, 0.0, 0.0)
    assert not captures
