"""Check standalone neutrino rates against synthetic cross sections and histories."""

import os
from pathlib import Path
import re
import subprocess

import pytest


ROOT = Path(__file__).resolve().parents[2]
FLUX = (1e40, 2e40, 3e40, 4e40)
TEMPERATURE = (4, 5, 8, 10)
ZERO = (0.0,) * 4
SPECTRUM = "1e40 2e40 3e40 4e40 4 5 8 10"
ELECTRON_ONLY = "1e40 0 0 0 4"


def write_network(data, reverse):
    data.mkdir()
    species = (
        ("n", 1, 0, 0.5, 8.071),
        ("p", 1, 1, 0.5, 7.289),
        ("b11", 11, 5, 1.5, 8.668),
        ("c12", 12, 6, 0, 0),
        ("o15", 15, 8, 0.5, 2.855),
        ("o16", 16, 8, 0, -4.737),
    )
    names = [f"{name:>5}" for name, *_ in species]
    (data / "sunet").write_text("\n".join(names) + "\n")
    grid = (10, 15, 20, 30, 40, 50, 60, 70, 80, 90, 100, 150, 200, 250, 300,
            350, 400, 450, 500, 600, 700, 800, 900, 100)
    nuclear = [f"{len(names):5d}", "".join(f"{t:3d}" for t in grid), *names]
    for name, mass, charge, spin, excess in species:
        nuclear.append(f"{name} {mass} {charge} {mass - charge} {spin} {excess}")
        # The reverse type-9 row has G(o15) * G(n) / G(o16) = 2**T9.
        pf = [2 ** (t / 100) for t in grid[:-1]] + [2**10] if name == "o15" else [1] * 24
        nuclear.extend(" ".join(f"{x:.16g}" for x in pf[i:i+8]) for i in range(0, 24, 8))
    (data / "netwinv").write_text("\n".join(nuclear) + "\n")

    reactions = ((1, "n p", "lznu"), (1, "p n", "lzan"),
                 (2, "o16 o15 n", "lhnn"), (2, "c12 b11 p", "lhna"))
    reaclib = [f"{0:5d}{len(reactions):6d}"]
    table = []
    for chapter in range(1, 5):
        entries = [(str(chapter), "", "", "", 0, 0)]
        for index, (group, names, tag) in enumerate(reactions, 1):
            if group == chapter:
                entries.append(("0", names, tag, "v" if reverse and index == 3 else "", index, 1))
                table.append(tag)
                table.append(" ".join(f"{(index + 1) * (t / 4)**2:.16g}"
                                      for t in (2.8, 3.5, 4, 5, 6.4, 8, 10)))
        for marker, names, tag, reverse_flag, index, slope in entries:
            participants = names.split() + [""] * (6 - len(names.split()))
            header = "".join(f"{name:>5}" for name in participants)
            reaclib.append(f"{marker:<5}{header}{'':8}{tag:<4} {reverse_flag:<1}{'':3}{0:12.5E}")
            # A nonzero REACLIB T9 coefficient would pollute the NNU temperature derivative.
            coefficients = (index, 0, 0, 0, 0, slope, 0)
            reaclib.extend("".join(f"{c:13.6E}" for c in row)
                           for row in (coefficients[:4], coefficients[4:]))
    (data / "netsu").write_text("\n".join(reaclib) + "\n")
    (data / "netneutr").write_text("\n".join(table) + "\n")
    (data / "ab").write_text("Initial composition\n  c12  4.166666666666666E-02\n"
                             "  o16  3.125000000000000E-02\n")


def run_case(work, executable, timeout, histories, *, enabled=1, weak=1,
             heat=0, target=0.002, t9=1.2, reuse_lane=False):
    work.mkdir()
    write_network(work / "input", reverse=bool(heat))
    (work / "helm_table.dat").symlink_to(ROOT / "tools/starkiller-helmholtz/helm_table.dat")
    controls = [
        "&xnet_controls", "data_dir = 'input',", f"nzone = {len(histories)},",
        "nzbatchmx = 1,", "iprocess = 1,", "idiag = 6,", "iscrn = 0,",
        f"ineutrino = {enabled},", f"iweak0 = {weak},", f"iheat = {heat},",
        "t9nse = 20,",
    ]
    # The first rate evaluation is at the trajectory start time.
    dt = 2**-13
    for zone, history in enumerate(histories, 1):
        file = f"trajectory{zone}"
        (work / file).write_text(
            f"Synthetic neutrino trajectory\n{target:.17g}\n{target+dt:.17g}\n{-dt:.17g}\n"
            + "".join(f"{time:.17g} {t9:.17g} 1e5 0.5 {fields}\n" for time, fields in history)
        )
        controls.extend((f"thermo_files({zone}) = '{file}',", f"inab_files({zone}) = 'input/ab',"))
    (work / "controls.nml").write_text("\n".join((*controls, "/", "")))
    env = dict(os.environ, OMP_NUM_THREADS="1") if reuse_lane else None
    return subprocess.run([executable.resolve()], cwd=work, text=True,
                          capture_output=True, timeout=timeout, env=env)


def read_rates(work, result):
    assert result.returncode == 0, result.stdout + result.stderr
    rates = {}
    for diag in sorted(work.glob("net_diag*")):
        lines = diag.read_text().splitlines()
        if not any(re.fullmatch(r"NNU\s+\d+", line) for line in lines):
            continue
        assert any(line.startswith("Timers Summary") for line in lines)
        for i, line in enumerate(lines):
            if not re.fullmatch(r"NNU\s+\d+", line):
                continue
            zone = int(line.split()[1])
            if zone in rates:
                continue
            assert lines[i+1].split() == ["Nuspec,Nnnu", "4", "4"]
            assert lines[i+2].startswith("Nu Flux")
            flux = tuple(map(float, lines[i+2].removeprefix("Nu Flux").split()))
            assert len(flux) == 4
            contributions = []
            for row, text in enumerate(lines[i+3:i+7], 1):
                fields = text.split()
                assert len(fields) == 5 and int(fields[0]) == row
                contributions.append(tuple(map(float, fields[1:])))
            assert lines[i+7].split() == ["CSect", str(zone)]
            assert lines[i+8].split() == ["CSect1", "4"]
            assembled = read_csect_rows(lines[i+9:i+13])
            deriv = next((j for j in range(i+13, len(lines))
                          if lines[j].startswith(("dCSect1/dT9", "NNU", "YDERIV"))), None)
            derivative = None
            if deriv is not None and lines[deriv].startswith("dCSect1/dT9"):
                derivative = read_csect_rows(lines[deriv+1:deriv+5])
            rates[zone] = flux, contributions, assembled, derivative
    assert rates
    return rates


def read_csect_rows(lines):
    assert len(lines) == 4
    for row, text in enumerate(lines, 1):
        assert int(text[:5]) == row
        assert int(text[35:38]) == row + 6
    return tuple(float(text[-23:]) for text in lines)


def check_values(actual, expected, rel=1e-12):
    assert len(actual) == len(expected)
    assert actual == pytest.approx(expected, rel=rel, abs=0)


def check_rates(observed, flux, temperature, *, weak=1, reverse_factor=1):
    flux_read, channels_read, assembled_read, _ = observed
    check_values(flux_read, flux)
    # Independent oracle for the tabulated quadratics and flavor selection.
    channels = ((0,), (1,), (0, 2), (1, 3))
    totals = []
    for i, incident_channels in enumerate(channels):
        contributions = tuple(
            f * 1e-42 * (i + 2) * (t / 4)**2 if j in incident_channels else 0.0
            for j, (f, t) in enumerate(zip(flux, temperature))
        )
        check_values(channels_read[i], contributions, rel=6e-6)
        totals.append(weak * sum(contributions) * (reverse_factor if i == 2 else 1))
    check_values(assembled_read, totals)


def test_neutrino_flavors_and_worker_reuse(tmp_path, xnet_executable, xnet_timeout):
    isolated = [[(0, " ".join(str(f if i == j else 0) for j, f in enumerate(FLUX))
                  + " 4 5 8 10")] for i in range(4)]
    histories = [[(0, SPECTRUM), (0.003, SPECTRUM)], [(0, "")], *isolated,
                 [(0, "0 0 0 0 0 -4 NaN Inf")],
                 [(0, "0 0 0 0 +nAn -NaN +iNF -InFiNiTy")],
                 [(0, f"{ELECTRON_ONLY} NaN")]]
    result = run_case(tmp_path / "run", xnet_executable, xnet_timeout, histories, reuse_lane=True)
    rates = read_rates(tmp_path / "run", result)
    assert set(rates) == set(range(1, len(histories) + 1))
    check_rates(rates[1], FLUX, TEMPERATURE)
    check_rates(rates[2], ZERO, ZERO)
    for i in range(4):
        check_rates(rates[i+3], tuple(f if i == j else 0 for j, f in enumerate(FLUX)), TEMPERATURE)
    check_rates(rates[7], ZERO, ZERO)
    check_rates(rates[8], ZERO, ZERO)
    check_rates(rates[9], (FLUX[0], 0, 0, 0), (TEMPERATURE[0], 0, 0, 0))


@pytest.mark.parametrize("enabled,weak", [(0, 1), (1, 0)])
def test_neutrino_rate_gates(tmp_path, xnet_executable, xnet_timeout, enabled, weak):
    work = tmp_path / "run"
    result = run_case(work, xnet_executable, xnet_timeout, [[(0, SPECTRUM)]],
                      enabled=enabled, weak=weak)
    check_rates(read_rates(work, result)[1], FLUX if enabled else ZERO, TEMPERATURE, weak=weak)


@pytest.mark.parametrize("target,fraction", [
    (0.0005, 0), (0.001, 0), (0.002, 0.5), (0.003, 1), (0.0035, 1),
])
def test_neutrino_history_interpolation(tmp_path, xnet_executable, xnet_timeout, target, fraction):
    histories = [
        [(0.001, ""), (0.003, ELECTRON_ONLY)],
        [(0.001, ELECTRON_ONLY), (0.003, "")],
        [(0.001, ELECTRON_ONLY), (0.003, "4e40 0 0 0 9")],
        [(0.001, "0 0 0 0 9"), (0.003, ELECTRON_ONLY)],
    ]
    work = tmp_path / "run"
    result = run_case(work, xnet_executable, xnet_timeout, histories, target=target)
    rates = read_rates(work, result)
    if fraction in (0, 1):
        assert rates[1][0] == (1e40 * fraction, 0, 0, 0)
        assert rates[2][0] == (1e40 * (1 - fraction), 0, 0, 0)
    check_rates(rates[1], (1e40 * fraction, 0, 0, 0), (4, 0, 0, 0))
    check_rates(rates[2], (1e40 * (1 - fraction), 0, 0, 0), (4, 0, 0, 0))
    check_rates(rates[3], (1e40 * 4**fraction, 0, 0, 0), (4 * (9/4)**fraction, 0, 0, 0))
    check_rates(rates[4], (1e40 * fraction, 0, 0, 0), (9 * (4/9)**fraction, 0, 0, 0))


@pytest.mark.parametrize("fields,quantity,channel", [
    ("0 2e40", "temperature", 2),
    ("0 2e40 0 0 4", "temperature", 2),
    ("1e40 0 0 0 0", "temperature", 1),
    ("1e40 0 0 0 -4", "temperature", 1),
    ("1e40 0 0 0 NaN", "temperature", 1),
    ("1e40 0 0 0 Inf", "temperature", 1),
    ("1e40 0 0 0 -InFiNiTy", "temperature", 1),
    ("1e40 0 0 0 bad", "temperature", 1),
    ("0 0 0 0 NaN-invalid", "temperature", 1),
    ("0 2e40 0 0 4 4.0D+", "temperature", 2),
    ("1e40 0 0 0 /", "temperature", 1),
    ("-1", "flux", 1),
    ("0 0 NaN", "flux", 3),
    ("0 0 0 Inf", "flux", 4),
    ("0 bad", "flux", 2),
    ("0 0 1*", "flux", 3),
])
def test_invalid_neutrino_history(tmp_path, xnet_executable, xnet_timeout, fields, quantity, channel):
    work = tmp_path / "run"
    result = run_case(work, xnet_executable, xnet_timeout,
                      [[(0, SPECTRUM), (0.003, fields)]])
    assert result.returncode > 0
    expected = f"Invalid neutrino {quantity} in trajectory1 zone 1, history row 2, channel {channel}"
    assert expected in result.stdout + result.stderr


def test_omitted_temperature_on_reused_lane(tmp_path, xnet_executable, xnet_timeout):
    histories = [[(0, SPECTRUM)], [(0, "0 2e40 0 0")]]
    result = run_case(tmp_path / "run", xnet_executable, xnet_timeout, histories, reuse_lane=True)
    assert result.returncode > 0
    expected = "Invalid neutrino temperature in trajectory2 zone 2, history row 1, channel 2"
    assert expected in result.stdout + result.stderr


def test_disabled_neutrino_history_skips_validation(tmp_path, xnet_executable, xnet_timeout):
    work = tmp_path / "run"
    result = run_case(work, xnet_executable, xnet_timeout, [[(0, "1e40 0 0 0 bad")]], enabled=0)
    check_rates(read_rates(work, result)[1], ZERO, ZERO)


@pytest.mark.parametrize("t9", [0.08, 1.2, 10.2])
def test_neutrino_matter_temperature_derivative(tmp_path, xnet_executable, xnet_timeout, t9):
    delta = 1e-4
    history = [[(0.001, SPECTRUM), (0.003, SPECTRUM)]]
    samples = []
    for i, temperature in enumerate((t9 - delta, t9, t9 + delta)):
        work = tmp_path / f"sample{i}"
        result = run_case(work, xnet_executable, xnet_timeout, history, heat=1, t9=temperature)
        rates = read_rates(work, result)[1]
        # The fixture approximates 2**T9 on its [0.1, 10] partition grid.
        # At a clamped endpoint use the tabulated endpoint value directly.
        check_rates(rates, FLUX, TEMPERATURE, reverse_factor=2**min(10, max(0.1, temperature)))
        samples.append(rates)

    low, center, high = samples
    derivative = center[3]
    assert derivative is not None
    finite_difference = tuple((b - a) / (2 * delta) for a, b in zip(low[2], high[2]))
    if 0.1 < t9 < 10:
        assert finite_difference[2] > 0
    else:
        assert finite_difference[2] == 0
    check_values(derivative, finite_difference, rel=2e-9)
