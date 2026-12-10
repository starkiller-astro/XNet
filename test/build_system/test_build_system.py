#!/usr/bin/env python3
"""Focused behavior checks for the production GNU Make build."""
from __future__ import annotations

import os
import pathlib
import subprocess
import tempfile
import time
from typing import Mapping, Optional

ROOT = pathlib.Path(__file__).resolve().parents[2]
SOURCE = ROOT / "source"


def make(
    *arguments: str, environment: Optional[Mapping[str, str]] = None
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["make", "-C", str(ROOT), "--no-print-directory", *arguments],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=environment,
    )


def require_success(result: subprocess.CompletedProcess[str]) -> None:
    assert result.returncode == 0, result.stdout + result.stderr


def require_failure(result: subprocess.CompletedProcess[str], message: str) -> None:
    assert result.returncode != 0, result.stdout + result.stderr
    assert message in result.stdout + result.stderr, result.stdout + result.stderr


def check_host_openmp_flags(
    work: pathlib.Path, environment: Mapping[str, str]
) -> None:
    flags_work = work / "host-openmp-flags"
    flags_work.mkdir()
    hipfort = flags_work / "hipfort"
    # Make checks this directory before selecting HIP sources. These checks
    # inspect flags only; no HIPFort modules or accelerator compiler are used.
    (hipfort / "include" / "hipfort" / "amdgcn").mkdir(parents=True)
    clean_environment = dict(environment)
    for variable in ("FFLAGS", "F90FLAGS", "MAKEFLAGS", "MFLAGS", "GNUMAKEFLAGS"):
        clean_environment.pop(variable, None)

    cpu = ("PE_ENV=GNU", "GPU_MODE=OFF")
    cuda = ("PE_ENV=NVIDIA", "GPU_MODE=ON", "GPU_BACKEND=CUDA",
            "GPU_LAPACK_VER=CUBLAS", "OPENACC_MODE=ON")
    hip = ("PE_ENV=CCE", "GPU_MODE=ON", "GPU_BACKEND=HIP", "GPU_LAPACK_VER=ROCM")
    openacc_flags = ("-acc", "-gpu=ptxinfo", "-Minfo=accel")
    models = (
        ("cpu", cpu, ()),
        ("cuda-openacc", cuda, openacc_flags),
        ("hip-openacc", (*hip, "OPENACC_MODE=ON"), ("-h", "acc")),
        ("hip-target", (*hip, "OPENMP_OL_MODE=ON"), ("-fopenmp",)),
    )
    cases = [
        (f"{name}-{host.lower()}", host, options, directive_flags, {}, ())
        for name, options, directive_flags in models
        for host in ("OFF", "ON")
    ]
    cases.extend((
        ("cpu-fflags", "ON", (*cpu, "FFLAGS=-O1 -fopenmp -DXNET_TEST_FFLAGS"),
         (), {}, ("-DXNET_TEST_FFLAGS",)),
        ("cuda-caller-flags", "ON", (*cuda,
         "FFLAGS=-O1 -mp=multicore -acc -gpu=ptxinfo -Minfo=accel -DXNET_TEST_FFLAGS",
         "F90FLAGS=-Mpreprocess -r8 -i4 -DXNET_TEST_F90FLAGS"),
         openacc_flags, {}, ("-DXNET_TEST_FFLAGS", "-DXNET_TEST_F90FLAGS")),
        ("cuda-environment-fflags", "ON", cuda, openacc_flags,
         {"FFLAGS": "-O1 -DXNET_TEST_FFLAGS"}, ("-DXNET_TEST_FFLAGS",)),
        ("cpu-environment-override", "ON", (*cpu, "-e"), (),
         {"FFLAGS": "-O1 -fopenmp -DXNET_TEST_FFLAGS",
          "F90FLAGS": "-cpp -fdefault-real-8 -DXNET_TEST_F90FLAGS"},
         ("-DXNET_TEST_FFLAGS", "-DXNET_TEST_F90FLAGS")),
    ))
    for name, host, options, directive_flags, extra_environment, caller_defines in cases:
        result = make(
            f"BUILD_DIR={flags_work / name}", "MACHINE=generic", "CMODE=OPT",
            "MPI_MODE=OFF", "EOS=STARKILLER", "MATRIX_SOLVER=dense", "LAPACK_VER=NETLIB",
            "OPENACC_MODE=OFF", "OPENMP_OL_MODE=OFF", f"OPENMP_MODE={host}",
            f"HIPFORT_DIR={hipfort}", f"ROCM_DIR={flags_work / 'rocm'}", *options,
            "print-FFLAGS", "print-F90FLAGS", "print-COMPILE_FFLAGS",
            "print-GPU_DIRECTIVE_FLAGS", "print-CPP_DEFINITION_FLAGS",
            environment=dict(clean_environment, **extra_environment),
        )
        if host == "ON" and "OPENMP_OL_MODE=ON" in options:
            require_failure(result, "OpenMP target GPU builds require OPENMP_MODE=OFF")
            assert not (flags_work / name).exists(), result.stdout + result.stderr
            continue
        require_success(result)
        values = dict(line.split(" = ", 1) for line in result.stdout.splitlines()
                      if " = " in line)
        definitions = values["CPP_DEFINITION_FLAGS"].split()
        native_flags = (values["FFLAGS"] + " " + values["F90FLAGS"]).split()
        compiled_flags = values["COMPILE_FFLAGS"].split()
        for flags in (definitions, native_flags):
            assert ("-DXNET_OMP" in flags) == (host == "ON"), (name, result.stdout)
        assert tuple(values["GPU_DIRECTIVE_FLAGS"].split()) == directive_flags, (name, result.stdout)
        if directive_flags:
            assert tuple(compiled_flags[-len(directive_flags):]) == directive_flags, (name, result.stdout)
            macro = "-DXNET_OMP_OL" if "OPENMP_OL_MODE=ON" in options else "-DXNET_OACC"
            assert macro in definitions, (name, result.stdout)
        if "OPENMP_OL_MODE=ON" in options:
            # CCE still needs the directive flag with XNet's host teams disabled.
            assert compiled_flags.count("-fopenmp") == 1, (name, result.stdout)
        for definition in caller_defines:
            assert definition in definitions, (name, result.stdout)
        if caller_defines:
            assert "-O1" in compiled_flags, (name, result.stdout)

    # Reject the combined selector before provider paths or product recipes,
    # for standalone and library builds as well as configuration queries.
    for backend, lapack in (("CUDA", "CUBLAS"), ("HIP", "ROCM")):
        for goal in ("xnet", "libxnet", "print-CPP_DEFINITION_FLAGS"):
            build = flags_work / f"target-host-{backend}-{goal}"
            result = make(
                f"BUILD_DIR={build}", "MACHINE=generic", "PE_ENV=GNU", "MPI_MODE=OFF",
                "GPU_MODE=ON", f"GPU_BACKEND={backend}", f"GPU_LAPACK_VER={lapack}",
                "OPENACC_MODE=OFF", "OPENMP_OL_MODE=ON", "OPENMP_MODE=ON",
                f"HIPFORT_DIR={flags_work / 'missing-hipfort'}", "-n", goal,
                environment=clean_environment,
            )
            require_failure(result, "OpenMP target GPU builds require OPENMP_MODE=OFF")
            assert not build.exists(), result.stdout + result.stderr


def check_external_eos(work: pathlib.Path, environment: Mapping[str, str]) -> None:
    # A supplied thermodynamics adapter with a compile-time host module
    # dependency. XNet still supplies xnet_eos. This checks Make, not physics.
    host_modules = work / "host-modules"
    host_modules.mkdir()
    host_source = work / "host_eos_marker.f90"
    host_source.write_text(
        "module host_eos_marker\ninteger, parameter :: marker = 1\nend module\n",
        encoding="utf-8",
    )
    require_success(subprocess.run(
        ["gfortran", f"-J{host_modules}", "-c", str(host_source),
         "-o", str(work / "host_eos_marker.o")],
        text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
    ))
    supplied_eos = work / "application_eos.F90"
    supplied_eos.write_text(
        """module xnet_eos_interface
  use xnet_types, only: dp
  use host_eos_marker, only: marker
  implicit none
contains
  subroutine xnet_eos_interface_initialize(nspecies,names,a,z)
    integer, intent(in) :: nspecies
    character(*), intent(in) :: names(nspecies)
    real(dp), intent(in) :: a(nspecies), z(nspecies)
  end subroutine
  subroutine xnet_eos_interface_evaluate(nspecies,temp,rho,ye,abar,zbar,y,xext,aext,zext,cv,eta,detadt)
    integer, intent(in) :: nspecies
    real(dp), intent(in) :: temp, rho, ye, abar, zbar, y(nspecies), xext, aext, zext
    real(dp), intent(out) :: cv, eta, detadt
    cv = real(marker,dp)
    eta = 0.0_dp
    detadt = 0.0_dp
  end subroutine
  subroutine xnet_eos_interface_finalize
  end subroutine
end module
""",
        encoding="utf-8",
    )
    external = work / "external-eos"
    external_options = (
        f"BUILD_DIR={external}", "PE_ENV=GNU", "MACHINE=generic", "EOS=EXTERNAL",
        f"EOS_SOURCE={supplied_eos}", f"EOS_MODULE_DIR={host_modules}",
    )
    require_success(make(*external_options, "-j4", "libxnet", "net_setup", environment=environment))
    assert (external / "lib" / "libxnet.a").is_file()
    assert (external / "mod" / "xnet_api.mod").is_file()
    assert (external / "obj" / "eos" / "application_eos.o").is_file()
    assert (external / "obj" / "eos" / "xnet_eos.o").is_file()
    for unused in ("xnet_eos_starkiller", "actual_eos", "eos_type"):
        assert not (external / "obj" / "eos" / f"{unused}.o").exists()
    exported = (external / "xnet-config.mk").read_text(encoding="utf-8")
    assert f"XNET_MODFLAGS := -I{external / 'mod'} -I{host_modules}\n" in exported
    assert f"XNET_CPPFLAGS := -I{SOURCE} " in exported
    external_config = (external / "config.txt").read_text(encoding="utf-8")
    assert f"EOS_SOURCES={SOURCE / 'xnet_eos.F90'} {supplied_eos}\n" in external_config
    assert f"-I{host_modules}" in external_config

    # Recompile a changed host interface at the same path. The configuration
    # is unchanged, but the adapter and archive must use the new module.
    adapter_object = external / "obj" / "eos" / "application_eos.o"
    archive = external / "lib" / "libxnet.a"
    before = (adapter_object.stat().st_mtime_ns, archive.stat().st_mtime_ns)
    time.sleep(0.01)
    host_source.write_text(
        "module host_eos_marker\ninteger, parameter :: marker = 2\nend module\n",
        encoding="utf-8",
    )
    require_success(subprocess.run(
        ["gfortran", f"-J{host_modules}", "-c", str(host_source),
         "-o", str(work / "host_eos_marker.o")],
        text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
    ))
    assert (host_modules / "host_eos_marker.mod").stat().st_mtime_ns > max(before)
    require_success(make(*external_options, "-j4", "libxnet", environment=environment))
    after = (adapter_object.stat().st_mtime_ns, archive.stat().st_mtime_ns)
    assert all(new > old for old, new in zip(before, after)), (
        "changed host module did not rebuild the external EOS adapter and archive",
        before, after,
    )

    for target in ((), ("xnet",), ("xnse",), ("all",)):
        require_failure(make(*external_options, *target, environment=environment),
                        "EOS=EXTERNAL supports libxnet and net_setup only")
    require_failure(
        make(f"BUILD_DIR={work / 'external-missing-source'}", "EOS=EXTERNAL", "libxnet"),
        "EOS_SOURCE must name",
    )
    reserved_eos = work / "xnet_eos.F90"
    reserved_eos.write_text(supplied_eos.read_text(encoding="utf-8"), encoding="utf-8")
    require_failure(
        make(*external_options, f"BUILD_DIR={work / 'external-reserved-name'}",
             f"EOS_SOURCE={reserved_eos}", "libxnet", environment=environment),
        "EOS_SOURCE stem xnet_eos is reserved",
    )
    require_failure(
        make(*external_options, f"EOS_MODULE_DIR={work / 'different-host-modules'}",
             "libxnet", environment=environment),
        "incompatible BUILD_DIR configuration",
    )


def check_helmholtz_openmp(work: pathlib.Path, environment: Mapping[str, str]) -> None:
    # HELMHOLTZ has shared external COMMON-block storage. Reject XNet's host
    # OpenMP mode for this provider before source paths or product rules run.
    helmholtz_source = work / "helmholtz.F90"
    helmholtz_source.write_text("! Make selection fixture; no compilation.\n", encoding="utf-8")
    external_source = work / "application-eos.F90"
    external_source.write_text("! Make selection fixture; no compilation.\n", encoding="utf-8")
    common = ("MACHINE=generic", "PE_ENV=GNU", "MPI_MODE=OFF", "GPU_MODE=OFF",
              "OPENACC_MODE=OFF", "OPENMP_OL_MODE=OFF", "MATRIX_SOLVER=dense",
              f"HELMHOLTZ_PATH={work}")
    for goal in ("xnet", "libxnet", "print-CPP_DEFINITION_FLAGS"):
        result = make(f"BUILD_DIR={work / ('helmholtz-openmp-' + goal)}", *common,
                      "EOS=HELMHOLTZ", "OPENMP_MODE=ON", "-n", goal,
                      environment=environment)
        require_failure(result, "EOS=HELMHOLTZ does not support OPENMP_MODE=ON")
    supported = (("HELMHOLTZ", "OFF"), ("STARKILLER", "OFF"),
                 ("STARKILLER", "ON"), ("EXTERNAL", "OFF"),
                 ("EXTERNAL", "ON"))
    for eos, host_openmp in supported:
        options = (*common, f"BUILD_DIR={work / ('eos-' + eos.lower() + '-' + host_openmp.lower())}",
                   f"EOS={eos}", f"OPENMP_MODE={host_openmp}")
        if eos == "EXTERNAL":
            options += (f"EOS_SOURCE={external_source}",)
        require_success(make(*options, "-n", "print-CPP_DEFINITION_FLAGS",
                             environment=environment))


def check_library_selection(
    work: pathlib.Path, environment: Mapping[str, str], ma48_dir: pathlib.Path
) -> None:
    # The API belongs to the library, including when both products share a
    # build directory. Standalone configurations must not compile API stubs.
    hipfort = work / "api-selection-hipfort"
    # Make checks this directory before selecting HIP sources; no HIPFort
    # modules are used by these dry runs.
    (hipfort / "include" / "hipfort" / "amdgcn").mkdir(parents=True)
    cuda = ("PE_ENV=NVIDIA", "GPU_MODE=ON", "GPU_BACKEND=CUDA", "GPU_LAPACK_VER=CUBLAS",
            "OPENACC_MODE=ON", "OPENMP_OL_MODE=OFF", "OPENMP_MODE=OFF")
    hip = ("PE_ENV=CCE", "GPU_MODE=ON", "GPU_BACKEND=HIP", "GPU_LAPACK_VER=ROCM",
           "OPENACC_MODE=OFF", "OPENMP_OL_MODE=ON", "OPENMP_MODE=OFF",
           f"HIPFORT_DIR={hipfort}", f"ROCM_DIR={work / 'api-selection-rocm'}")
    unsupported = (
        ("GPU_MODE=ON", "GPU_BACKEND=CUDA", "GPU_LAPACK_VER=CUBLAS",
         "OPENACC_MODE=ON", "OPENMP_MODE=ON"),
        (*cuda, "OPENMP_MODE=ON", "MPI_MODE=ON"),
        ("GPU_MODE=ON", "GPU_BACKEND=CUDA", "GPU_LAPACK_VER=MAGMA",
         "OPENACC_MODE=ON"),
        ("GPU_MODE=ON", "GPU_BACKEND=CUDA", "GPU_LAPACK_VER=MAGMA",
         "OPENACC_MODE=ON", "MPI_MODE=ON"),
    )
    # CPU libraries accept the dense, MA48 and oneMKL PARDISO solvers and GPU
    # libraries the dense solver, with or without MPI. A PARDISO archive does
    # not need LAPACK_VER=MKL (the application links oneMKL).
    supported = (
        (),
        ("OPENMP_MODE=ON",),
        ("MPI_MODE=ON",),
        ("MPI_MODE=ON", "OPENMP_MODE=ON"),
        ("MATRIX_SOLVER=MA48", f"MA48_DIR={ma48_dir}", "MPI_MODE=ON"),
        ("MATRIX_SOLVER=MA48", f"MA48_DIR={ma48_dir}"),
        ("MATRIX_SOLVER=MA48", f"MA48_DIR={ma48_dir}", "OPENMP_MODE=ON"),
        ("MATRIX_SOLVER=PARDISO_MKL", "LAPACK_VER=MKL", "MKL_LIBS=-lmkl_rt"),
        ("MATRIX_SOLVER=PARDISO_MKL", "LAPACK_VER=LIBSCI", "OPENMP_MODE=ON"),
        ("MATRIX_SOLVER=PARDISO_MKL", "LAPACK_VER=MKL", "MKL_LIBS=-lmkl_rt", "MPI_MODE=ON"),
        cuda,
        (*cuda, "MPI_MODE=ON"),
        hip,
        (*hip, "MPI_MODE=ON"),
    )
    for index, options in enumerate((*supported, *unsupported)):
        build = work / f"api-selection-{index}"
        common = (f"BUILD_DIR={build}", "PE_ENV=GNU", "MACHINE=generic", *options)
        if "LAPACK_VER=LIBSCI" in options:
            # Standalone PARDISO programs still require oneMKL.
            require_failure(make(*common, "-n", "xnet", environment=environment),
                            "requires LAPACK_VER=MKL for xnet and xnse")
        else:
            standalone = make(*common, "-n", "xnet", environment=environment)
            require_success(standalone)
            assert "xnet_api" not in standalone.stdout, standalone.stdout
        if options in unsupported:
            # Reject an unsupported library even if an old archive exists.
            archive = build / "lib" / "libxnet.a"
            archive.parent.mkdir(parents=True)
            archive.write_bytes(b"old unsupported archive\n")
            for target in ("libxnet", str(archive)):
                require_failure(make(*common, target, environment=environment),
                                "libxnet requires MATRIX_SOLVER=dense, MA48 or PARDISO_MKL")
            assert not (build / "obj" / "source" / "xnet_api.o").exists()
        else:
            library = make(*common, "-n", "libxnet", environment=environment)
            require_success(library)
            assert "xnet_api.F90" in library.stdout, library.stdout
            solver = next((o.split("=", 1)[1] for o in options if o.startswith("MATRIX_SOLVER=")), "dense")
            assert f"xnet_jacobian_{solver}.F90" in library.stdout, library.stdout
            parallel = "xnet_parallel.F90" if "MPI_MODE=ON" in options else "xnet_parallel_stubs.F90"
            assert parallel in library.stdout, (options, library.stdout)


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="xnet-build-system-") as temporary:
        work = pathlib.Path(temporary)
        tools = work / "tools"
        tools.mkdir()
        uname = tools / "uname"
        uname.write_text(
            "#!/bin/sh\ncase $1 in -n) echo generic42.example.invalid;; -s) echo Linux;; esac\n",
            encoding="utf-8",
        )
        uname.chmod(0o755)
        for python_name in ("python", "python3"):
            python = tools / python_name
            python.write_text(
                "#!/bin/sh\necho 'production build invoked Python' >&2\nexit 97\n",
                encoding="utf-8",
            )
            python.chmod(0o755)
        generic_environment = dict(os.environ)
        generic_environment.pop("LMOD_SYSTEM_NAME", None)
        generic_environment.pop("HOSTNAME", None)
        generic_environment["PATH"] = f"{tools}{os.pathsep}{generic_environment['PATH']}"

        check_host_openmp_flags(work, generic_environment)

        auto_base = work / "automatic-names"
        automatic_names = (
            (("PE_ENV=GNU",), "GNU-OPT"),
            (("PE_ENV=GNU", "CMODE=DEBUG"), "GNU-DEBUG"),
            (("PE_ENV=GNU", "MPI_MODE=ON"), "GNU-OPT-MPI"),
            (("PE_ENV=GNU", "OPENMP_MODE=ON"), "GNU-OPT-OPENMP"),
            (
                (
                    "PE_ENV=GNU",
                    "GPU_MODE=ON",
                    "GPU_BACKEND=CUDA",
                    "GPU_LAPACK_VER=CUBLAS",
                    "OPENACC_MODE=ON",
                ),
                "GNU-OPT-CUDA-CUBLAS-OPENACC",
            ),
            (("PE_ENV=GNU", "EOS=BAHCALL"), "GNU-OPT-BAHCALL"),
        )
        for options, expected_name in automatic_names:
            automatic = make(
                f"BUILD_BASE={auto_base}",
                *options,
                "print-BUILD_NAME",
                environment=generic_environment,
            )
            require_success(automatic)
            assert f"BUILD_NAME = {expected_name}" in automatic.stdout
            assert (auto_base / expected_name / "config.txt").is_file()

        ma48_dir = work / "ma48"
        ma48_dir.mkdir()
        (ma48_dir / "MA48.f").write_text("      end\n", encoding="utf-8")
        automatic_ma48 = make(
            f"BUILD_BASE={auto_base}",
            "PE_ENV=GNU",
            "MATRIX_SOLVER=MA48",
            f"MA48_DIR={ma48_dir}",
            "print-BUILD_NAME",
            environment=generic_environment,
        )
        require_success(automatic_ma48)
        assert "BUILD_NAME = GNU-OPT-MA48" in automatic_ma48.stdout

        check_library_selection(work, generic_environment, ma48_dir)

        explicit_name = make(
            f"BUILD_BASE={work / 'named-builds'}",
            "BUILD_NAME=my-debug-build",
            "CMODE=DEBUG",
            "print-BUILD_NAME",
            environment=generic_environment,
        )
        require_success(explicit_name)
        assert "BUILD_NAME = my-debug-build" in explicit_name.stdout

        explicit_directory_path = work / "explicit-directory"
        explicit_directory = make(
            f"BUILD_DIR={explicit_directory_path}",
            "CMODE=DEBUG",
            "print-BUILD_DIR",
            environment=generic_environment,
        )
        require_success(explicit_directory)
        assert f"BUILD_DIR = {explicit_directory_path}" in explicit_directory.stdout

        automatic_reuse_base = work / "automatic-reuse"
        automatic_reuse = make(
            f"BUILD_BASE={automatic_reuse_base}",
            "PE_ENV=GNU",
            "print-BUILD_NAME",
            environment=generic_environment,
        )
        require_success(automatic_reuse)
        changed_unencoded_setting = make(
            f"BUILD_BASE={automatic_reuse_base}",
            "PE_ENV=GNU",
            "EXTRA_FLAGS=-fno-inline",
            "print-BUILD_NAME",
            environment=generic_environment,
        )
        require_failure(
            changed_unencoded_setting, "incompatible BUILD_DIR configuration"
        )

        automatic_debug_clean = make(
            f"BUILD_BASE={auto_base}",
            "PE_ENV=GNU",
            "CMODE=DEBUG",
            "clean",
            environment=generic_environment,
        )
        require_success(automatic_debug_clean)
        assert not (auto_base / "GNU-DEBUG").exists()

        generic = make(
            f"BUILD_DIR={work / 'generic'}",
            "PE_ENV=GNU",
            "print-MACHINE",
            "print-FC",
            "print-ARCHOPT",
            environment=generic_environment,
        )
        require_success(generic)
        assert "MACHINE = generic42" in generic.stdout
        assert "FC = gfortran" in generic.stdout
        assert "ARCHOPT = -march=native" in generic.stdout

        explicit_machine = make(
            f"BUILD_DIR={work / 'manual-host'}",
            "PE_ENV=GNU",
            "MACHINE=manual-host",
            "print-MACHINE",
        )
        require_success(explicit_machine)
        assert "MACHINE = manual-host" in explicit_machine.stdout

        perlmutter_environment = dict(os.environ, LMOD_SYSTEM_NAME="perlmutter")
        perlmutter = make(
            f"BUILD_DIR={work / 'perlmutter'}",
            "PE_ENV=GNU",
            "print-MACHINE",
            "print-FC",
            "print-LAPACK_VER",
            environment=perlmutter_environment,
        )
        require_success(perlmutter)
        assert "MACHINE = perlmutter" in perlmutter.stdout
        assert "FC = ftn" in perlmutter.stdout
        assert "LAPACK_VER = LIBSCI" in perlmutter.stdout

        mpi_wrapper = tools / "mpi-wrapper-with-bare-include"
        mpi_wrapper.write_text(
            "#!/bin/sh\n"
            "case $1 in\n"
            "  --showme:compile) exit 1;;\n"
            "  -show) echo 'nvfortran -I -I/opt/mpi/include -DMPI';;\n"
            "  -print-file-name=mpif.h) echo mpif.h;;\n"
            "  *) exit 2;;\n"
            "esac\n",
            encoding="utf-8",
        )
        mpi_wrapper.chmod(0o755)
        mpi_includes = make(
            f"BUILD_DIR={work / 'mpi-wrapper-includes'}",
            "PE_ENV=GNU",
            "MPI_MODE=ON",
            f"COMPILE_FC={mpi_wrapper}",
            "print-MPI_INCLUDE_FLAGS",
            environment=generic_environment,
        )
        require_success(mpi_includes)
        assert "MPI_INCLUDE_FLAGS = -I/opt/mpi/include" in mpi_includes.stdout
        assert "MPI_INCLUDE_FLAGS = -I " not in mpi_includes.stdout

        cuda_environment = dict(
            os.environ,
            LMOD_SYSTEM_NAME="perlmutter",
            CUDATOOLKIT_HOME="/facility/cudatoolkit",
            CRAY_CUDATOOLKIT_DIR="/facility/cray-cuda",
        )
        cuda_options = (
            "PE_ENV=CRAY",
            "GPU_MODE=ON",
            "GPU_BACKEND=CUDA",
            "GPU_LAPACK_VER=CUBLAS",
            "OPENACC_MODE=ON",
            "OPENMP_OL_MODE=OFF",
        )
        cuda = make(
            f"BUILD_DIR={work / 'perlmutter-cuda'}",
            *cuda_options,
            "print-CUDA_DIR",
            "print-GPU_INC",
            "print-GPU_LIBDIR",
            environment=cuda_environment,
        )
        require_success(cuda)
        assert "CUDA_DIR = /facility/cudatoolkit" in cuda.stdout
        assert "-I/facility/cudatoolkit/include" in cuda.stdout
        assert "-L/facility/cudatoolkit/lib64" in cuda.stdout

        cuda_environment.pop("CUDATOOLKIT_HOME")
        cray_cuda = make(
            f"BUILD_DIR={work / 'cray-cuda'}",
            *cuda_options,
            "print-CUDA_DIR",
            environment=cuda_environment,
        )
        require_success(cray_cuda)
        assert "CUDA_DIR = /facility/cray-cuda" in cray_cuda.stdout

        cray_openmp_offload = make(
            f"BUILD_DIR={work / 'cray-openmp-offload'}",
            "MACHINE=frontier",
            "PE_ENV=CRAY",
            "GPU_MODE=ON",
            "GPU_BACKEND=CUDA",
            "GPU_LAPACK_VER=CUBLAS",
            "OPENACC_MODE=OFF",
            "OPENMP_OL_MODE=ON",
            "CUDA_DIR=/facility/cuda",
            "print-CRAY_OMP_PREPROCESS",
            "print-COMPILE_FC",
        )
        require_success(cray_openmp_offload)
        assert "CRAY_OMP_PREPROCESS = yes" in cray_openmp_offload.stdout
        assert "COMPILE_FC = ftn" in cray_openmp_offload.stdout

        cray_openacc = make(
            f"BUILD_DIR={work / 'cray-openacc'}",
            "MACHINE=frontier",
            "PE_ENV=CRAY",
            "GPU_MODE=ON",
            "GPU_BACKEND=CUDA",
            "GPU_LAPACK_VER=CUBLAS",
            "OPENACC_MODE=ON",
            "OPENMP_OL_MODE=OFF",
            "CUDA_DIR=/facility/cuda",
            "print-CRAY_OMP_PREPROCESS",
        )
        require_success(cray_openacc)
        assert "CRAY_OMP_PREPROCESS = no" in cray_openacc.stdout

        optimized = work / "gnu-opt"
        products = make(
            f"BUILD_DIR={optimized}",
            "PE_ENV=GNU",
            "MACHINE=generic",
            "-j4",
            "xnet",
            "xnse",
            "net_setup",
            environment=generic_environment,
        )
        require_success(products)
        for executable in ("xnet", "xnse", "net_setup"):
            assert (optimized / "bin" / executable).is_file()

        check_external_eos(work, generic_environment)
        check_helmholtz_openmp(work, generic_environment)

        config = (optimized / "config.txt").read_text(encoding="utf-8")
        assert config.startswith("XNET_CONFIG_SCHEMA=1\n")
        assert "MATRIX_SOLVER=dense\n" in config
        assert "JACOBIAN_SOURCE=" in config
        assert "GPU_TARGET=" not in config
        assert "NVCC" not in config
        assert "PROVIDER_ID" not in config

        executable = optimized / "bin" / "xnet"
        xnet_object = optimized / "obj" / "source" / "net.o"
        before = (executable.stat().st_mtime_ns, xnet_object.stat().st_mtime_ns)
        time.sleep(0.01)
        incremental = make(
            f"BUILD_DIR={optimized}",
            "PE_ENV=GNU",
            "MACHINE=generic",
            "-j4",
            "xnet",
        )
        require_success(incremental)
        after = (executable.stat().st_mtime_ns, xnet_object.stat().st_mtime_ns)
        assert after == before, incremental.stdout + incremental.stderr

        types_object = optimized / "obj" / "source" / "xnet_types.o"
        constants_object = optimized / "obj" / "source" / "xnet_constants.o"
        module_before = (
            types_object.stat().st_mtime_ns,
            constants_object.stat().st_mtime_ns,
            executable.stat().st_mtime_ns,
        )
        time.sleep(0.01)
        module_rebuild = make(
            f"BUILD_DIR={optimized}",
            "PE_ENV=GNU",
            "MACHINE=generic",
            "-j4",
            "-W",
            str(SOURCE / "xnet_types.F90"),
            "xnet",
        )
        require_success(module_rebuild)
        module_after = (
            types_object.stat().st_mtime_ns,
            constants_object.stat().st_mtime_ns,
            executable.stat().st_mtime_ns,
        )
        assert all(new > old for old, new in zip(module_before, module_after))

        macro_before = (xnet_object.stat().st_mtime_ns, executable.stat().st_mtime_ns)
        time.sleep(0.01)
        macro_rebuild = make(
            f"BUILD_DIR={optimized}",
            "PE_ENV=GNU",
            "MACHINE=generic",
            "-j4",
            "-W",
            str(SOURCE / "xnet_macros.fh"),
            "xnet",
        )
        require_success(macro_rebuild)
        macro_after = (xnet_object.stat().st_mtime_ns, executable.stat().st_mtime_ns)
        assert all(new > old for old, new in zip(macro_before, macro_after))

        require_failure(
            make(
                f"BUILD_DIR={optimized}",
                "PE_ENV=GNU",
                "MACHINE=generic",
                "CMODE=DEBUG",
                "xnet",
            ),
            "incompatible BUILD_DIR configuration",
        )
        for flag in ("FFLAGS", "F90FLAGS", "EXTRA_FLAGS"):
            for dry_run in (False, True):
                mode = "dry" if dry_run else "actual"
                invalid = work / f"invalid-record-{flag}-{mode}"
                require_failure(
                    make(
                        f"BUILD_DIR={invalid}",
                        f"{flag}=safe_flag\nINJECTED=1",
                        *(["-n"] if dry_run else []),
                        "xnet",
                    ),
                    "cannot represent single quotes or line breaks",
                )
                assert not invalid.exists(), "invalid flags reached build-directory creation"

        dense_sparse_selection = make(
            f"BUILD_DIR={work / 'dense-sparse-selection'}",
            "MATRIX_SOLVER=dense",
            "print-SPARSE_SRC",
        )
        require_success(dense_sparse_selection)
        assert "SPARSE_SRC = " in dense_sparse_selection.stdout
        assert "xnet_sparse.F90" not in dense_sparse_selection.stdout

        ma41_dir = work / "ma41"
        ma41_dir.mkdir()
        (ma41_dir / "MA41.f").write_text("      end\n", encoding="utf-8")
        # Isolate sparse-source selection from the separately supplied MA41
        # Jacobian implementation, which is not part of this staged PR.
        ma41_sparse_selection = make(
            f"BUILD_DIR={work / 'ma41-sparse-selection'}",
            "MATRIX_SOLVER=MA41",
            f"MA41_DIR={ma41_dir}",
            f"JAC_SRC={ROOT / 'source' / 'xnet_jacobian_dense.F90'}",
            "print-SPARSE_SRC",
        )
        require_success(ma41_sparse_selection)
        assert "SPARSE_SRC = " in ma41_sparse_selection.stdout
        assert "xnet_sparse.F90" not in ma41_sparse_selection.stdout

        ma48_sparse_selection = make(
            f"BUILD_DIR={work / 'ma48-sparse-selection'}",
            "MATRIX_SOLVER=MA48",
            f"MA48_DIR={ma48_dir}",
            "print-SPARSE_SRC",
        )
        require_success(ma48_sparse_selection)
        assert "xnet_sparse.F90" in ma48_sparse_selection.stdout

        pardiso = make(
            f"BUILD_DIR={work / 'pardiso-mkl'}",
            "MATRIX_SOLVER=PARDISO_MKL",
            "MKL_LIBS=-lmkl_rt",
            "print-JAC_SRC",
            "print-LAPACK_VER",
            "print-SPARSE_SRC",
        )
        require_success(pardiso)
        assert "xnet_jacobian_PARDISO_MKL.F90" in pardiso.stdout
        assert "xnet_sparse.F90" in pardiso.stdout
        assert "LAPACK_VER = MKL" in pardiso.stdout
        require_failure(
            make(
                f"BUILD_DIR={work / 'old-pardiso-name'}",
                "MATRIX_SOLVER=PARDISO",
                "print-JAC_SRC",
            ),
            "unsupported MATRIX_SOLVER 'PARDISO'",
        )
        for goal in ("xnet", "xnse", "all"):
            require_failure(
                make(
                    f"BUILD_DIR={work / 'pardiso-netlib'}",
                    "MATRIX_SOLVER=PARDISO_MKL",
                    "LAPACK_VER=NETLIB",
                    "MKL_LIBS=-lmkl_rt",
                    "-n",
                    goal,
                ),
                "requires LAPACK_VER=MKL for xnet and xnse",
            )
        require_failure(
            make(
                f"BUILD_DIR={work / 'pardiso-netlib-default'}",
                "MATRIX_SOLVER=PARDISO_MKL",
                "LAPACK_VER=NETLIB",
                "-n",
            ),
            "requires LAPACK_VER=MKL for xnet and xnse",
        )
        pardiso_netlib_library = make(
            f"BUILD_DIR={work / 'pardiso-netlib-library'}",
            "MATRIX_SOLVER=PARDISO_MKL",
            "LAPACK_VER=NETLIB",
            "-n",
            "libxnet",
        )
        require_success(pardiso_netlib_library)
        assert "xnet_jacobian_PARDISO_MKL.F90" in pardiso_netlib_library.stdout
        removed_alias = make(f"BUILD_DIR={work / 'solver-alias'}", "xnet_dense")
        assert removed_alias.returncode != 0, removed_alias.stdout + removed_alias.stderr

        require_failure(
            make(
                f"BUILD_DIR={work / 'inactive-cuda'}",
                "GPU_MODE=OFF",
                "GPU_BACKEND=CUDA",
                "print-GPU_BACKEND",
            ),
            "GPU_BACKEND is active while GPU_MODE=OFF",
        )
        require_failure(
            make(
                f"BUILD_DIR={work / 'hip-cublas'}",
                "GPU_MODE=ON",
                "GPU_BACKEND=HIP",
                "GPU_LAPACK_VER=CUBLAS",
                "OPENMP_OL_MODE=ON",
                "print-GPU_BACKEND",
            ),
            "HIP requires GPU_LAPACK_VER=ROCM",
        )
        require_failure(
            make(
                f"BUILD_DIR={work / 'two-directives'}",
                "GPU_MODE=ON",
                "GPU_BACKEND=CUDA",
                "GPU_LAPACK_VER=CUBLAS",
                "OPENACC_MODE=ON",
                "OPENMP_OL_MODE=ON",
                "print-GPU_BACKEND",
            ),
            "requires exactly one accelerator directive mode",
        )

        concurrent_opt = work / "concurrent-opt"
        concurrent_debug = work / "concurrent-debug"
        common_command = ["make", "-C", str(ROOT), "--no-print-directory"]
        opt_process = subprocess.Popen(
            common_command
            + [
                f"BUILD_DIR={concurrent_opt}",
                "PE_ENV=GNU",
                "MACHINE=generic",
                "-j4",
                "xnet",
            ],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        debug_process = subprocess.Popen(
            common_command
            + [
                f"BUILD_DIR={concurrent_debug}",
                "PE_ENV=GNU",
                "MACHINE=generic",
                "CMODE=DEBUG",
                "-j4",
                "xnet",
            ],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        opt_stdout, opt_stderr = opt_process.communicate()
        debug_stdout, debug_stderr = debug_process.communicate()
        assert opt_process.returncode == 0, opt_stdout + opt_stderr
        assert debug_process.returncode == 0, debug_stdout + debug_stderr
        assert (concurrent_opt / "bin" / "xnet").is_file()
        assert (concurrent_debug / "bin" / "xnet").is_file()

        clean = make(f"BUILD_DIR={optimized}", "clean")
        require_success(clean)
        assert not optimized.exists()

    print("production GNU Make checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
