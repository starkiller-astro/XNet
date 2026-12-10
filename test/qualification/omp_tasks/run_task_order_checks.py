#!/usr/bin/env python3
"""Check the async-queue mapping of the XNet directive macros in OpenMP offload builds (issue 65).

Two independent checks are run:

1. Directive inspection. Every source/*.F90 file is preprocessed for OpenMP offload and for
   OpenACC with the ROCm library backend. In the OpenMP output every target construct other
   than a structured target data region must carry depend(inout:gpu_queue); constructs with
   nowait must match the OpenACC async(gpu_queue) clauses one for one, synchronous target
   updates must match the OpenACC updates with wait(gpu_queue), and taskwait directives must
   match the OpenACC standalone waits plus the queue joins written directly in the source. The
   OpenACC output must carry no OpenMP task clauses. A branch-aware scan that follows calls
   requires a taskwait before each vendor-library call in xnet_linalg.F90, a stream_sync after
   it before the next target construct, and a wait before each return from xnet_api.F90
   (see order_problems). Scratch negative controls must be rejected.
2. Runtime ordering. task_order_probe.F90 is built in several forms and run with and without a
   host team: the production queue form joined by a waiting update (queue), the same joined by
   the standalone queue wait (queue_taskwait), a synchronous reference (sync), host arrays with
   the device clause false (host), a routine that joins tasks using its local storage before return
   (lifetime), and negative controls that drop the consumer dependence or the join. A
   negative control that still produces the new generation everywhere was not detected at
   run time on this compiler/runtime/device, and one whose production form failed in the
   same mode tells nothing; both are reported as inconclusive rather than as coverage.

Every form without a negative control must order correctly for the script to succeed.
Negative-control detection is reported and, with --require-detection, required.
"""
import argparse
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
PROBE = Path(__file__).resolve().with_name("task_order_probe.F90")
CRAY_FILTER = ROOT / "make" / "crayftn_cpp.sh"
OMP_OL = ["-DXNET_GPU", "-DXNET_HIP", "-DXNET_LA_ROCM", "-DXNET_OMP_OL"]
OACC = ["-DXNET_GPU", "-DXNET_HIP", "-DXNET_LA_ROCM", "-DXNET_OACC"]  # same backend as OMP_OL
QUEUE_DEPEND = "depend(inout:gpu_queue)"
PROBE_ELEMENTS = 4096
VARIANTS = {
    "sync": ["-DPROBE_SYNC"],
    "queue": [],
    "queue_taskwait": ["-DPROBE_TASKWAIT"],
    "queue_no_depend": ["-DPROBE_NO_DEPEND"],
    "queue_no_join": ["-DPROBE_NO_JOIN"],
    "host": ["-DPROBE_HOST"],
    "host_no_join": ["-DPROBE_HOST", "-DPROBE_NO_JOIN"],
    "lifetime": ["-DPROBE_LIFETIME"],
    "lifetime_no_join": ["-DPROBE_LIFETIME", "-DPROBE_NO_JOIN"],
}
ORDERED_VARIANTS = ["sync", "queue", "queue_taskwait", "host", "lifetime"]
# A negative control is informative only if its production form ordered correctly in that mode.
CONTROL_REFERENCE = {"queue_no_depend": "queue", "queue_no_join": "queue",
                     "host_no_join": "host", "lifetime_no_join": "lifetime"}


def preprocess(cpp, source, defines, output, include, cray_filter):
    """Preprocess one source with the production cpp flags (and Cray filter if requested)."""
    flags = ["-I" + str(include)] + defines
    if cray_filter:
        env = dict(os.environ, XNET_CPP_OUTPUT=str(output), XNET_CPP=cpp)
        subprocess.run([str(CRAY_FILTER), *flags, str(source)], env=env, check=True)
    else:
        with open(output, "w") as handle:
            subprocess.run([cpp, "-P", "-C", "-nostdinc", *flags, str(source)], stdout=handle,
                           stderr=subprocess.DEVNULL, check=True)
    return output.read_text()


def directive_statements(text, sentinel):
    """Return (line number, lower-case statement) for each directive, joining continuations."""
    statements, current, start = [], None, 0
    pattern = re.compile(r"\s*!\$" + sentinel + r"\b(.*)$", re.IGNORECASE)
    for number, line in enumerate(text.splitlines(), 1):
        match = pattern.match(line)
        if current is not None:
            if match is None:
                raise ValueError(f"unterminated continuation before line {number}")
            body = match.group(1).strip()
            body = body[1:] if body.startswith("&") else body
        elif match is None:
            continue
        else:
            body, start, current = match.group(1).strip(), number, ""
        continued = body.endswith("&")
        current += " " + body.rstrip("&").strip()
        if not continued:
            statement = " ".join(current.lower().split())
            if statement:
                statements.append((start, statement))
            current = None
    return statements


def queue_counts(omp_texts, acc_texts, explicit_taskwaits):
    """Return (counts, problems) for the OpenMP-offload and OpenACC preprocessing of all sources."""
    problems = []
    counts = dict.fromkeys(("omp_nowait", "omp_sync_update", "omp_taskwait", "acc_async",
                            "acc_wait_update", "acc_wait"), 0)
    for name, text in omp_texts.items():
        for line, statement in directive_statements(text, "omp"):
            words = statement.split()
            if words[0] == "taskwait":
                counts["omp_taskwait"] += 1
                if words != ["taskwait", QUEUE_DEPEND]:
                    problems.append(f"{name}:{line}: taskwait must join only {QUEUE_DEPEND}: {statement}")
                continue
            if words[0] == "taskgroup" or words[:2] == ["end", "taskgroup"]:
                problems.append(f"{name}:{line}: taskgroup is not part of the queue mapping")
                continue
            if words[0] != "target" or words[:2] == ["target", "data"]:
                if "depend(" in statement or "nowait" in words:
                    problems.append(f"{name}:{line}: task clause outside a target construct: {statement}")
                continue
            if QUEUE_DEPEND not in statement:
                problems.append(f"{name}:{line}: target construct without {QUEUE_DEPEND}: {statement}")
            if re.search(r"depend\((?!inout:gpu_queue\))", statement):
                problems.append(f"{name}:{line}: other dependence: {statement}")
            if "nowait" in words:
                counts["omp_nowait"] += 1
            elif words[:2] == ["target", "update"]:
                counts["omp_sync_update"] += 1
            else:
                problems.append(f"{name}:{line}: synchronous target construct other than update: {statement}")
    for name, text in acc_texts.items():
        for line, statement in directive_statements(text, "acc"):
            if re.search(r"\b(nowait|depend|taskwait|taskgroup)\b", statement):
                problems.append(f"{name}:{line}: OpenMP task clause in OpenACC output: {statement}")
            counts["acc_async"] += len(re.findall(r"\basync\(gpu_queue\)", statement))
            if statement.startswith("wait(gpu_queue)"):
                counts["acc_wait"] += 1
            elif statement.startswith("update") and "wait(gpu_queue)" in statement:
                counts["acc_wait_update"] += 1
    if counts["omp_nowait"] != counts["acc_async"]:
        problems.append(f"{counts['omp_nowait']} OpenMP nowait constructs but {counts['acc_async']} OpenACC async clauses")
    if counts["omp_sync_update"] != counts["acc_wait_update"]:
        problems.append(f"{counts['omp_sync_update']} synchronous OpenMP updates but "
                        f"{counts['acc_wait_update']} OpenACC updates with wait")
    if counts["omp_taskwait"] != counts["acc_wait"] + explicit_taskwaits:
        problems.append(f"{counts['omp_taskwait']} OpenMP taskwaits but {counts['acc_wait']} OpenACC waits "
                        f"plus {explicit_taskwaits} OpenMP-only taskwaits")
    return counts, problems


VENDOR = r"(?:hipblas|rocblas|rocsolver|cublas|cusolver|magma)\w*"


def matching_paren(text, start):
    """Return the index after the parenthesis that closes the one at text[start]."""
    depth = 0
    for index in range(start, len(text)):
        if text[index] == "(":
            depth += 1
        elif text[index] == ")":
            depth -= 1
            if depth == 0:
                return index + 1
    return len(text)


def code_statements(text):
    """Yield (line number, kind, statement) for code statements and OpenMP directives.

    Code continuation lines are joined and comments dropped; kind is "omp" or "code".
    """
    directives = dict(directive_statements(text, "omp"))
    current, start = None, 0
    for number, line in enumerate(text.splitlines(), 1):
        if number in directives:
            yield number, "omp", directives[number]
            continue
        stripped = line.strip()
        if stripped.startswith("!") or stripped.startswith("#"):
            continue
        code = line.split("!", 1)[0].strip()
        if current is not None:
            code = code[1:].strip() if code.startswith("&") else code
            current += " " + code
        else:
            current, start = code, number
        if current.endswith("&"):
            current = current[:-1].strip()
            continue
        if current:
            yield start, "code", " ".join(current.lower().split())
        current = None


def simple_events(statement):
    """Events for one simple code statement: calls, vendor calls, stream syncs and returns."""
    if re.match(r"return\b", statement):
        return [("return",)]
    vendor = re.match(r"(?:call\s+(?:\w+check\s*\(\s*)?|\w+\s*=\s*)(" + VENDOR + r")\s*\(", statement)
    if vendor:
        return [("vendor", vendor.group(1))]
    call = re.match(r"call\s+(\w+)", statement)
    if call:
        return [("sync",)] if call.group(1) == "stream_sync" else [("call", call.group(1))]
    return []


def parse_routines(text):
    """Return {routine: block} where a block is a list of events and nested control structures.

    Structures are ("if", [branch blocks], has_else) and ("do", body block). Select Case is
    treated as an If with one branch per case. A one-line If becomes an If with one branch.
    """
    routines, stack, depth = {}, [], 0
    for number, kind, statement in code_statements(text):
        if kind == "code":
            if re.match(r"end\s*(subroutine|function)\b", statement):
                depth = max(depth - 1, 0)
                if depth == 0:
                    stack = []
                continue
            start = re.match(r"(?:[\w(),*=]+\s+)*(?:subroutine|function)\s+(\w+)", statement)
            if start:
                depth += 1
                if depth == 1:  # interface bodies and internal procedures stay with their host
                    block = []
                    routines.setdefault(start.group(1), []).append(block)
                    stack = [block]
                continue
        if not stack:
            continue
        block = stack[-1]
        if kind == "omp":
            words = statement.split()
            if words[0] == "taskwait":
                block.append(("taskwait",))
            elif words[0] == "target" and words[:2] != ["target", "data"]:
                block.append(("nowait",) if "nowait" in words else ("target",))
            continue
        label = re.match(r"\w+\s*:\s*(?=(?:if|do|select)\b)", statement)
        body = statement[label.end():] if label else statement
        if re.match(r"if\s*\(", body):
            close = matching_paren(body, body.index("("))
            rest = body[close:].strip()
            if rest == "then":
                branch = []
                block.append(("if", [branch], False))
                stack.append(branch)
            elif rest:
                block.append(("if", [simple_events(rest)], False))
            continue
        if re.match(r"(else\s*if\s*\(.*\)\s*then|case\s*\()", body) or body in ("else", "case default"):
            if len(stack) < 2 or not stack[-2] or stack[-2][-1][0] != "if":
                continue
            parent = stack[-2][-1]
            branch = []
            parent[1].append(branch)
            if body in ("else", "case default"):
                stack[-2][-1] = (parent[0], parent[1], True)
            stack[-1] = branch
            continue
        if re.match(r"select\s+case\b", body):
            block.append(("if", [], False))
            stack.append([])  # statements before the first case are not executed
            continue
        if re.match(r"end\s*(if|select)\b", body):
            if len(stack) > 1:
                stack.pop()
            continue
        if re.match(r"do\b", body):
            loop = []
            block.append(("do", loop))
            stack.append(loop)
            continue
        if re.match(r"end\s*do\b", body):
            if len(stack) > 1:
                stack.pop()
            continue
        block.extend(simple_events(body))
    return routines


# Unbatched routines that call the library without waiting; their callers in xnet_linalg.F90
# finish the queue first and synchronize the library stream afterwards.
UNWAITED_LIBRARY_ROUTINES = {"ludecomp_gpu", "lubksub_gpu", "linearsolve_gpu"}
# Batched LU factorization leaves the library stream unsynchronized; its factors are read only
# by the batched solve on the same stream, which synchronizes, or after the idiag >= 6 sync.
UNSYNCED_LIBRARY_ROUTINES = {"ludecompbatched_gpu"}


def order_problems(omp_texts):
    """Report ordering defects around vendor-library calls and at xnet_api returns.

    State along each path: tasks possibly outstanding from any source (outstanding), tasks
    launched in this routine or left by a callee (own), and library work on XNet's stream not
    yet synchronized (unsynced). A taskwait or a synchronous dependent target construct ends
    outstanding and own; Call stream_sync ends unsynced. Branches merge by "any path".
    Checked: a vendor call in xnet_linalg.F90 with outstanding tasks; a target construct with
    unsynced library work; a Return or End in xnet_api.F90 with own tasks outstanding.
    """
    routines, files = {}, {}
    for name, text in omp_texts.items():
        for routine, blocks in parse_routines(text).items():
            if name != "xnet_linalg.F90":
                blocks = [strip_vendor(block) for block in blocks]
            routines.setdefault(routine, []).extend(blocks)
            files.setdefault(routine, name)
    memo, active, problems = {}, set(), set()

    def merge(a, b):
        return tuple(x or y for x, y in zip(a, b))

    def run_routine(routine, entry):
        key = (routine, entry)
        if key in memo:
            return memo[key]
        if routine not in routines or key in active:
            return (entry[0], False, entry[1]), set()
        active.add(key)
        exit_state, found = None, set()
        for block in routines[routine]:
            state, block_exit, block_found = run(block, (entry[0], False, entry[1]), routine)
            final = merge(state, block_exit) if block_exit else state
            if files[routine] == "xnet_api.F90" and final[1]:
                block_found.add(f"xnet_api.F90: {routine} returns with its target tasks outstanding")
            exit_state = merge(exit_state, final) if exit_state else final
            found |= block_found
        active.discard(key)
        memo[key] = ((exit_state[0], exit_state[1], exit_state[2]), found)
        return memo[key]

    def run(block, state, routine):
        """Interpret a block; return (state at end, merged state at returns or None, problems)."""
        returned, found = None, set()
        for event in block:
            outstanding, own, unsynced = state
            kind = event[0]
            if kind in ("taskwait", "target", "nowait"):
                if kind != "taskwait" and unsynced:
                    found.add(f"{files[routine]}: {routine}: target construct before stream_sync after library work")
                state = (True, True, unsynced) if kind == "nowait" else (False, False, unsynced)
            elif kind == "sync":
                state = (outstanding, own, False)
            elif kind == "vendor":
                if outstanding:
                    found.add(f"{files[routine]}: {routine}: {event[1]} without a preceding taskwait")
                state = (outstanding, own, True)
            elif kind == "call":
                (c_out, c_own, c_unsynced), c_found = run_routine(event[1], (outstanding, unsynced))
                found |= {f"{routine} -> {problem}" for problem in c_found}
                if event[1] in UNSYNCED_LIBRARY_ROUTINES:
                    c_unsynced = unsynced
                state = (c_out, own or c_own, c_unsynced)
            elif kind == "return":
                if files[routine] == "xnet_api.F90" and own:
                    found.add(f"xnet_api.F90: {routine} returns with its target tasks outstanding")
                returned = merge(returned, state) if returned else state
            elif kind == "if":
                ends = [] if event[2] else [state]
                for branch in event[1]:
                    end, branch_returned, branch_found = run(branch, state, routine)
                    ends.append(end)
                    found |= branch_found
                    if branch_returned:
                        returned = merge(returned, branch_returned) if returned else branch_returned
                merged = ends[0]
                for end in ends[1:]:
                    merged = merge(merged, end)
                state = merged
            elif kind == "do":
                first, returned_1, found_1 = run(event[1], state, routine)
                second, returned_2, found_2 = run(event[1], merge(state, first), routine)
                found |= found_1 | found_2
                for value in (returned_1, returned_2):
                    if value:
                        returned = merge(returned, value) if returned else value
                state = merge(state, second)
        return state, returned, found

    for routine in routines:
        entry_outstanding = routine not in UNWAITED_LIBRARY_ROUTINES
        problems |= run_routine(routine, (entry_outstanding, False))[1]
    return sorted(problems, key=len)


def strip_vendor(block):
    """Drop vendor events (outside xnet_linalg.F90 they are handle setup, not ordered work)."""
    out = []
    for event in block:
        if event[0] == "vendor":
            continue
        if event[0] == "if":
            out.append(("if", [strip_vendor(branch) for branch in event[1]], event[2]))
        elif event[0] == "do":
            out.append(("do", strip_vendor(event[1])))
        else:
            out.append(event)
    return out


def preprocess_tree(args, source_dir, work, tag):
    """Preprocess every source file for OpenMP offload and OpenACC."""
    omp_texts, acc_texts = {}, {}
    out = work / tag
    out.mkdir(exist_ok=True)
    for source in sorted(source_dir.glob("*.F90")):
        omp_texts[source.name] = preprocess(args.cpp, source, OMP_OL, out / f"omp_ol.{source.stem}.f90",
                                            source_dir, args.cray_filter)
        acc_texts[source.name] = preprocess(args.cpp, source, OACC, out / f"oacc.{source.stem}.f90",
                                            source_dir, False)
    return omp_texts, acc_texts


def explicit_taskwait_count(source_dir):
    return sum(len(re.findall(r"^\s*!\$omp\s+taskwait\s+depend\(inout:gpu_queue\)\s*$", p.read_text(), re.M | re.I))
               for p in source_dir.glob("*.F90"))


def drop_taskwait(text, routine_start):
    """Remove the first taskwait after routine_start (a scratch negative control)."""
    start = text.index(routine_start)
    match = re.compile(r"^\s*!\$omp taskwait depend\(inout:gpu_queue\)\n", re.M).search(text, start)
    if match is None or "End Subroutine" in text[start:match.start()]:
        raise SystemExit(f"no taskwait found in {routine_start}")
    return text[:match.start()] + text[match.end():]


def in_routine(text, routine_start, *pairs):
    """Replace old/new pairs once each, in order, within one routine (a scratch negative control)."""
    start = text.index(routine_start)
    end = text.index("End Subroutine", start)
    body = text[start:end]
    position = 0
    for old, new in zip(pairs[::2], pairs[1::2]):
        index = body.find(old, position)
        if index < 0:
            raise SystemExit(f"text for the {routine_start} control not found")
        body = body[:index] + new + body[index + len(old):]
        position = index + len(new)
    return text[:start] + body + text[end:]


def boundary_problems(omp_texts):
    """Check selected lifetime, host-access and vendor boundaries by statement adjacency."""
    checks = (
        ("xnet_jacobian_dense.F90", "jacobian_initialize", "target enter data nowait",
         "taskwait " + QUEUE_DEPEND, "device mapping lookup without a queue join"),
        ("xnet_jacobian_dense.F90", "jacobian_decomp", "target update depend(inout:gpu_queue) from(jac,info)",
         "call stream_sync(", "LU diagnostic transfer without a stream join"),
        ("xnet_integrate.F90", "update_iweak", "do iwarn = 1, warning_count",
         "taskwait " + QUEUE_DEPEND, "host warning reduction read without a queue join"),
        ("xnet_integrate.F90", "cross_sect", "target exit data nowait",
         "taskwait " + QUEUE_DEPEND, "local mapping release not joined before return"),
        ("xnet_data.F90", "nuclear_data_finalize", "deallocate (gg,dlngdt9)",
         "taskwait " + QUEUE_DEPEND, "mapped arrays deallocated before a queue join"),
        ("xnet_api.F90", "evolve_batch", "deallocate (loss_work)",
         "taskwait " + QUEUE_DEPEND, "mapped loss storage deallocated before a queue join"),
    )
    problems = []
    for name, routine, anchor, wait, message in checks:
        text = omp_texts[name].lower()
        start = text.index(f"subroutine {routine}(") if f"subroutine {routine}(" in text else text.index(f"subroutine {routine}\n")
        end = text.index("end subroutine", start)
        statements = [statement for _, _, statement in code_statements(text[start:end])]
        hits = [index for index, statement in enumerate(statements) if statement.startswith(anchor)]
        if not hits:
            problems.append(f"{name}: {routine}: missing inspection anchor {anchor}")
            continue
        adjacent = hits[0] + (1 if anchor.startswith(("target enter data", "target exit data")) else -1)
        if not 0 <= adjacent < len(statements) or not statements[adjacent].startswith(wait):
            problems.append(f"{name}: {routine}: {message}")
    return problems


def directive_checks(args, work):
    """Inspect the production directives and reject the scratch negative controls."""
    source_dir = ROOT / "source"
    explicit = explicit_taskwait_count(source_dir)
    failures = 0
    omp_texts, acc_texts = preprocess_tree(args, source_dir, work, "production")
    counts, problems = queue_counts(omp_texts, acc_texts, explicit)
    problems += boundary_problems(omp_texts) + order_problems(omp_texts)
    baseline = set(problems)
    failures += bool(problems)
    summary = " ".join(f"{k}={v}" for k, v in counts.items()) + f" explicit_taskwaits={explicit}"
    print(f"DIRECTIVES {'production':12s} {'PASS' if not problems else 'FAIL'} {summary}")
    for problem in problems[:20]:
        print(f"  {problem}")

    # Negative controls on scratch copies of the source tree.
    macros = (source_dir / "xnet_macros.fh").read_text()
    integrate = (source_dir / "xnet_integrate.F90").read_text()
    linalg = (source_dir / "xnet_linalg.F90").read_text()
    api = (source_dir / "xnet_api.F90").read_text()
    jacobian = (source_dir / "xnet_jacobian_dense.F90").read_text()
    data = (source_dir / "xnet_data.F90").read_text()
    async_line = "#define XASYNC(N)          nowait depend(inout:N)"
    wait_update = re.search(r"!XDIR XUPDATE XWAIT\(gpu_queue\) &", integrate)
    if async_line not in macros or wait_update is None:
        raise SystemExit("queue macro or waiting update not found as expected")
    mutants = {
        "no_depend": {"xnet_macros.fh": macros.replace(async_line, "#define XASYNC(N)          nowait")},
        "no_wait": {"xnet_integrate.F90": integrate[:wait_update.start()] + "!XDIR XUPDATE &"
                    + integrate[wait_update.end():]},
        "no_lu_wait": {"xnet_linalg.F90": drop_taskwait(linalg, "Subroutine LUDecomp(")},
        "no_bksub_wait": {"xnet_linalg.F90": drop_taskwait(linalg, "Subroutine LUBksubBatched_GPU(")},
        "branch_wait": {"xnet_linalg.F90": in_routine(
            linalg, "Subroutine LUBksubBatched_GPU(",
            "      lpiv = .true.\n    EndIf\n\n#if defined(XNET_OMP_OL)\n",
            "      lpiv = .true.\n\n#if defined(XNET_OMP_OL)\n", "#endif\n", "#endif\n    EndIf\n")},
        "no_stream_sync": {"xnet_linalg.F90": in_routine(
            linalg, "Subroutine LUBksubBatched_GPU(", "    Call stream_sync( stream )\n", "")},
        "no_map_join": {"xnet_jacobian_dense.F90": drop_taskwait(jacobian, "Subroutine jacobian_initialize(")},
        "no_diag_join": {"xnet_jacobian_dense.F90": in_routine(
            jacobian, "Subroutine jacobian_decomp(", "      Call stream_sync(stream)\n", "")},
        "no_warning_join": {"xnet_integrate.F90": in_routine(
            integrate, "Subroutine update_iweak(", "    !XDIR XWAIT_QUEUE(gpu_queue)\n", "")},
        "no_lifetime_join": {"xnet_integrate.F90": drop_taskwait(integrate, "Subroutine cross_sect(")},
        "late_gg_join": {"xnet_data.F90": in_routine(
            data, "Subroutine nuclear_data_finalize", "      !XDIR XWAIT_QUEUE(gpu_queue)\n      Deallocate (gg,dlngdt9)",
            "      Deallocate (gg,dlngdt9)\n      !XDIR XWAIT_QUEUE(gpu_queue)")},
        "late_loss_join": {"xnet_api.F90": in_routine(
            api, "Subroutine evolve_batch(", "    !XDIR XWAIT_QUEUE(gpu_queue)\n    Deallocate (loss_work)",
            "    Deallocate (loss_work)\n    !XDIR XWAIT_QUEUE(gpu_queue)")},
        "api_join": {"xnet_api.F90": in_routine(
            api, "Subroutine evolve_batch(",
            "    EndIf\n    ! With host arrays, OpenMP offload runs the loops above as deferred host target tasks.\n"
            "    !XDIR XWAIT_QUEUE(gpu_queue)\n",
            "      !XDIR XWAIT_QUEUE(gpu_queue)\n    EndIf\n")},
    }
    for name, replacements in mutants.items():
        scratch = work / f"scratch-{name}"
        scratch.mkdir(exist_ok=True)
        for path in list(source_dir.glob("*.F90")) + list(source_dir.glob("*.fh")):
            (scratch / path.name).write_text(replacements.get(path.name, path.read_text()))
        omp_texts, acc_texts = preprocess_tree(args, scratch, work, f"mutant-{name}")
        # Count the scratch tree's own library taskwaits so only the ordering checks can reject it.
        _, problems = queue_counts(omp_texts, acc_texts, explicit_taskwait_count(scratch))
        problems = [problem for problem in problems + boundary_problems(omp_texts) + order_problems(omp_texts) if problem not in baseline]
        expected_problem = {
            "no_map_join": "device mapping lookup without a queue join",
            "no_diag_join": "LU diagnostic transfer without a stream join",
            "no_warning_join": "host warning reduction read without a queue join",
            "no_lifetime_join": "local mapping release not joined before return",
            "late_gg_join": "mapped arrays deallocated before a queue join",
            "late_loss_join": "mapped loss storage deallocated before a queue join",
        }.get(name)
        if expected_problem:
            problems = [problem for problem in problems if expected_problem in problem]
        failures += not problems
        state = f"DETECTED ({len(problems)} problems): {problems[0]}" if problems else "NOT DETECTED"
        print(f"DIRECTIVES {name:12s} {state}")
    return failures


def probe_result(run, variant, mode, args):
    """Validate the probe's observations independently of its printed verdict."""
    records = re.findall(r"^XNET_TASK_PROBE (\S+) +(.+)$", run.stdout, re.M)
    fields = dict(records)
    if len(fields) != len(records):
        raise ValueError("duplicate probe result fields")
    form, found, control = variant.partition("_no_")
    expected = {
        "form_control": [form, "no_" + control if found else "none"],
        "mode": [mode],
        "delay_generations": [str(args.delay), str(args.generations)],
        "host_threads": [str(args.threads if mode == "team" else 1)],
    }
    for name, values in expected.items():
        if fields.get(name, "").split() != values:
            raise ValueError(f"unexpected {name}: {fields.get(name)!r}")
    if fields.get("offloaded") not in ("T", "F"):
        raise ValueError("missing or invalid offload observation")
    if args.require_offload and fields["offloaded"] != "T":
        raise ValueError("GPU offload was required")
    try:
        stale, elements, first = map(int, fields.get("stale_generations_elements_first", "").split())
    except ValueError as error:
        raise ValueError("missing or malformed stale counts") from error
    if (stale, elements, first) == (0, 0, 0):
        ordered, status = "PASS", 0
    elif (0 < stale <= args.generations and stale <= elements <= stale * PROBE_ELEMENTS
          and 1 <= first <= args.generations - stale + 1):
        ordered, status = "FAIL", 1
    else:
        raise ValueError("contradictory stale counts")
    if fields.get("ordered") != ordered or run.returncode != status:
        raise ValueError(f"observations require {ordered} and exit {status}, got exit {run.returncode}")
    return fields, ordered


def probe_checks(args, work):
    """Build and run the probe variants; return (failures, undetected negative controls)."""
    failures, undetected, passed = 0, 0, set()
    launcher = shlex.split(args.launcher) if args.launcher else []
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OMP_DYNAMIC="FALSE")
    if args.require_offload:
        env["OMP_TARGET_OFFLOAD"] = "MANDATORY"
    for variant, defines in VARIANTS.items():
        directory = work / variant
        directory.mkdir()
        source = directory / "task_order_probe.f90"
        preprocess(args.cpp, PROBE, ["-DXNET_OMP_OL"] + defines, source, ROOT / "source", args.cray_filter)
        executable = directory / "task_order_probe"
        build = subprocess.run([args.fc, *shlex.split(args.fflags), str(source), "-o", str(executable)],
                               cwd=directory, text=True, capture_output=True, check=False)
        (directory / "build.log").write_text(build.stdout + build.stderr)
        if build.returncode != 0 or not executable.is_file() or not os.access(executable, os.X_OK):
            print(f"PROBE {variant:16s} BUILD FAILED exit={build.returncode} (see {directory / 'build.log'})")
            failures += 1
            continue
        for mode in ("team", "direct"):
            command = [*launcher, str(executable), mode, str(args.delay), str(args.generations)]
            run = subprocess.run(command, cwd=directory, env=env, text=True, capture_output=True,
                                 timeout=args.timeout, check=False)
            log = run.stdout + run.stderr + f"\nPROCESS_EXIT_STATUS {run.returncode}\n"
            (directory / f"{mode}.log").write_text(log)
            try:
                fields, ordered = probe_result(run, variant, mode, args)
            except ValueError as error:
                print(f"PROBE {variant:16s} {mode:6s} INVALID RESULT: {error}")
                failures += 1
                continue
            stale = "/".join(fields.get("stale_generations_elements_first", "?").split())
            timing = "/".join(fields.get("enqueue_join_seconds", "?").split())
            summary = (f"offloaded={fields.get('offloaded', '?')} threads={fields.get('host_threads', '?')} "
                       f"stale/elements/first={stale} enqueue/join_s={timing}")
            if variant in ORDERED_VARIANTS:
                failures += ordered != "PASS"
                if ordered == "PASS":
                    passed.add((variant, mode))
                print(f"PROBE {variant:16s} {mode:6s} {'PASS' if ordered == 'PASS' else 'FAIL'} {summary}")
            elif (CONTROL_REFERENCE[variant], mode) not in passed:
                undetected += 1
                print(f"PROBE {variant:16s} {mode:6s} NO REFERENCE ({CONTROL_REFERENCE[variant]} failed) {summary}")
            elif ordered == "FAIL":
                print(f"PROBE {variant:16s} {mode:6s} DETECTED {summary}")
            else:
                undetected += 1
                print(f"PROBE {variant:16s} {mode:6s} NOT DETECTED (inconclusive) {summary}")
    return failures, undetected


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--work-dir", type=Path, required=True, help="new or empty scratch directory")
    parser.add_argument("--fc", default="gfortran", help="Fortran compiler for the probe")
    parser.add_argument("--fflags", default="-O2 -fopenmp -ffree-line-length-none",
                        help="probe compiler flags, including the OpenMP offload options")
    parser.add_argument("--cpp", default="cpp", help="C preprocessor used by the XNet build")
    parser.add_argument("--cray-filter", action="store_true",
                        help="preprocess through make/crayftn_cpp.sh, as Cray OpenMP-offload builds do")
    parser.add_argument("--launcher", default="", help="command prefix for probe runs, for example srun options")
    parser.add_argument("--threads", type=int, default=4, help="OMP_NUM_THREADS for the probe runs")
    parser.add_argument("--delay", type=int, default=20000, help="loop delay iterations per element")
    parser.add_argument("--generations", type=int, default=20)
    parser.add_argument("--timeout", type=float, default=300.0, help="seconds allowed for each probe run")
    parser.add_argument("--skip-probe", action="store_true", help="run only the directive inspection")
    parser.add_argument("--require-detection", action="store_true",
                        help="fail when a negative control is not detected at run time")
    parser.add_argument("--require-offload", action="store_true",
                        help="require execution on a GPU for every probe process")
    args = parser.parse_args()
    if min(args.threads, args.delay, args.generations) < 1:
        parser.error("threads, delay and generations must be positive")
    if args.skip_probe and (args.require_detection or args.require_offload):
        parser.error("runtime requirements need the runtime probe")
    work = args.work_dir.resolve()
    if work.exists() and (not work.is_dir() or any(work.iterdir())):
        parser.error("--work-dir must be new or empty")
    work.mkdir(parents=True, exist_ok=True)
    print(f"Task-order checks in {work}", flush=True)
    failures = directive_checks(args, work)
    undetected = 0
    if not args.skip_probe:
        probe_failures, undetected = probe_checks(args, work)
        failures += probe_failures
    if args.require_detection:
        failures += undetected
    print(f"TASK_ORDER_CHECKS {'PASS' if failures == 0 else 'FAIL'} "
          f"failures={failures} undetected_runtime_controls={undetected}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
