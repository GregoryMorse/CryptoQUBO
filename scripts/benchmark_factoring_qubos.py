"""Resource-guarded structural benchmarks for factoring QUBO builders."""

from __future__ import annotations

import argparse
import json
import multiprocessing
import os
import queue
import random
import sys
import time
from pathlib import Path

from sympy import nextprime

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))


METHODS = (
    "gradeschool",
    "karatsuba",
    "toom2",
    "toom3_gmp",
    "toom3_cook",
    "toom4",
    "toom4_cook",
    "crt",
    "crt_square",
    "crt_square_catalog",
    "montgomery",
    "difference_squares",
)
_MEMORY_JOB_HANDLE = None


def _install_process_memory_limit(memory_limit_bytes: int) -> None:
    """Install a hard address-space/process-memory limit in the worker."""
    if os.name != "nt":
        import resource

        resource.setrlimit(
            resource.RLIMIT_AS, (memory_limit_bytes, memory_limit_bytes)
        )
        return

    import ctypes
    from ctypes import wintypes

    class IO_COUNTERS(ctypes.Structure):
        _fields_ = [
            ("ReadOperationCount", ctypes.c_uint64),
            ("WriteOperationCount", ctypes.c_uint64),
            ("OtherOperationCount", ctypes.c_uint64),
            ("ReadTransferCount", ctypes.c_uint64),
            ("WriteTransferCount", ctypes.c_uint64),
            ("OtherTransferCount", ctypes.c_uint64),
        ]

    class BASIC_LIMIT_INFORMATION(ctypes.Structure):
        _fields_ = [
            ("PerProcessUserTimeLimit", ctypes.c_int64),
            ("PerJobUserTimeLimit", ctypes.c_int64),
            ("LimitFlags", wintypes.DWORD),
            ("MinimumWorkingSetSize", ctypes.c_size_t),
            ("MaximumWorkingSetSize", ctypes.c_size_t),
            ("ActiveProcessLimit", wintypes.DWORD),
            ("Affinity", ctypes.c_size_t),
            ("PriorityClass", wintypes.DWORD),
            ("SchedulingClass", wintypes.DWORD),
        ]

    class EXTENDED_LIMIT_INFORMATION(ctypes.Structure):
        _fields_ = [
            ("BasicLimitInformation", BASIC_LIMIT_INFORMATION),
            ("IoInfo", IO_COUNTERS),
            ("ProcessMemoryLimit", ctypes.c_size_t),
            ("JobMemoryLimit", ctypes.c_size_t),
            ("PeakProcessMemoryUsed", ctypes.c_size_t),
            ("PeakJobMemoryUsed", ctypes.c_size_t),
        ]

    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    job = kernel32.CreateJobObjectW(None, None)
    if not job:
        raise OSError(ctypes.get_last_error(), "CreateJobObjectW failed")
    information = EXTENDED_LIMIT_INFORMATION()
    information.BasicLimitInformation.LimitFlags = 0x100
    information.ProcessMemoryLimit = memory_limit_bytes
    if not kernel32.SetInformationJobObject(
        job, 9, ctypes.byref(information), ctypes.sizeof(information)
    ):
        raise OSError(
            ctypes.get_last_error(), "SetInformationJobObject failed"
        )
    if not kernel32.AssignProcessToJobObject(
        job, kernel32.GetCurrentProcess()
    ):
        # Hosted Windows processes are commonly already in a non-breakaway
        # job. The parent still enforces the cap by polling working-set size.
        kernel32.CloseHandle(job)
        return
    global _MEMORY_JOB_HANDLE
    _MEMORY_JOB_HANDLE = job


def deterministic_prime_pair(modulus_bits: int, seed: int) -> tuple[int, int]:
    """Return reproducible random-looking primes with an exact product width."""
    if modulus_bits < 4:
        raise ValueError("modulus_bits must be at least 4")
    rng = random.Random((seed << 16) ^ modulus_bits)
    left_bits = (modulus_bits + 1) // 2
    right_bits = modulus_bits // 2
    while True:
        left = nextprime(
            rng.getrandbits(left_bits - 1) | (1 << (left_bits - 1)) | 1
        )
        right = nextprime(
            rng.getrandbits(right_bits - 1) | (1 << (right_bits - 1)) | 1
        )
        if (
            left.bit_length() == left_bits
            and right.bit_length() == right_bits
            and (left * right).bit_length() == modulus_bits
        ):
            return int(left), int(right)


def _build(
    method: str, left: int, right: int, basecase: int, blocksize: int
) -> dict:
    from sat_qubo.factoring_qubo import (
        check_bqm,
        get_crt_factoring_qubo,
        get_crt_factoring_qubo_sqr,
        get_montgomery_factoring_qubo,
        get_multiplication_factoring_qubo,
        get_qubo_metrics,
        load_num,
        num_to_num_limit_pow2,
    )

    target = left * right
    started = time.perf_counter()
    if method in {
        "gradeschool",
        "karatsuba",
        "toom2",
        "toom3_gmp",
        "toom3_cook",
        "toom4",
        "toom4_cook",
    }:
        pvars, qvars, bqm, const, submap, subidx = (
            get_multiplication_factoring_qubo(
                target,
                left.bit_length(),
                right.bit_length(),
                method=method,
                basecase=basecase,
                blocksize=blocksize,
            )
        )
        witness = {**load_num(pvars, left), **load_num(qvars, right)}
    elif method == "crt":
        pvars, qvars, _, bqm, const, submap, subidx = (
            get_crt_factoring_qubo(
                left, right, fallback_blocksize=blocksize
            )
        )
        witness = {**load_num(pvars, left), **load_num(qvars, right)}
    elif method in {"crt_square", "crt_square_catalog"}:
        pvars, qvars, pcoeffs, qcoeffs, bqm, const, submap, subidx = (
            get_crt_factoring_qubo_sqr(
                left,
                right,
                mulsquare=method == "crt_square",
            )
        )
        pvalue = abs(right - left) // 2
        qvalue = (right + left) // 2
        witness = {
            **load_num(
                pvars, num_to_num_limit_pow2(pvalue, pcoeffs)
            ),
            **load_num(
                qvars, num_to_num_limit_pow2(qvalue, qcoeffs)
            ),
        }
    else:
        unique = method == "difference_squares"
        pvars, qvars, _, bqm, const, submap, subidx = (
            get_montgomery_factoring_qubo(
                left, right, uniquediff=unique
            )
        )
        pvalue = (right + left) // 2
        qvalue = abs(right - left) // 2
        witness = {
            **load_num(pvars, pvalue),
            **load_num(qvars, qvalue),
        }
    build_seconds = time.perf_counter() - started
    checked = time.perf_counter()
    check_bqm(witness, bqm, const, submap)
    check_seconds = time.perf_counter() - checked
    return {
        **get_qubo_metrics(bqm, pvars + qvars),
        "substitution_index": subidx,
        "constant": const,
        "build_seconds": build_seconds,
        "witness_check_seconds": check_seconds,
        "witness_verified": True,
    }


def _worker(
    result_queue, method, left, right, basecase, blocksize,
    memory_limit_bytes,
):
    try:
        _install_process_memory_limit(memory_limit_bytes)
        result_queue.put(
            ("ok", _build(method, left, right, basecase, blocksize))
        )
    except BaseException as error:
        import traceback

        result_queue.put(
            (
                "error",
                {
                    "error_type": type(error).__name__,
                    "error": str(error),
                    "traceback": traceback.format_exc(),
                },
            )
        )


def run_guarded(
    method: str,
    left: int,
    right: int,
    basecase: int,
    blocksize: int,
    memory_limit_bytes: int,
    timeout_seconds: float,
) -> dict:
    context = multiprocessing.get_context("spawn")
    result_queue = context.Queue()
    process = context.Process(
        target=_worker,
        args=(
            result_queue,
            method,
            left,
            right,
            basecase,
            blocksize,
            memory_limit_bytes,
        ),
    )
    process.start()
    started = time.perf_counter()
    peak_rss = 0
    try:
        import psutil

        monitored = psutil.Process(process.pid)
    except (ImportError, OSError):
        monitored = None
    windows_rss = None
    if monitored is None and os.name == "nt":
        import ctypes
        from ctypes import wintypes

        class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
            _fields_ = [
                ("cb", wintypes.DWORD),
                ("PageFaultCount", wintypes.DWORD),
                ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t),
            ]

        counters = PROCESS_MEMORY_COUNTERS()
        counters.cb = ctypes.sizeof(counters)
        psapi = ctypes.WinDLL("psapi", use_last_error=True)

        def windows_rss():
            if psapi.GetProcessMemoryInfo(
                int(process.sentinel),
                ctypes.byref(counters),
                ctypes.sizeof(counters),
            ):
                return counters.WorkingSetSize
            return 0
    status = None
    payload = None
    while process.is_alive():
        elapsed = time.perf_counter() - started
        if monitored is not None:
            try:
                rss = monitored.memory_info().rss
                rss += sum(
                    child.memory_info().rss
                    for child in monitored.children(recursive=True)
                )
                peak_rss = max(peak_rss, rss)
            except (OSError, psutil.Error):
                pass
        elif windows_rss is not None:
            peak_rss = max(peak_rss, windows_rss())
        if peak_rss > memory_limit_bytes:
            status = "memory_limit"
            payload = {
                "error": (
                    f"worker exceeded {memory_limit_bytes / (1 << 30):.2f} GiB"
                )
            }
            process.terminate()
            break
        if elapsed > timeout_seconds:
            status = "timeout"
            payload = {"error": f"worker exceeded {timeout_seconds:g} seconds"}
            process.terminate()
            break
        process.join(0.02)
    process.join(5)
    if status is None:
        try:
            status, payload = result_queue.get_nowait()
        except queue.Empty:
            status, payload = "error", {
                "error": f"worker exited with code {process.exitcode}"
            }
    return {
        "status": status,
        "peak_rss_bytes": peak_rss,
        "wall_seconds": time.perf_counter() - started,
        **payload,
    }


def markdown_table(records: list[dict]) -> str:
    columns = (
        "bits",
        "method",
        "status",
        "variables",
        "auxiliary_variables",
        "max_abs_coefficient",
        "quadratic_terms",
        "build_seconds",
        "peak_rss_bytes",
    )
    lines = [
        "# Factoring QUBO structural benchmarks",
        "",
        "| " + " | ".join(columns) + " |",
        "|" + "|".join("---" for _ in columns) + "|",
    ]
    for record in records:
        lines.append(
            "| "
            + " | ".join(str(record.get(column, "—")) for column in columns)
            + " |"
        )
    lines.extend(
        (
            "",
            "Every successful row includes a zero-energy check of the known "
            "factor witness. A limited row is not an extrapolated result.",
            "",
        )
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bits", type=int, nargs="+", default=[1024, 2048, 4096])
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=METHODS)
    parser.add_argument("--seed", type=int, default=0xC0DEC0DE)
    parser.add_argument("--basecase", type=int, default=18)
    parser.add_argument("--blocksize", type=int, default=1)
    parser.add_argument("--memory-gib", type=float, default=3.0)
    parser.add_argument("--timeout", type=float, default=900.0)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("research_results/factoring_qubo_benchmarks.json"),
    )
    args = parser.parse_args()

    records = []
    for bits in args.bits:
        left, right = deterministic_prime_pair(bits, args.seed)
        for method in args.methods:
            print(f"benchmarking {bits}-bit {method}", flush=True)
            result = run_guarded(
                method,
                left,
                right,
                args.basecase,
                args.blocksize,
                int(args.memory_gib * (1 << 30)),
                args.timeout,
            )
            records.append(
                {
                    "bits": bits,
                    "method": method,
                    "left_bits": left.bit_length(),
                    "right_bits": right.bit_length(),
                    "target_sha256": __import__("hashlib").sha256(
                        str(left * right).encode("ascii")
                    ).hexdigest(),
                    **result,
                }
            )
            print(records[-1], flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    args.output.with_suffix(".md").write_text(
        markdown_table(records), encoding="utf-8"
    )


if __name__ == "__main__":
    multiprocessing.freeze_support()
    main()
