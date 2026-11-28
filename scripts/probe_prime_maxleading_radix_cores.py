#!/usr/bin/env python3
"""Probe the maximal-leading-one complete-radix family for one prime.

For fixed modulus ``p`` and radix width ``w``, a sorted complete basis sums to
``p`` and covers every integer in ``[0,p]``.  Requiring the largest feasible
number of initial unit weights often reduces tens of thousands of complete
bases to a very small exact family.  This driver tests that family on a small
semantic core; every reported closure is still verified by the CEGAR solver.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import subprocess
import sys

from sympy import isprime

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import _complete_basis_partitions


def exact_leading_one_complete_bases(
    modulus: int, width: int, count: int,
) -> tuple[tuple[int, ...], ...]:
  """Enumerate complete sum-``modulus`` bases with exactly ``count`` ones."""
  if not 0 <= count <= width:
    raise ValueError("leading-one count must lie between zero and width")
  if count == width:
    return ((1,) * width,) if modulus == width else ()
  if count == 0:
    return ()  # A positive complete sequence necessarily starts with one.
  return tuple(_complete_basis_partitions(
    modulus - count,
    width - count,
    2,
    count,
    (1,) * count,
  ))


def maximal_leading_one_complete_bases(
    modulus: int, width: int,
) -> tuple[int, tuple[tuple[int, ...], ...]]:
  """Return the largest nonempty leading-one layer and all bases in it."""
  for count in range(width, 0, -1):
    bases = exact_leading_one_complete_bases(modulus, width, count)
    if bases:
      return count, bases
  return 0, ()


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--width", type=int, required=True)
  parser.add_argument("--leading-ones", type=int)
  parser.add_argument("--core-size", type=int, default=12)
  parser.add_argument("--max-candidates", type=int)
  parser.add_argument("--workers", type=int, default=4)
  parser.add_argument("--threads-per-worker", type=int, default=2)
  parser.add_argument("--iterations", type=int, default=100000)
  parser.add_argument("--timeout", type=float, default=900)
  parser.add_argument("--seed", type=int, default=29000)
  parser.add_argument("--structural-clause-batch", type=int, default=1)
  parser.add_argument(
    "--balanced-flip-half-sizes", type=int, nargs="+", default=(3, 4, 5),
  )
  parser.add_argument("--no-shrink-farkas", action="store_true")
  parser.add_argument(
    "--operand-swap-symmetry", action="store_true",
    help=(
      "also restrict coefficients and chosen representatives to be swap-"
      "equivariant; SAT remains a valid certificate, but UNSAT is restricted"
    ),
  )
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()
  if not isprime(args.modulus):
    parser.error("modulus must be prime")
  if args.width < (args.modulus - 1).bit_length():
    parser.error("width cannot represent every residue")
  if not 1 <= args.core_size < args.modulus:
    parser.error("core size must lie in 1..p-1")
  if args.workers < 1 or args.threads_per_worker < 1:
    parser.error("worker and thread counts must be positive")
  if args.structural_clause_batch < 1:
    parser.error("structural clause batch must be positive")
  if not args.balanced_flip_half_sizes or any(
      size < 1 for size in args.balanced_flip_half_sizes
  ):
    parser.error("balanced-flip half-sizes must be positive")

  if args.leading_ones is None:
    leading, bases = maximal_leading_one_complete_bases(
      args.modulus, args.width
    )
  else:
    leading = args.leading_ones
    bases = exact_leading_one_complete_bases(
      args.modulus, args.width, leading
    )
  if args.max_candidates is not None:
    bases = bases[:args.max_candidates]
  if not bases:
    parser.error("the requested complete-radix layer is empty")

  output_directory = args.output_directory
  output_directory.mkdir(parents=True, exist_ok=True)
  python = ROOT / ".venv" / "bin" / "python"
  if not python.exists():
    python = Path(sys.executable)
  active_lefts = ",".join(map(str, range(1, args.core_size + 1)))
  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(index_basis):
    index, basis = index_basis
    basis_text = ",".join(map(str, basis))
    checkpoint = output_directory / f"candidate{index:03d}.json"
    command = [
      str(python), "scripts/search_modular_codebook_cegar.py",
      str(args.modulus), "--target", "1",
      "--left-basis", basis_text, "--right-basis", basis_text,
      "--auxiliary-bits", "0",
      "--semantic-lefts", active_lefts,
      "--iterations", str(args.iterations), "--timeout", str(args.timeout),
      "--seed", str(args.seed + index), "--master", "sat",
      "--theory-backend", "gurobi",
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", "5",
      "--balanced-flip-half-sizes",
      *map(str, args.balanced_flip_half_sizes),
      "--structural-clause-batch", str(args.structural_clause_batch),
      "--checkpoint", str(checkpoint), "--checkpoint-every", "25",
    ]
    if args.no_shrink_farkas:
      command.append("--no-shrink-farkas")
    else:
      command.extend(("--shrink-farkas-every", "4"))
    if args.operand_swap_symmetry:
      command.append("--operand-swap-symmetry")
    with checkpoint.with_suffix(".log").open("ab") as stream:
      completed = subprocess.run(
        command, cwd=ROOT, env=environment,
        stdout=stream, stderr=subprocess.STDOUT, check=False,
      )
    outcome = (
      json.loads(checkpoint.read_text(encoding="utf-8"))
      if checkpoint.exists() else {"status": "process_failure"}
    )
    return {
      "candidate": index,
      "basis": list(basis),
      "returncode": completed.returncode,
      "status": outcome.get("status"),
      "iterations": outcome.get("iterations"),
      "active_semantics": outcome.get("active_semantic_count"),
      "closure_size": outcome.get("closure_size"),
      "structural_clauses": outcome.get("structural_clauses"),
      "clause_kind_counts": outcome.get("clause_kind_counts"),
      "loop_seconds": outcome.get("loop_seconds"),
      "maximum_absolute_coefficient": max(
        map(abs, outcome.get("coefficients", ())), default=None
      ),
      "checkpoint": checkpoint.as_posix(),
    }

  manifest = output_directory / "manifest.json"
  records = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {
      pool.submit(run, item): item for item in enumerate(bases)
    }
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      save(manifest, {
        "format": "cryptoqubo.maxleading-prime-core-probe.v1",
        "modulus": args.modulus,
        "width": args.width,
        "leading_ones": leading,
        "family_size": len(bases),
        "active_lefts": list(range(1, args.core_size + 1)),
        "operand_swap_symmetry": args.operand_swap_symmetry,
        "completed": sorted(records, key=lambda item: item["candidate"]),
      })
      print(json.dumps(record), flush=True)


if __name__ == "__main__":
  main()
