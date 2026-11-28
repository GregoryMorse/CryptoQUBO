#!/usr/bin/env python3
"""Search for one unrestricted auxiliary beyond inferred carry-state bits."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from compiler.layered_potential_qubo import (
  boundary_refinement_partition,
  layered_auxiliary_truth_columns,
  make_layered_transition_system,
)
from compiler.potential_qubo import discover_block_transition_system
from compiler.refinement_cegar_qubo import synthesize_one_bit_refinement_qubo
from compiler.refinement_cegar_qubo import OneBitRefinementConflict

from discover_multiplication_potential import layout, multiplication_relation


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("--first-bits", type=int, default=3)
  parser.add_argument("--second-bits", type=int, default=3)
  parser.add_argument("--time-limit", type=float, default=300)
  parser.add_argument(
    "--refine-boundary", type=int,
    help="restrict the free bit to histories visible at this boundary",
  )
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--output", type=Path)
  parser.add_argument(
    "--resume-conflicts", type=Path,
    help="reuse exact conflicts from an earlier refinement result JSON",
  )
  args = parser.parse_args()

  relation = multiplication_relation(args.first_bits, args.second_bits)
  source = discover_block_transition_system(
    relation, layout(args.first_bits, args.second_bits)
  )
  layered = make_layered_transition_system(source)
  scaffold = layered_auxiliary_truth_columns(layered)
  partition = None
  if args.refine_boundary is not None:
    partition = boundary_refinement_partition(source, args.refine_boundary)
  inherited = ()
  if args.resume_conflicts is not None:
    previous = json.loads(args.resume_conflicts.read_text())
    inherited = tuple(
      OneBitRefinementConflict(
        tuple(tuple(choice) for choice in conflict["choices"]),
        tuple(conflict["lower_rows"]),
      )
      for conflict in previous["conflicts"]
    )

  def progress(_event, data):
    conflicts = int(data["conflicts"])
    if conflicts <= 10 or conflicts % 100 == 0:
      print(json.dumps(data), flush=True)

  result = synthesize_one_bit_refinement_qubo(
    relation,
    2 * (args.first_bits + args.second_bits),
    scaffold,
    refinement_partition=partition,
    initial_conflicts=inherited,
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    progress=progress,
  )
  record = asdict(result)
  record.update({
    "first_bits": args.first_bits,
    "second_bits": args.second_bits,
    "boundary_widths": layered.boundary_widths,
    "scaffold_auxiliaries": len(scaffold),
    "refine_boundary": args.refine_boundary,
    "refinement_groups": (
      len({partition[row] for row, _states in source.true_row_states})
      if partition is not None else len(source.true_row_states)
    ),
    "inherited_conflicts": len(inherited),
  })
  rendered = json.dumps(record, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered)
    print(args.output)


if __name__ == "__main__":
  main()
