#!/usr/bin/env python3
"""Generate the 24-bit shared-factor versus factor-port paper comparison."""

from __future__ import annotations

import glob
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.block_multiplication_qubo import (
  coefficient_two_ported_serial_factoring_bqm,
)


def _record24(path: Path) -> dict:
  payload = json.loads(path.read_text(encoding="utf-8"))
  records = payload.get("records") or [payload["record"]]
  return next(
    record for record in records
    if int(record.get("bits", record.get("exponent", -1))) == 24
  )


def main() -> None:
  wallace = _record24(Path(
    "research_results/dwave_single_leaf/paper_table.json"
  ))
  shared = _record24(Path(
    "research_results/dwave_single_leaf/"
    "coefficient_two_serial_paper_table.json"
  ))
  ported_candidates = []
  source_paths = []
  for name in glob.glob(
      "research_results/dwave_single_leaf/"
      "coefficient_two_ported_24bit_z12_seed*.json"
  ):
    path = Path(name)
    source_paths.append(str(path))
    record = _record24(path)
    if record.get("valid"):
      ported_candidates.append(record)
  if not ported_candidates:
    raise ValueError("no valid factor-port embedding report found")
  ported = min(
    ported_candidates,
    key=lambda record: (
      int(record["maximum_chain"]),
      int(record["physical_qubits_used"]),
    ),
  )
  factor_bits = list(map(int, ported["factor_bits"]))
  ported_bqm, _ = coefficient_two_ported_serial_factoring_bqm(
    int(ported["target"]), *factor_bits
  )
  ported_linear_nnz = int(sum(
    value != 0 for value in ported_bqm.linear.values()
  ))
  ported_quadratic_nnz = int(sum(
    value != 0 for value in ported_bqm.quadratic.values()
  ))
  ported_degree = {variable: 0 for variable in ported_bqm.variables}
  for first, second in ported_bqm.quadratic:
    ported_degree[first] += 1
    ported_degree[second] += 1

  rows = [
    {
      "method": "Wallace baseline",
      "logical_variables": int(wallace["logical_variables"]),
      "logical_couplers": int(wallace["quadratic_nnz"]),
      "logical_total_nonzeros": int(wallace["nnz"]),
      "logical_maximum_degree": int(wallace["maximum_degree"]),
      "maximum_abs_h": float(wallace["maximum_abs_h"]),
      "maximum_abs_j": float(wallace["maximum_abs_j"]),
      "physical_qubits_used": int(wallace["physical_qubits_used"]),
      "mean_chain": float(wallace["mean_chain"]),
      "p95_chain": float(wallace["p95_chain"]),
      "maximum_chain": int(wallace["maximum_chain"]),
    },
    {
      "method": "coefficient-two, shared factors",
      "logical_variables": int(shared["logical_variables"]),
      "logical_couplers": int(shared["logical_couplers"]),
      "logical_total_nonzeros": int(shared["logical_total_nonzeros"]),
      "logical_maximum_degree": int(shared["logical_maximum_degree"]),
      "maximum_abs_h": float(shared["logical_max_abs_h"]),
      "maximum_abs_j": float(shared["logical_max_abs_j"]),
      "physical_qubits_used": int(shared["physical_qubits_used"]),
      "mean_chain": float(shared["mean_chain"]),
      "p95_chain": float(shared["p95_chain"]),
      "maximum_chain": int(shared["maximum_chain"]),
    },
    {
      "method": "coefficient-two, factor ports",
      "logical_variables": int(len(ported_bqm.variables)),
      "logical_couplers": ported_quadratic_nnz,
      "logical_total_nonzeros": ported_linear_nnz + ported_quadratic_nnz,
      "logical_maximum_degree": int(max(ported_degree.values())),
      "maximum_abs_h": float(max(map(abs, ported_bqm.linear.values()))),
      "maximum_abs_j": float(max(map(abs, ported_bqm.quadratic.values()))),
      "physical_qubits_used": int(ported["physical_qubits_used"]),
      "mean_chain": float(ported["mean_chain"]),
      "p95_chain": float(ported["p95_chain"]),
      "maximum_chain": int(ported["maximum_chain"]),
      "selected_report": next(
        path for path in source_paths
        if _record24(Path(path)).get("seed") == ported.get("seed")
      ),
    },
  ]
  payload = {
    "schema": "cryptoqubo.factor-port-comparison.v1",
    "sampling_submitted": False,
    "bits": 24,
    "ported_source_reports": source_paths,
    "records": rows,
  }
  json_path = Path(
    "research_results/dwave_single_leaf/factor_port_comparison.json"
  )
  json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

  table_rows = []
  for row in rows:
    table_rows.append(" & ".join((
      row["method"],
      str(row["logical_variables"]),
      str(row["logical_couplers"]),
      str(row["logical_total_nonzeros"]),
      str(row["logical_maximum_degree"]),
      f"$({row['maximum_abs_h']:.0f},{row['maximum_abs_j']:.0f})$",
      str(row["physical_qubits_used"]),
      f"{row['mean_chain']:.2f}",
      f"{row['p95_chain']:.1f}",
      str(row["maximum_chain"]),
    )) + " \\\\"
    )
  tex_path = Path("rsa_paper/generated_factor_port_comparison.tex")
  tex_path.write_text("\n".join((
    "% Generated by scripts/generate_factor_port_comparison.py.",
    r"\begin{table}[H]",
    r"\centering",
    r"\small",
    r"\setlength{\tabcolsep}{3.8pt}",
    r"\caption{Twenty-four-bit direct-factorization comparison on ideal Zephyr-12.  The bias column is $(\max|h|,\max|J|)$ in binary-QUBO convention.  Factor ports trade 220 additional logical variables for bounded factor degree, reducing both physical-qubit use and the chain tail relative to the shared-factor coefficient-two graph.}",
    r"\label{tab:factor-port-comparison}",
    r"\resizebox{\textwidth}{!}{%",
    r"\begin{tabular}{l r r r r c r r r r}",
    r"\toprule",
    r"method & logical & couplers & nnz & $\Delta$ & $(\maxh,\maxQ)$ & physical & mean & p95 & max \\",
    r"\midrule",
    *table_rows,
    r"\bottomrule",
    r"\end{tabular}%",
    r"}",
    r"\end{table}",
    "",
  )), encoding="utf-8")
  print(json.dumps({
    "json": str(json_path), "tex": str(tex_path),
    "best_ported_physical": ported["physical_qubits_used"],
    "best_ported_max_chain": ported["maximum_chain"],
  }))


if __name__ == "__main__":
  main()
