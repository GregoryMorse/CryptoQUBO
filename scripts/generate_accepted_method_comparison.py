#!/usr/bin/env python3
"""Generate the accepted 24-bit annealer-method comparison table."""

from __future__ import annotations

import glob
import json
from pathlib import Path
import sys
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.block_multiplication_qubo import (
  carry_save_catalog_crt_factoring_bqm,
  carry_save_karatsuba_factoring_bqm,
  coefficient_two_ported_serial_factoring_bqm,
)
from sat_qubo.factoring_qubo import get_crt_factoring_qubo
from scripts.analyze_dwave_crt_factoring import _dimod_bqm


def _records(patterns: tuple[str, ...]) -> list[dict[str, Any]]:
  result = []
  for pattern in patterns:
    for name in glob.glob(pattern):
      payload = json.loads(Path(name).read_text(encoding="utf-8"))
      result.extend(payload.get("records") or [payload.get("record")])
  return [record for record in result if record and int(record["bits"]) == 24]


def _accepted(record: dict[str, Any]) -> bool:
  return bool(
    record.get("valid", record.get("valid_embedding", False))
    and record.get("maximum_chain") is not None
    and int(record["maximum_chain"]) <= 7
  )


def _best(patterns: tuple[str, ...]) -> dict[str, Any]:
  accepted = [record for record in _records(patterns) if _accepted(record)]
  if not accepted:
    raise ValueError(f"no accepted 24-bit record in {patterns}")
  return min(accepted, key=lambda record: (
    int(record["maximum_chain"]),
    float(record["p95_chain"]),
    int(record["physical_qubits_used"]),
  ))


def _bqm_metrics(bqm) -> dict[str, Any]:
  degrees = {variable: bqm.degree(variable) for variable in bqm.variables}
  linear = sum(value != 0 for value in bqm.linear.values())
  quadratic = sum(value != 0 for value in bqm.quadratic.values())
  return {
    "logical_variables": len(bqm.variables),
    "logical_couplers": int(quadratic),
    "logical_total_nonzeros": int(linear + quadratic),
    "logical_maximum_degree": int(max(degrees.values(), default=0)),
    "maximum_abs_h": float(
      max(map(abs, bqm.linear.values()), default=0)
    ),
    "maximum_abs_j": float(
      max(map(abs, bqm.quadratic.values()), default=0)
    ),
  }


def main() -> None:
  wallace = _best((
    "research_results/dwave_single_leaf/wallace_ported_24*.json",
  ))
  coefficient_two = _best((
    "research_results/dwave_single_leaf/"
    "coefficient_two_ported_24bit_z12_seed*.json",
  ))
  crt = _best((
    "research_results/dwave_crt/factor_ported_24*.json",
  ))
  karatsuba = _best((
    "research_results/dwave_single_leaf/"
    "karatsuba_reuse_ported_24_chain7.json",
  ))
  carry_save_catalog_crt = _best((
    "research_results/dwave_crt/carry_save_catalog_signed_24_chain7.json",
  ))

  coefficient_bqm, _ = coefficient_two_ported_serial_factoring_bqm(
    int(coefficient_two["target"]),
    *map(int, coefficient_two["factor_bits"]),
  )
  karatsuba_bqm, _ = carry_save_karatsuba_factoring_bqm(
    int(karatsuba["target"]),
    len(karatsuba["left_radix"]),
    len(karatsuba["right_radix"]),
    basecase=7,
  )
  carry_save_catalog_crt_bqm, _ = carry_save_catalog_crt_factoring_bqm(
    int(carry_save_catalog_crt["target"]),
    *map(int, carry_save_catalog_crt["factor_bits"]),
    tuple(map(int, carry_save_catalog_crt["moduli"])),
  )
  pvars, qvars, _relations, sparse, constant, _submap, _subidx = (
    get_crt_factoring_qubo(
      int(crt["left_factor"]), int(crt["right_factor"]),
      factor_ports=True, maximum_abs_coefficient=64,
    )
  )
  del pvars, qvars
  crt_bqm = _dimod_bqm(sparse, constant)

  rows = [
    {
      "method": "factor-ported Wallace",
      **{
        "logical_variables": int(wallace["logical_variables"]),
        "logical_couplers": int(wallace["quadratic_nnz"]),
        "logical_total_nonzeros": int(wallace["nnz"]),
        "logical_maximum_degree": int(wallace["maximum_degree"]),
        "maximum_abs_h": float(wallace["maximum_abs_h"]),
        "maximum_abs_j": float(wallace["maximum_abs_j"]),
      },
      **{key: wallace[key] for key in (
        "physical_qubits_used", "mean_chain", "p95_chain", "maximum_chain",
      )},
    },
    {
      "method": "coefficient-two ported schoolbook",
      **_bqm_metrics(coefficient_bqm),
      **{key: coefficient_two[key] for key in (
        "physical_qubits_used", "mean_chain", "p95_chain", "maximum_chain",
      )},
    },
    {
      "method": "carry-save ported Karatsuba",
      **_bqm_metrics(karatsuba_bqm),
      **{key: karatsuba[key] for key in (
        "physical_qubits_used", "mean_chain", "p95_chain", "maximum_chain",
      )},
    },
    {
      "method": "carry-save catalog CRT",
      **_bqm_metrics(carry_save_catalog_crt_bqm),
      **{key: carry_save_catalog_crt[key] for key in (
        "physical_qubits_used", "mean_chain", "p95_chain", "maximum_chain",
      )},
    },
    {
      "method": "factor-ported bounded CRT",
      **_bqm_metrics(crt_bqm),
      **{key: crt[key] for key in (
        "physical_qubits_used", "mean_chain", "p95_chain", "maximum_chain",
      )},
    },
  ]
  if any(
      max(row["maximum_abs_h"], row["maximum_abs_j"]) > 64
      or int(row["maximum_chain"]) > 7
      for row in rows
  ):
    raise AssertionError("a rejected method entered the accepted comparison")

  json_path = Path(
    "research_results/dwave_single_leaf/accepted_method_comparison.json"
  )
  json_path.write_text(json.dumps({
    "schema": "cryptoqubo.accepted-annealer-method-comparison.v1",
    "bits": 24,
    "maximum_bias": 64,
    "maximum_chain": 7,
    "sampling_submitted": False,
    "records": rows,
  }, indent=2) + "\n", encoding="utf-8")

  table_rows = [
    " & ".join((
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
    )) + r" \\" for row in rows
  ]
  tex_path = Path("rsa_paper/generated_accepted_method_comparison.tex")
  tex_path.write_text("\n".join((
    "% Generated by scripts/generate_accepted_method_comparison.py.",
    r"\begin{table}[H]",
    r"\centering",
    r"\small",
    r"\setlength{\tabcolsep}{3.2pt}",
    r"\caption{Accepted complete 24-bit factorization QUBOs on ideal Zephyr-12. Every row satisfies $\max(|h|,|Q|)\leq64$, maximum chain at most seven, and uses fewer than 4,800 physical qubits. The bias pair is $(\max|h|,\max|Q|)$ in binary-QUBO convention. No QPU samples were submitted.}",
    r"\label{tab:accepted-method-comparison}",
    r"\resizebox{\textwidth}{!}{%",
    r"\begin{tabular}{l r r r r c r r r r}",
    r"\toprule",
    r"method & logical & couplers & nnz & $\Delta$ & bias & physical & mean & p95 & max \\",
    r"\midrule",
    *table_rows,
    r"\bottomrule",
    r"\end{tabular}%",
    r"}",
    r"\end{table}",
    "",
  )), encoding="utf-8")
  print(json.dumps({"json": str(json_path), "tex": str(tex_path)}))


if __name__ == "__main__":
  main()
