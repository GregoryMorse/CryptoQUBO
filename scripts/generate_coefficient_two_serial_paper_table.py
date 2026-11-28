#!/usr/bin/env python3
"""Consolidate coefficient-two serial embeddings into the paper table."""

from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path
import sys
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.block_multiplication_qubo import (
  coefficient_two_serial_factoring_bqm,
)


def _records(payload: dict[str, Any]) -> list[dict[str, Any]]:
  if "records" in payload:
    return list(payload["records"])
  if "record" in payload:
    return [payload["record"]]
  raise ValueError("embedding report contains neither 'record' nor 'records'")


def _bits(record: dict[str, Any]) -> int:
  return int(record.get("bits", record["exponent"]))


def _valid(record: dict[str, Any]) -> bool:
  return bool(record.get("valid", record.get("valid_embedding", False)))


def _best(
    records: list[dict[str, Any]], *, prioritize_chain: bool = False,
) -> list[dict[str, Any]]:
  grouped: dict[int, list[dict[str, Any]]] = {}
  for record in records:
    grouped.setdefault(_bits(record), []).append(record)
  selected = []
  for bits, candidates in sorted(grouped.items()):
    valid = [record for record in candidates if _valid(record)]
    if prioritize_chain:
      key = lambda record: (
        0 if _valid(record) else 1,
        float(record.get("maximum_chain") or 10**12),
        float(record.get("p95_chain") or 10**12),
        int(record.get("physical_qubits_used") or 10**12),
      )
    else:
      key = lambda record: (
        0 if _valid(record) else 1,
        int(record.get("physical_qubits_used") or 10**12),
        float(record.get("maximum_chain") or 10**12),
      )
    selected.append(min(valid or candidates, key=key))
  return selected


def _fmt(value: Any, digits: int = 2) -> str:
  if value is None:
    return r"--"
  if isinstance(value, float):
    return f"{value:.{digits}f}"
  return str(value)


def _complete_metrics(
    record: dict[str, Any], *, factor_ports: bool = False,
) -> dict[str, Any]:
  result = dict(record)
  result["bits"] = _bits(record)
  factors = [int(value) for value in record["factors"]]
  widths = record.get("factor_bits") or [value.bit_length() for value in factors]
  widths = [int(value) for value in widths]
  bqm, _ = coefficient_two_serial_factoring_bqm(
    int(record["target"]), widths[0], widths[1],
    factor_ports=factor_ports,
  )
  linear_nnz = int(sum(value != 0 for value in bqm.linear.values()))
  quadratic_nnz = int(sum(value != 0 for value in bqm.quadratic.values()))
  degree = {variable: 0 for variable in bqm.variables}
  for first, second in bqm.quadratic:
    degree[first] += 1
    degree[second] += 1
  result.update({
    "factor_bits": widths,
    "valid": _valid(record),
    "logical_variables": int(len(bqm.variables)),
    "logical_couplers": quadratic_nnz,
    "logical_maximum_degree": int(max(degree.values(), default=0)),
    "logical_linear_nonzeros": linear_nnz,
    "logical_quadratic_nonzeros": quadratic_nnz,
    "logical_total_nonzeros": linear_nnz + quadratic_nnz,
    "logical_max_abs_h": max(
      [abs(float(value)) for value in bqm.linear.values()] + [0.0]
    ),
    "logical_max_abs_j": max(
      [abs(float(value)) for value in bqm.quadratic.values()] + [0.0]
    ),
  })
  if result["valid"] and result.get("embedding"):
    lengths = {
      str(variable): len(chain)
      for variable, chain in result["embedding"].items()
    }
    maximum_chain = max(lengths.values(), default=0)
    maximum_variables = sorted(
      variable for variable, length in lengths.items()
      if length == maximum_chain
    )
    result.update({
      "chains_at_least_10": sum(length >= 10 for length in lengths.values()),
      "chains_at_least_20": sum(length >= 20 for length in lengths.values()),
      "maximum_chain_variables": maximum_variables,
      "maximum_chain_variable_degrees": {
        variable: int(degree.get(variable, 0))
        for variable in maximum_variables
      },
    })
  if not result["valid"]:
    for key in (
      "physical_qubits_used", "mean_chain", "p95_chain",
      "maximum_chain", "uniform_torque_chain_strength",
    ):
      result[key] = None
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("reports", nargs="+")
  parser.add_argument("--minimum-bits", type=int, default=16)
  parser.add_argument("--maximum-bits", type=int, default=36)
  parser.add_argument(
    "--factor-ports", action="store_true",
    help="reconstruct and report the bounded-degree factor-port compiler",
  )
  parser.add_argument(
    "--json-output", type=Path,
    default=None,
  )
  parser.add_argument(
    "--tex-output", type=Path,
    default=None,
  )
  args = parser.parse_args()
  if args.json_output is None:
    args.json_output = Path(
      "research_results/dwave_single_leaf/"
      + (
        "coefficient_two_ported_paper_table.json"
        if args.factor_ports else "coefficient_two_serial_paper_table.json"
      )
    )
  if args.tex_output is None:
    args.tex_output = Path(
      "rsa_paper/"
      + (
        "generated_coefficient_two_ported_table.tex"
        if args.factor_ports else "generated_coefficient_two_serial_table.tex"
      )
    )

  records: list[dict[str, Any]] = []
  sources = []
  report_paths: list[Path] = []
  for pattern in args.reports:
    matches = [Path(value) for value in glob.glob(pattern)]
    report_paths.extend(matches or [Path(pattern)])
  for path in report_paths:
    records.extend(_records(json.loads(path.read_text(encoding="utf-8"))))
    sources.append(str(path))
  selected = [
    _complete_metrics(record, factor_ports=args.factor_ports)
    for record in _best(records, prioritize_chain=args.factor_ports)
    if args.minimum_bits <= _bits(record) <= args.maximum_bits
  ]
  found = {record["bits"] for record in selected}
  expected = set(range(args.minimum_bits, args.maximum_bits + 1))
  if found != expected:
    raise ValueError(f"missing widths: {sorted(expected - found)}")

  output = {
    "schema": "cryptoqubo.coefficient-two-serial-paper-table.v1",
    "sampling_submitted": False,
    "topology": "ideal defect-free Zephyr-12",
    "source_reports": sources,
    "records": selected,
  }
  args.json_output.parent.mkdir(parents=True, exist_ok=True)
  args.json_output.write_text(
    json.dumps(output, indent=2) + "\n", encoding="utf-8"
  )

  rows = []
  for record in selected:
    widths = record["factor_bits"]
    instance = (
      f"{record['target']}={record['factors'][0]}\\cdot"
      f"{record['factors'][1]}"
    )
    valid = bool(
      record["valid"]
      and record.get("maximum_chain") is not None
      and int(record["maximum_chain"]) <= 7
      and max(
        float(record["logical_max_abs_h"]),
        float(record["logical_max_abs_j"]),
      ) <= 64
    )
    rows.append(" & ".join((
      str(record["bits"]),
      f"${instance}$",
      f"${widths[0]}\\mathord{{\\times}}{widths[1]}$",
      str(record["logical_variables"]),
      str(record["logical_couplers"]),
      str(record["logical_total_nonzeros"]),
      str(record["logical_maximum_degree"]),
      f"$({_fmt(record['logical_max_abs_h'], 0)},"
      f"{_fmt(record['logical_max_abs_j'], 0)})$",
      _fmt(record["physical_qubits_used"] if valid else None, 0),
      _fmt(record["mean_chain"] if valid else None, 2),
      _fmt(record["p95_chain"] if valid else None, 1),
      _fmt(record["maximum_chain"] if valid else None, 0),
    )) + r" \\")

  construction_description = (
    "coefficient-two factor-ported serial"
    if args.factor_ports else "coefficient-two serial"
  )
  selection_description = (
    " At each width the selected valid seed minimizes maximum chain, then "
    "p95 chain, then physical-qubit use."
    if args.factor_ports else ""
  )
  table_label = (
    "tab:coefficient-two-ported"
    if args.factor_ports else "tab:coefficient-two-serial"
  )
  tex = "\n".join((
    "% Generated by scripts/generate_coefficient_two_serial_paper_table.py.",
    r"\begin{table}[p]",
    r"\centering",
    r"\scriptsize",
    r"\setlength{\tabcolsep}{3.0pt}",
    r"\renewcommand{\arraystretch}{0.94}",
    f"\\caption{{Complete {construction_description} factoring QUBOs and seeded minor embeddings on the ideal defect-free Zephyr-12 graph. Every row is generated by one target-uniform compiler that receives only the public target and promised widths; both binary-QUBO linear and quadratic biases have absolute value at most 2. Accepted rows have maximum chain at most seven. The factor pair is retained only for exact witness verification. The couplers column counts nonzero quadratic terms, while nnz also includes nonzero linear terms.{selection_description} The first rejected width has dashed physical fields; no QPU samples were submitted.}}",
    f"\\label{{{table_label}}}",
    r"\resizebox{\textwidth}{!}{%",
    r"\begin{tabular}{r l c r r r r c r r r r}",
    r"\toprule",
    r"bits & verified instance & factor bits & logical & couplers & nnz & $\Delta$ & bias & physical & mean & p95 & max \\",
    r"\midrule",
    *rows,
    r"\bottomrule",
    r"\end{tabular}%",
    r"}",
    r"\end{table}",
    "",
  ))
  args.tex_output.parent.mkdir(parents=True, exist_ok=True)
  args.tex_output.write_text(tex, encoding="utf-8")
  print(json.dumps({
    "records": len(selected),
    "json": str(args.json_output),
    "tex": str(args.tex_output),
  }))


if __name__ == "__main__":
  main()
