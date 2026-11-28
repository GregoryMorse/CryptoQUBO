#!/usr/bin/env python3
"""Flatten the public AES tower inverse into a conservative direct QUBO.

The production compiler normally spends substantial time simplifying its XOR
system.  This audit deliberately disables that optional optimization.  The
result is still an exact sum of certified gadget penalties, and therefore a
rigorous (though loose) upper bound for the 16-variable inverse graph.
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
import types


PUBLIC_REPOSITORY = Path(__file__).resolve().parents[2] / "fixed_modulus_repo"
sys.path.insert(0, str(PUBLIC_REPOSITORY))
# The public snapshot expected a private helper that returned Gurobi
# environment options.  An empty option mapping makes Gurobi use the
# standard GRB_LICENSE_FILE mechanism without inspecting license contents.
gurobilic = types.ModuleType("gurobilic")
gurobilic.get_gurobi_options = lambda: {}
sys.modules.setdefault("gurobilic", gurobilic)

import sat_qubo.ksat_qubo as ksat_qubo  # noqa: E402
from sat_qubo.aes_qubo import modinv_gf2_8  # noqa: E402
from sat_qubo.bool_exp import (  # noqa: E402
  MULTIXNOR,
  MULTIXOR,
  QUBOLOGICMARKER,
  multi_input_reduce,
)
from sat_qubo.cnf_tools import (  # noqa: E402
  all_,
  binary_apply,
  equal_,
  unary_apply,
  var_to_bits,
  wff_to_cnf,
)


def main() -> None:
  # Skipping optional XOR-system simplification cannot invalidate a composed
  # penalty.  It only retains more parity witnesses.
  ksat_qubo.simplify_xor_system = lambda maps: maps

  # The legacy compiler creates internal variables named x0,x1,... .  Distinct
  # semantic prefixes are therefore essential: reusing ``x`` here silently
  # aliases semantic inputs with Tseitin wires and invalidates the audit.
  inputs = var_to_bits("semantic_input", 8)
  outputs = var_to_bits("semantic_output", 8)
  result = modinv_gf2_8(inputs)
  formula = multi_input_reduce(all_(unary_apply(
    multi_input_reduce,
    binary_apply(equal_, result, outputs),
  )))
  cnf, variable_map, submap, formmaps = wff_to_cnf(formula)
  qubo_maps = [
    item for item in submap
    if len(item[1]) == 2
    and item[1][0] in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR)
  ]
  bqm, constant, _, qubo_submap = ksat_qubo.max_ksat_to_qubo(
    {frozenset(clause) for clause in cnf},
    {variable_map[variable]: variable for variable in variable_map},
    False,
    formmaps,
    qubo_maps,
  )
  variables = {variable for edge in bqm for variable in edge}
  semantic = {bit[0] for bit in inputs + outputs}
  payload = {
    "relation": "modinv_gf2_8",
    "status": "exact-upper-bound",
    "semantic_variables": len(semantic),
    "total_qubo_variables": len(variables),
    "auxiliary_variables": len(variables - semantic),
    "semantic_variables_present": len(variables & semantic),
    "nonzero_qubo_terms": len(bqm),
    "qubo_substitutions": len(qubo_submap),
    "constant": constant,
    "xor_simplification": "disabled-conservative",
  }
  print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
  main()
