# Bundle manifest

Created 2026-07-23.

## Start here

- `ready_to_use_formula.md` is the consolidated LaTeX formula catalogue.  It
  labels every result as globally minimal, an exact upper bound, minimal only
  within a stated family, or conjectural.
- `compiler/gf2_inversion_qubo.py` contains the direct `modinv_gf2_4`
  certificate and exact `modinv_gf2_8` relation/trade generators.
- `compiler/gf2_circuit_qubo.py` contains the solver-free 63-auxiliary
  `modinv_gf2_8` construction, the exact 85-auxiliary byte-for-byte standard
  AES S-box, and the exact 20-auxiliary composed `mul_gf2_4` QUBO.
- `compiler/xag_qubo.py` is the general solver-free XOR--AND graph compiler;
  it prices affine supports by logarithmic parity quotients and aliases
  terminal ANDs directly to semantic outputs.
- `compiler/gf2_multiplication_qubo.py` contains the exact twelve-variable
  `mul_gf2_4` relation and the K8 certificate proving three auxiliaries are
  globally necessary.
- `compiler/xor_basis_qubo.py` exactly optimizes small XOR-equation systems
  over every Gaussian row basis, pivot orientation, and reusable quotient
  truth column.
- `compiler/bilinear_xag_qubo.py` synthesizes rank-one bilinear circuits with
  native XOR-SAT and ranks them by globally shared compiled QUBO columns.
- `compiler/mul2_network_qubo.py` searches arbitrary three-atom networks of
  the exact two-output `MUL_GF2_2` QUBO.  Tensor matching is pure SAT/XOR;
  coefficient generation and verification are solver-free.
- `compiler/scalable_relation_exposure_qubo.py` supplies relation-generic
  continuous coefficient repair with exact global and false-semantic binary
  QUBO separators; dense auxiliary functions need no formula representation.
- `scripts/search_mul_gf2_4_composed_descent.py` performs seeded top-down
  deletion from the exact 20-variable multiplication witness.
- `scripts/search_mul_gf2_4_bilinear_qubo.py` searches nine-product scalar
  decompositions under a QUBO input-quotient budget.
- `scripts/search_mul_gf2_4_mul2_network.py` searches fused three-atom
  decompositions and fully compiles only their best truth-column scores.
- `scripts/search_mul_gf2_4.py` runs the bounded direct trade or LP-free atom
  searches, including K8 syndrome-RREF symmetry breaking.
- `scripts/search_modinv_gf2_8.py` is the bounded LP-free atom search.
- `scripts/search_modinv_gf2_8_gaussian.py` is the SAT plus exact-rational
  Gaussian search.
- `scripts/search_modinv_gf2_8_finite_field_rank.py` is the native-XOR
  finite-field singularity search, with affine-product rejection, local
  witness repair, and optional simultaneous \(GF(2)\)/\(GF(3)\) rank
  conditions.
- `scripts/search_modinv_gf2_8_tower31_refinement.py` tests the 31 natural
  tower/gadget witness functions plus one SAT-synthesized truth column using
  exact rational Farkas clauses and lazy global permutation separators.
- `compiler/scalable_permutation_exposure_qubo.py` provides the reusable
  fixed-permutation separator and checkpointable one-bit refinement engine.
- `scripts/count_modinv_gf2_8_tower_upper_bound.py` reproducibly flattens the
  public tower construction without optional XOR optimization, reproducing
  the earlier conservative 89-auxiliary upper bound.
- `scripts/generate_modinv_gf2_8_circuit_qubo.py` writes and verifies the
  current 63-auxiliary sparse QUBO certificate.
- `scripts/optimize_aes_sbox_output_basis.py` exhausts all eight
  Frobenius-twisted AES/tower isomorphisms and exactly optimizes the equivalent
  output parity basis; its best exact construction has 85 auxiliaries.
- `scripts/scan_mul_gf2_4_frobenius.py` exhausts the four Frobenius-equivalent
  three-atom multipliers.  None improves the exact 20-auxiliary construction.
- `research_results/atom_qubo/modinv-gf2-inversion-summary.json` records the
  current direct-inversion boundary.

## Repository components

This bundle has been integrated into CryptoQUBO with the following layout:

- `compiler_research/sat_qubo/` became the independent `compiler/` package;
- both research script collections were merged into `scripts/`;
- both test collections were merged into `tests/`;
- documentation was merged into `docs/`, with the formula catalogue retained
  as top-level `ready_to_use_formula.md`;
- exact certificates and checkpoints were merged into `research_results/`;
- `fixed_modulus_repo/sat_qubo/` was merged into the public `sat_qubo/`
  package using the repository revision as a three-way merge base.

The packaged fixed-modulus snapshot identified its original state as:

```text
branch research/fixed-modulus-qubo-v2
commit 9be837b Improve GF(2^4) inverse QUBO coefficients
```

The unrelated modified reference QUBO in the working tree is deliberately not
included in the bundle.

## Validation

- `modinv_gf2_4`: exhaustive verification on all 512 lifted assignments;
  maximum coefficient 38; exact trade proof that zero auxiliaries are
  impossible.
- `mul_gf2_4`: exact 256-row multiplication graph; 34,988 octahedral
  hyperedges; a 28-identity K8 pair-syndrome certificate proves every direct
  ideal QUBO needs at least three auxiliaries.  The exact flattened
  three-`mul_gf2_2` construction gives the first explicit direct upper bound
  of 20 auxiliaries, so \(3\le\mu\le20\).  Exhaustive Gaussian basis/pivot
  enumeration proves its four output parity quotients cannot be compressed
  or reused without changing the atom decomposition.  Native XOR-SAT now
  finds nine-product scalar circuits in about 23 seconds and arbitrary fused
  three-atom networks in under one second.  A quotient-guided scalar circuit
  compiles to 27 auxiliaries.  Ten input-budget-four fused networks were found
  in 34.5 seconds; several independently compile and verify at 20 auxiliaries.
  The input-budget-three fused search remains unknown, so direct width-three
  through width-nineteen improvements remain open.
- `modinv_gf2_8`: exact 256-entry involutive permutation; 78 octahedral
  hyperedges; rigorous direct bound \(1\le\mu\le63\); one-bit trade system
  satisfiable; direct one- through six-auxiliary QUBOs remain unknown.  The
  63-auxiliary upper bound is generated without a solver, eliminates all ten
  internal XOR wires, and is verified from exhaustive local atom checks, all
  256 satisfying tower traces, and an integer range/dominance lemma.  The
  direct six-witness
  finite-field search now intersects \(GF(2)\) and \(GF(3)\), rejects
  affine-product normals by Pfaffian rank, and raises deficient witness rank
  through sparse modular-nullspace CEGAR.  The best tightened face in the
  current tranche has rational rank 221.  Branch-selectable alias cuts and
  literal row repairs are implemented; the first repair retained rank 221 by
  replacing its target alias with six new ones.  Bulk semantic-coordinate
  clauses eliminate those whole alias families while retaining rank 221; only
  one support-two auxiliary-absorption identity remains.  The model excluding
  every auxiliary absorption timed out after 150 seconds.  No direct
  width-six construction has passed global exposure.
- Standard AES S-box: exact 256-entry standard permutation and an
  85-auxiliary solver-free QUBO.  It improves the untwisted direct tower
  realization from 89 by using Frobenius power two (69 internal auxiliaries)
  and 16 output quotients.  Verification covers an independently computed
  AES table, all 256 zero traces, all 65,536 semantic pairs, local atoms, and
  the range/dominance proof.  This is an architecture-specific upper-bound
  improvement, not a global minimum result.
- The focused finite-field/Gaussian/inversion/trade suite passes, including
  construction of the simultaneous \(GF(2)\)/\(GF(3)\) SAT network.
- Public integration tests: 7 passed.

Gurobi is available in this runtime and is used only for final global-exposure
checks.  Finite-field candidate generation itself is SAT-only.  Every reported
direct certificate is independently checked over exact integer coefficients.
