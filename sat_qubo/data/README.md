# QUBO data catalogs

## Modular-product catalogs

The modular-product files use two different coordinate models and their
variable counts must not be compared as though they used the same schema.

- `qubo_mod_n_eq_k.{json,txt}` is the production **zero-offset** compatibility
  catalog: `x=sum(L_i*x_i)` and `y=sum(R_i*y_i)`.  An affine constant has to be
  materialized as a fixed-one radix coordinate in this format.
- `qubo_mod_n_eq_k_affine_dyadic_maxQ2.{json,txt}` stores the preferred
  bounded-coefficient dyadic leaves with
  `x=Lo+sum(L_i*x_i)` and `y=Ro+sum(R_i*y_i)`.  In particular, its modulus-1024
  leaf has 24 logical variables, no auxiliaries, and `max|Q|=2`.  The two
  offsets are constants, not variables.
- `qubo_mod_n_eq_k_affine_dyadic.{json,txt}` is the corresponding compact
  affine family without the max-Q2 selection rule.

Consequently the 26-variable modulus-1024 row in the zero-offset catalog is
not the global best leaf.  It is the legacy interface form with two explicit
fixed-one coordinates.  Factoring/compiler code that wants the 24-variable
leaf must retain affine offsets through the residue-adapter interface rather
than silently converting them into Boolean variables.

The small-gadget data is intentionally split by semantic scope.

- `qubo_gadgets.{json,txt}` contains selected named reusable constructions.
- `qubo_gadgets_{2,3,4}input_duplicate_q2.{json,txt}` contains the exhaustive
  duplicated-output max-Q2 Boolean-function censuses.  XOR/parity is absent
  because its direct duplicated-output relation is infeasible, not because it
  was omitted.
- `qubo_zero_aux_symmetric_gates.{json,txt}` contains the complete symmetric
  single-output zero-auxiliary census through six inputs, optimized by max-Q,
  nnz and L1.
- `qubo_zero_aux_relation_cells.{json,txt}` contains exact deterministic
  multi-output cells.  Carries, quotients and duplicate ports are interface
  outputs and therefore reusable; there are no hidden witness variables.
- `qubo_zero_aux_vector_cells_q2.{json,txt}` is the complete max-Q2 census of
  all 65,536 deterministic three-input/two-output cells, quotiented only by
  coefficient-safe input/output coordinate permutations.
- `qubo_zero_aux_vector_cells_q4.{json,txt}` is the corresponding complete
  max-Q4 layer.  It contains 790 feasible permutation classes representing
  7,720 labeled maps, versus 185 classes/1,628 maps at max-Q2.
- `qubo_zero_aux_vector_cells_q8.{json,txt}` contains the next exact layer:
  1,219 feasible classes and 11,568 labeled maps.  Comparing nested layers
lets the mapper prioritize only relations newly enabled by a larger cap.
- `qubo_zero_aux_vector_cells_q16.{json,txt}` contains the Q16 layer:
  1,330 feasible classes and 12,424 labeled maps.  The small increment beyond
  Q8 is a useful saturation datum: most moderately bounded 3-input/2-output
  relation cells have already appeared by Q8.
- `qubo_zero_aux_vector_cells_unbounded.{json,txt}` completes coefficient-free
  feasibility for the same 6,616 safe classes: 1,338 classes / 12,480 labeled
  maps are feasible, with every positive integer certificate checked on all
  32 assignments.  Output swap/complement reduces these to 1,570 distinct
  physical state-transition technologies.
- `qubo_symmetric_vector_cells_*_unbounded.json` contains complete wider
  Hamming-weight relation families for 4–6 inputs and 2–3 exposed outputs.
  The 4x3, 5x3 and 6x3 layers contain 199, 442 and 619 feasible output-alias
  classes, respectively, including exact exposed binary popcount counters and
  many nonstandard count-state relabelings.
- `qubo_zero_aux_parity_companions_q2.{json,txt}` is the complete max-Q2
  census of all unordered pairs of three-input companion functions for an
  exposed parity/XNOR output.  It contains five feasible classes, including
  two sparse parity-plus-majority-state cells with 16 nonzero coefficients.
- `qubo_symmetric_popcount.{json,txt}` contains the broader solver-free
  symmetric constraint/gate formulas, including constructions with internal
  auxiliaries and the universal thermometer upper bound.

These catalogs must not be merged by name alone.  A direct output gate, a
constraint, and a multi-output exposed relation have different semantics even
when they describe the same Boolean function informally.

`sat_qubo.relation_cell_catalog.bounded_vector_relation_cells(bound)` exposes
the labeled max-Q2/max-Q4/max-Q8/max-Q16 cells directly to compilers.  It
selects the best available certificate from every layer up to the requested
cap (actual max-Q, nnz, then L1), transports the canonical certificate through
the safe coordinate permutation,
exhaustively audits all 32 assignments, and can fold identified/shared ports
while reporting the actual post-identification coefficient bound.
`unbounded_vector_relation_cells()` exposes the complete coefficient-free
3x2 feasibility layer for structural synthesis; coefficient polishing remains
a separate downstream pass.
