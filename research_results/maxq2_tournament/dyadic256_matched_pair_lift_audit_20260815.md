# Restricted 17-variable modulus-256 audit

Starting from the verified 15-variable modulus-128 leaf, the matched-pair
architecture appends one 128-coordinate to each operand and independently
lifts every old radix weight by either 0 or 128.  The parent zero chart has
only 256 distinct affine lift parities.

All 256 charts are infeasible in the restricted continuous ideal-QUBO LP,
both with coefficient bound two and with no coefficient bound.  Runtime was
2.44 seconds bounded and 2.02 seconds unbounded.  The machine-readable result
is `dyadic256_matched_pair_lift_audit_20260815.json`.

This proves that the known 15-variable parent cannot reach modulus 256 in 17
variables by preserving its zero chart and adding one matched high bit per
side.  It does not prove a global 18-variable lower bound: unrelated 9+8
radix pairs, a different 15-variable parent chart, or a non-parent-preserving
codebook remain possible.

Three distinct 9+8 radices obtained by deleting a coverage-redundant left
coordinate from the active 18-variable leaf were also subjected to the full
existential max-Q-two model for 300 seconds each.  All three timed out without
an incumbent or infeasibility certificate; their status is unknown, not
UNSAT.  Those artifacts are in
`dyadic256_width17_deletions_20260815_v2/`.
