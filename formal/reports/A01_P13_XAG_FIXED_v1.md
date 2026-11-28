# P13 fixed-output XAG encoding

The fixed-output Challenge fits in **627 lines and 28,002 bytes**. It states
the complete fixed-output relation for every indexed support circuit, ordered
output support and target assignment. Its proof substitutes the target into the
exact pair polynomial, preserving the auxiliary dimension, nonnegativity and
the existence of a zero witness. The theorem uses the pair encoding proved in
the separate capped packet. Solution discharges that premise and binds the
result to the original `fixed_xag_output_encodes` through equality of the
complete restricted polynomial and its auxiliary count.
[Challenge](../CryptoQUBO/Palomar/P13XagFixedChallenge.lean) ·
[Solution](../CryptoQUBO/Palomar/P13XagFixedSolution.lean) ·
[Pair packet](A01_P13_XAG_PAIR_CAPPED_v1.md).

The strict comparison matched two theorem types, eight named definitions,
137 project values and 22 supporting proof types. Lean and NanoDa Comparator,
both owning kernels, and the axiom and dependency checks passed. The Solution's
43 project imports match the existing source and artifact receipts. The first
two elaboration attempts exposed a missing conjunction definition and a rewrite
under a lambda. Restoring the definition and exposing the energy expression
resolved both. The first owning check exited 1 when source discovery skipped the
symlinked compiled module. It passed with a regular file of identical bytes.
[Exact record and actual terminals](a01-2408-p13-xag-fixed-v1.json).

The fixed and pair configurations can be staged together using the existing
Lake registration and CI workflow. Protected acceptance of the composed fixed
claim remains open, along with confirmed human metadata, an eligible public
SHA and same-SHA GitHub CI. The older package has 62 checked local statements,
including 57 direct capped placements and five composed placements awaiting
protected acceptance. Zero original ledger IDs closed.
[Fixed Comparator configuration](../comparator-p13-xag-fixed-v1.json) ·
[Staged snapshot and CI inputs](../plans/PUBLIC_SNAPSHOT_INPUTS_20261126.md) ·
[Older local package](a01-2402-older-validation-package-v1.json).
