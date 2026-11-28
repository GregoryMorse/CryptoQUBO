# CryptoQUBO formal verification

## Palomar submission

The single [Comparator configuration](comparator.json) selects the headline claims from both papers. [Submission scope](docs/PALOMAR_SUBMISSION.md) explains exactly what it checks. The earlier per-claim configurations remain available in the [previous release](https://github.com/GregoryMorse/CryptoQUBO/tree/936e70884cdf50a184c9f0f0092ea6330f1746eb/formal).

Prove the mathematics and conceptual algorithms of both manuscripts in Lean and
prepare their substantive results for independent Palomar review. The controlling
[paper scope](plans/PAPER_SCOPE_20261116.md) excludes independent verification of
generated research artifacts, large exported certificates and raw Python/AST/
runtime execution. Prove the generator's mathematical properties and instantiate
them; do not certify each saved output.

Sources are ACM DOI 10.1145/3631908.3631929 and arXiv 2409.07501, pinned in
sources/manifest.json with inventories and source anchors. The old archive
repository is excluded. Work here stays inside formal; other research files are
read-only context. Lean is pinned to **4.35.0-rc3**, with Mathlib and eight
transitive packages pinned in lake-manifest.json.

[LEDGER.md](LEDGER.md) and [ledger.json](ledger.json) preserve the historical
accounting. [The current completion view](plans/PAPER_COMPLETION_SCOPE.json)
controls required paper work: excluded artifact/runtime rows can remain pending
without blocking completion and are never relabelled verified. Empirical results
receive honest provenance; mathematical correctness, claimed bounds/counts and
optimality statements still require proofs at their stated scope. Supplementary
lemma counts are not a manuscript completion percentage.

Publication changes follow [the errata policy](errata/POLICY.md). The published
older paper receives [standalone errata](errata/older/booleanquboencoding_errata_benchmark_scope_v3.tex).
The arXiv preprint has an [updated manuscript](errata/current/anf_dnf_crypto_qubo_corrected_W19_v1.tex)
with minimal blue corrections beside struck old text. See
[publication-targets.json](errata/publication-targets.json) for selected files.
Preserve the AES ranking (auxiliaries, maxQ, NNZ, L1) and prove old/new formulas.

The selected Solution proof evidence allows `propext`, `Classical.choice`
and `Quot.sound`. The source files and exact selected receipts use the pinned
Lean and package configuration. The formalization metadata records the
manuscript authors, the agent contribution and the review scope.
[Formalization metadata](formalization.yaml) · [CI instructions](ci/README.txt).

The [required-statement delivery manifest](plans/PAPER_REQUIRED_STATEMENT_MANIFEST_20261117_v172.json)
records scoped stock fresh checks for all 247 selected statements, including
the 62 older-paper selections. Their local Comparator package covers 57
original types directly and five through checked compositions. Those five
are the signed covering contract, the auxiliary and total circuit counts,
and both circuit assertion claims. The older benchmark and search limits
are recorded in the closure account.
[Older validation package](reports/A01_OLDER_VALIDATION_PACKAGE_v1.md) ·
[Historical paper accounting](reports/OLDER_PAPER_CLOSURE.md) ·
[Exact current placements](reports/a01-2402-older-validation-package-v1.json).

- **Signed covering.** For a clause of at least three literals with arbitrary
  signs, minimizing over the auxiliary bits gives cost zero when the clause
  is true and one when it is false. Its auxiliary width is a lower bound
  for every nonnegative integer QUBO with the same zero-witness relation.
  Every valid selector's population-based auxiliary assignment gives zero
  exactly when the clause holds.
- **Binary circuit counts.** For a circuit with binary gates, the auxiliary
  count equals the number of parity gates. The total adds this count to
  the input wires and the computed gate wires. The composition matches
  the ordered constraints of the manuscript compiler.
- **Circuit assertions.** For any ordered list of selected wires and target
  values, the projected polynomial is globally nonnegative and has a zero
  witness exactly for inputs whose circuit evaluation meets all assertions.
  A zero-energy full assignment reconstructs the entire trace from its input
  bits and satisfies each assertion. The statements allow repeated wires.

The recent principal entries have the following mathematical scope.

- **P07 inverse cipher.** For AES-128, AES-192 and AES-256, the selected
  integer polynomial is globally nonnegative. Zero has a witness exactly
  for the projected cipher trace, or for the corresponding external
  encryption or decryption graph in the readout statements. The real
  symmetric matrix uses the same energy with the constant kept separate.
  The composed Solutions prove the full polynomial and auxiliary-width
  matches used by the transport statements.
  [Integer trace](reports/A01_P07_INTEGER_TRACE_PRINCIPAL_v1.md) ·
  [Integer readouts](reports/A01_P07_INTEGER_READOUTS_PRINCIPAL_v1.md) ·
  [Real trace and readouts](reports/A01_P07_REAL_PRINCIPAL_PLACEMENTS_v1.md).
- **P13 XAG encoding.** The pair statement encodes the joint inputs and
  ordered observable outputs of an arbitrary indexed support circuit. The
  fixed-output statement substitutes the prescribed output assignment
  into the same polynomial and preserves the auxiliary dimension and
  zero-witness equivalence.
  [Pair encoding](reports/A01_P13_XAG_PAIR_CAPPED_v1.md) ·
  [Fixed-output encoding](reports/A01_P13_XAG_FIXED_v1.md).
- **P20 coefficient bounds.** For all three key sizes, the selected merged
  inverse-cipher generator has absolute diagonal bound 234,808 and
  strict-upper-pair bound 442,614. The diagonal and doubled symmetric
  maximum are attained at positive entries of 234,808 and 469,616,
  respectively. The principal packet binds these quantities to the exact
  generator, and the P07 metric route separately checks the integer and
  real symmetric conventions.
  [Principal bounds](reports/A01_P20_PRINCIPAL_CLAIMS_v1.md) ·
  [P07 metric route](reports/A01_INVERSE34_METRIC_COMPOSITION_v1.md).

Confirmed human metadata, an eligible public commit, GitHub CI on that
commit and the protected Palomar checks remain open.

The selected AES coefficient contracts have a plain-language account and an
exact ten-theorem packet. The existing V3 Solution has ordinary kernel checks
and a ten-target NanoDa pass with its printer diagnostic retained. The capped
P20 packet above carries four principal propositions. Protected placement of
the selected numerical claims remains open.
[Numerical delivery account](docs/P20_NUMERICAL_DELIVERY.md) ·
[Ten-theorem packet](plans/P20_FULL_NUMERICAL_THEOREM_DELIVERY_20261117_v3.json) ·
[MIT licence](../LICENSE).

The [P04 coefficient-convention packet](docs/P04_COEFFICIENT_CONVENTIONS_DELIVERY.md) now compares all nine selected statements and28 specified definition bodies. Both compact sources contain ordinary proofs and import only `Std`. Standard owning checks and all six independent kernel phases passed. This is component delivery evidence; the complete papers and final validation remain unfinished.

The [normal-form mathematical account](docs/P02_NORMAL_FORM_DELIVERY.md) now links the nine exact CNF/DNF/ANF/PES/Eq29 contracts to matching accepted proof owners and a new exported-proof check by all six native kernels. The axiom-printer diagnostic is retained. This does not claim a new Challenge/Comparator result or final fresh verification.

The six weighted-emitter contracts have scoped fresh evidence, a strict
local comparison and six Solution kernel results. The local Challenge
imports project definitions. The protected packet still needs a
Challenge built from permitted imports.
[Weighted-emitter contracts](docs/P01_WEIGHTED_EMITTER_DELIVERY.md).

All 14 selected MD5, SHA-1 and SHA-256 target-state and preimage statements
have exact local comparisons and six-kernel evidence at their recorded
scopes. They cover symbolic digest encoding, fixed-target preimages and
strict positivity for empty preimages. The SHA claims cover inputs at or
above the stated bit-length limit.
[Hash and preimage scope](docs/P09_HASH_PREIMAGE_DELIVERY.md) ·
[Four capped entries](reports/a01-2434-p09-sha256-composition-v1.json).

The three all-bit digest contracts have capped Challenges and local exact
comparisons. The SHA statement retains its length-bound semantics.
[All-bit digest and reference scope](docs/P08_ALL_BIT_REFERENCE_DELIVERY.md) ·
[MD5 entry](comparator-p08-md5-all-bits-v2.json) ·
[SHA entry](comparator-p08-sha-all-bits-v2.json).

All five grouping and parity contracts have scoped fresh evidence and
strict local comparisons. The parity-width bound has a capped Challenge
with only Lean core imports. The other four still need protected packet
placements that retain the shared witnesses, the normal-form semantics
and the exact compilation boundary.
[Grouping and composition scope](docs/P03_GROUPING_COMPOSITION_DELIVERY.md) ·
[Parity-width entry](comparator-p03-parity-widths-v1.json).

The [addition/coefficient account](docs/CP049_ADDITION_COEFFICIENT_DELIVERY.md) records 13 existing mathematical contracts accepted by all six native kernels. Merged carry contributions, attaining entries and coefficient conventions are explicit; the mixed historical parent receives no new closure credit.
