# Author's paper-proof scope - 16 November 2026

This is the controlling scope for both manuscripts. It supersedes conflicting
instructions, historical mandatory flags, closure plans and acceptance routes.
Prove the mathematics and conceptual algorithms of the papers. Independent
verification of generated research artifacts is outside this goal, including
artifacts mentioned in a paper or used for its tables. There is no exception.

## Required mathematics

Define the encoders/generators as mathematical algorithms, with a clear
manuscript/pseudocode correspondence. Prove output relations, witnesses,
objective preservation and the bounds/counts actually claimed, under the exact
parameter domains and coefficient conventions. Instantiate the proved generator
theorem for its outputs; do not also certify each saved instance. Reuse accepted
composition, AES, hash, XOR, projection and gadget results.

For coefficient metrics, combine contributions after wire renaming, Boolean
diagonal reduction and merging shared monomials. Prove overlap bounds, and
attainment or cancellation facts when an exact maxQ, NNZ or L1 is asserted.
Derive dimensions and auxiliary counts from the mathematical layout. Preserve
offsets, quantifiers, key sizes and selected variants. Local correctness alone
does not establish a bound on the full construction's coefficients.

Small explicitly stated gadget polynomials and old/new paper formulas remain
mathematical definitions to prove. This does not authorize expansion or checking
of large generated matrices, witnesses, solver outputs or exported certificates.
For asserted optimality/enumeration theorems, prove the actual claim over its
stated class; prefer structural arguments and existing proofs. Do not turn
best-known empirical results into universal optimality claims.

## Excluded work

Do not generate, expand, parse, hash, replay or Lean-certify large exported QUBO
matrices, solution vectors, fixture collections, historical benchmark arrays or
solver certificates as a paper-completion task. Do not finish cancelled audits
or incomplete fixture families. Do not create per-file/chunk proof obligations.
Separate byte-for-byte verification of research outputs is not required, even
when those outputs were used for a manuscript table.

Do not formalize raw Python, AST execution, CPython, heap/layout/refcounts,
byte writers, file codecs, host runtimes or third-party implementation execution.
Do not launch these as optional side projects during this goal. Preserve existing
accepted results and unfinished work without expanding them or granting credit
for unchecked claims.

Historical experimental tables, timings, hardware/security observations and
prior-work comparisons receive honest documentary provenance and stated limits,
not new Lean proofs of saved files. Prove mathematical metrics asserted of a
construction from its algorithm/layout; document observed runs as observations.
Do not silently change numbers, assume unproved equalities or call documentary
evidence a proof.

## Completion and validation

Use plans/PAPER_COMPLETION_SCOPE.json alongside the historical ledgers. Pending
research-artifact or implementation rows cannot veto paper completion. Preserve
their IDs, evidence and historical statuses; excluding work is not verifying it.
Keep every genuine mathematical claim and correction in the required scope.
Do not repeat the completed broad scope census or create another review round.

Check changed proof owners, exact statements, allowed axioms and actual imported
project dependencies using the existing scoped acceptance machinery. Reuse
matching accepted checks. Lean build artifacts and kernel evidence needed for
these mathematical proofs are distinct from excluded research exports. Preserve
actual failures and terminal statuses. No admissions, new axioms, reduced domains
or fabricated checks. Do not restart historical root/fixture sweeps or build
another acceptance system. Do not run legacy scripts/accounting.py or the
whole-artifact scripts/verify.py as the active completion workflow: their old
generators/gates can overwrite GOAL.json and reinstate excluded obligations.
Preserve them as historical tooling; use current scoped receipts and this view.

Final paper assembly selects required mathematical statements and their actual
dependency closure. Optional artifact/runtime modules are not mandatory roots
merely because they exist. Relevant GitHub and independent Palomar checks remain
required; recheck submission rules at final assembly and report eligibility
honestly. Do not claim completion or independent acceptance prematurely.

Only update formal-owned files. Keep current-arXiv corrections minimal, blue and
beside struck old text; the published older paper gets separate errata. Preserve
the AES formula priority (auxiliaries, maxQ, NNZ, L1). Follow STORAGE_POLICY.md:
one active checkout and compact Git evidence, no expanded/copied backups.

The existing goal remains ACTIVE until the author pauses it. Follow
OLDER_PAPER_FIRST_20261117.md: finish the older required scope before further
new-paper AES development. No new broad audit round. Preserve the native
thread, ordinary tmux qubo and live model settings. No worker, watcher, scheduler,
automatic retrieval or wait-only turns. Lean 4.35.0-rc3; 8 GB aggregate,
6 GB proofjobs, four threads, one heavy job.
