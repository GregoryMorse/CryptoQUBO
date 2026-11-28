# Remainder-state collision rewrite findings (2026-08-04)

This note records the exact status of the `p=41` checksum-remainder experiment
and the subsequent catalog-wide collision-rewrite audit.  It distinguishes
existence, reconstruction, and cross-prime construction deliberately.

## Existence and rarity at `p=41`

For radices

```text
L = (1,2,3,6,10,19)
R = (1,1,3,5,10,21)
```

the lifted catalog codebook has a strict checksum-graph separator with
normalized margin `0.04248903326299066`.  A full-cube exact integer
certificate has `max|Q| = 44`.

Independent uniform sampling chose one deterministic lifted representative in
each of the 40 semantic fibers.  There were zero graph-feasible samples in
8,000 trials.  The exact one-sided 95% upper bound on the uniform success rate
is `0.00037439643035241943`, or rarer than approximately one in 2,671.

## Balance, complement symmetry, and exact searches

The catalog codebook is globally complement closed.  Its six genuine
minimum-imbalance violations form three complement orbits:

```text
(3,14) <-> (38,27)
(6,7)  <-> (35,34)
(9,32) <-> (32,9)
```

Complement symmetry reduces the full lifted-codebook space from
`9,895,604,649,984` to `3,145,728`.  With at most six imbalance violations the
space is `313,344`; radii 0, 2, and 4 contain 1,024, 13,824, and 84,480
codebooks respectively.

The exact complement-plus-balance CEGAR results are:

- radius 0: selector-master UNSAT after 152 iterations;
- radius 2: selector-master UNSAT after 1,279 iterations and 1,827 learned
  nogoods;
- violations allowed only in the three catalog exception orbits: four of four
  independent seeds found strict full-cube separators in 249--952 seconds;
- the discovered leaves actually use only four violations, on the latter two
  complement orbits.  The `(3,14) <-> (38,27)` orbit is unnecessary for these
  lifted leaves.

The radius-2 UNSAT result and verified radius-4 constructions together prove
that four is the exact minimum number of imbalance violations in this
complement-closed checksum-remainder family for the audited radices.

The four runs found two distinct codebooks.  Three seeds converged to the same
codebook.  Its direct unit-margin separator has large coefficients; exact
continuous infinity-norm refits give `731.857...` for the repeated codebook
and `392.333...` for the second codebook.  These are structurally interesting
but are not coefficient improvements over the lifted catalog certificate.

## Collision-normal-form constructor

Radix nonuniqueness is organized by exact subset-sum rewrites.  At `p=41` the
primary rewrites are

```text
left:  3 = 1 + 2, represented by 001 <-> 110
right: 1 = 1,     represented by 10  <-> 01
```

For the catalog codebook, both primary choices use the same Boolean threshold

```text
H(a,b,c) = 1[b+c>a]
           = b xor c xor ab xor ac xor bc.
```

Together with four affine left rewrite orientations and two affine right
orientations, these rules produce a unique normal form for every nonzero
residue.  They reconstruct all 40 catalog rows exactly and are complement
equivariant.  Thus the six imbalance exceptions are outputs of a uniform
rewrite system, not an arbitrary exception list.

The dominant newly discovered lifted codebook is simpler on its primary
families:

```text
left selector:  not x3
right selector: majority(y2,y3,y5)
```

The complete new codebook is again reconstructed exactly by five left and
three right threshold rewrite rules.

## Catalog-wide audit

For each collision mask, the audit fits the selected endpoint as either:

1. a signed-affine threshold of the unchanged coordinates on that operand; or
2. a signed-affine threshold of the selected opposite-operand word.

Using local thresholds when available and opposite-operand thresholds
otherwise reconstructs every catalog representative exactly for primes
`41, 43, 47, 53, 59, 61, 67, 73`.  The edge cases are close but incomplete:

```text
p=71 right: 64/70 residues uniquely reconstructed
p=79 left:  71/78 residues uniquely reconstructed
p=79 right: 76/78 residues uniquely reconstructed
```

Exact minimum rule counts for the fully reconstructed leaves are:

| p | width | left rules | right rules |
|---:|---:|---:|---:|
| 41 | 6 | 5 | 3 |
| 43 | 7 | 7 | 8 |
| 47 | 7 | 7 | 7 |
| 53 | 8 | 13 | 16 |
| 59 | 9 | 15 | 16 |
| 61 | 9 | 14 | 16 |
| 67 | 9 | 22 | 24 |
| 73 | 10 | 25 | 25 |

These rules are an offline constructor over existing radix variables; their
count does not add QUBO variables.  The measured rule counts do not yet prove
an `O(k)` rule description and currently fit a modest `O(k^2)` envelope just
as plausibly.

## Transfer boundary

The `p=83` radix `(1,1,1,1,1,5,11,20,42)` shares 21 of its 22 collision masks
with the `p=59` radix.  Literal coefficient transfer nevertheless fails:

- unchanged `p=59` rules give a unique paired normal form for 19/82 inverse
  fibers and any fixed point for 29/82;
- unchanged `p=61` rules give a unique paired normal form for 27/82 fibers.

Therefore the present result is a compact exact reconstruction family, not
yet a prime-uniform constructor.  The evidence-backed next problem is to keep
the collision-rule supports but update their small threshold parameters from
one prime to the next, using the previous-prime rules as phases or soft
constraints.  Literal threshold copying should not be used as a claim or as a
hard restriction.

## Rule-count regression and classifier transfer

A width-only regression on the eight fully reconstructed primes does not
support preferring a quadratic rule-count model:

| model | R-squared | AICc | leave-one-out RMSE |
|---|---:|---:|---:|
| linear | 0.8805 | 31.73 | 6.17 |
| quadratic | 0.8864 | 36.92 | 6.21 |

The quadratic term improves R-squared by only `0.0059` while worsening both
penalized fit and out-of-sample error.  This is not evidence for an asymptotic
linear law: width-nine leaves range from 30 to 46 rules, so radix structure is
a major omitted variable and the width range is only 6--10.  It does show that
the current data do not justify calling the growth quadratic.

Literal cross-prime classifier transfer is not smooth in prime distance.  In
the width-nine band, unchanged `p=59` rules preserve zero selected catalog
pairs at `p=61`; unchanged `p=61` rules likewise preserve zero at `p=59`.
`p=67 -> p=71` preserves only one selected pair.  Consequently a possible
parameter law must depend on the radix weights and collision support, not only
on `p` or on a single adjusted threshold.

A controlled follow-up rules out the simpler objection that the catalog
comparison changed too many radix weights at once.  Two controls were run:

1. hold every prefix weight fixed and change only the terminal weight by the
   modulus difference, preserving a complement-closed complete radix; and
2. hold the entire source radix literally fixed while changing only the
   modulus (for downward transfers where the radix remains residue-complete).

Neither makes unchanged threshold parameters into a constructor.  Selected
results are:

| control | transfer | fibers with a fixed point |
|---|---:|---:|
| terminal shift | 59 -> 61 | 9/60 |
| terminal shift | 79 -> 83 | 17/82 |
| exact same weights | 61 -> 59 | 27/58 |
| exact same weights | 67 -> 61 | 35/60 |
| exact same weights | 79 -> 73 | 19/72 |

Even rules on collision masks that do not involve the changed terminal
coordinate fail to remain jointly feasible on all target inverse fibers.
Thus literal parameter invariance is rejected under both matched-family and
exact-radix controls.  This does not disprove a computable
`phi(p, radix, collision graph)`; it shows that `phi` cannot be replaced by
unchanged source coefficients.  At present the rules are a strong vocabulary
and shortlist prior, not a closed-form prime-uniform parameter generator.

An ensemble ranker now treats the rules from `p=59,61,67,71` as soft evidence
for `p=83`.  After exact complement symmetrization, requested top-2, top-4,
and top-8 shortlists retain respectively 2.63, 4.83, and 9.10 candidates per
fiber on average.  These are being tested by exact zero-auxiliary CEGAR; they
are candidate restrictions, not certificates.

### p=83 coefficient-oracle correction

The first shortlisted continuations exposed a solver-geometry problem rather
than a SAT-master problem.  A feasibility LP with no coefficient objective
selected extreme vertices at the configured `+/-10^6` box, producing initial
violations as large as `1.72e8`.  Re-optimization after adding roughly 25,000
energy rows then took 1,600--4,200 seconds per candidate.

Using an infinity-norm coefficient objective, presolve, and numerical focus
changes the first violation scale to `1` and produced the first exact Farkas
clause in `8.4` seconds from the identical top-2 clauses and phase seed.
Subsequent unshrunk exact clauses have usually taken 5--12 seconds, with an
observed outlier of 47 seconds.  This is the correct campaign formulation:
coefficient minimization improves both catalog quality and theory-oracle
conditioning.  The top-2, top-4, and top-8 exact campaigns now use it.

Learned global theory rows are also checkpointed, so a continuation no longer
has to rediscover the expensive inequality subsystem after a restart.

The next bottleneck was periodic deletion-minimization of Farkas clauses.  The
first nine unshrunk clauses took 188 seconds total, but the scheduled tenth
shrink entered more than 80 exchange rounds and grew the active inequality
bank from 16,384 to roughly 29,600 rows without completing.  The production
campaign therefore learns unshrunk exact clauses continuously; clause
minimization is an optional offline polish, not part of the discovery loop.

Theory rows are globally valid for the fixed modulus and radices, independent
of the candidate shortlist.  Checkpoints can now be supplied as
`--theory-row-source`, allowing top-2, top-4, and top-8 searches to share one
16,384-row exact inequality bank.  Compatible Farkas clauses are shared at the
same time.  The restarted top-4 and top-8 campaigns each imported 43 clauses
and the common bank instead of rebuilding their coefficient oracle from zero.

An optional filled-batch exchange mode adds highest-slack unseen inequalities
when the actual violation set is smaller than the requested batch.  These
proactive rows are valid constraints and do not change correctness; they avoid
long tails in any future offline clause-minimization pass.

Solver-method controls on the identical 16,384-row bank did not beat the
production dual-simplex path.  Primal simplex learned four clauses in 57.4
seconds before entering its own heavy tail; barrier detected infeasibility but
does not expose a Farkas ray, and a barrier-then-dual certificate pass did not
improve latency.  The full 262,144-row `L-infinity` model likewise produced no
result in ten minutes and was retired.

The nested shortlist searches now share both inequalities and compatible
clauses.  Top-4 imported 43 clauses and learned eleven more in 220 seconds,
including one 132-second outlier followed by seven clauses at roughly
4.4--5.8 seconds each.  Its 54-clause checkpoint was then used to restart
top-8.  This clause flow is sound because top-2 is a restriction of top-4,
which is a restriction of top-8; every learned Farkas clause names actual
candidate rows and remains an exact nogood in the larger domain.

### Discovery versus exhaustion

Later campaigns exposed a second hidden tail: Gurobi could return a bounded
Farkas support inside its time limit, while the required unbounded HiGHS
confirmation then ran for tens of minutes.  The per-candidate deadline now
covers both stages.  A candidate whose proof cannot be confirmed in-budget is
placed in an explicit deferred queue and temporarily blocked only in the live
SAT master.  It is never appended to the exact clause database.  Consequently:

- any discovered separator remains fully verified;
- `deferred_exhausted` is distinct from exact `unsat`;
- deferred complete codebooks can be certified separately at longer time or
  different coefficient bounds.

With a 60-second end-to-end cap, the final top-8 checkpoint reached iteration
96: it held 80 exact clauses, 71 deferred codebooks, and the common bank of
16,384 theory rows.  The rapidly growing deferred queue, rather than the SAT
master, became the limiting signal.  The top-2, top-4, and top-8 breadth runs
were therefore stopped instead of spending more compute on candidates that
were almost all entering the unconfirmed tail.

`extract_deferred_modular_candidate.py` converts a deferred complete codebook
into a one-candidate-per-fiber file for independent certification.  Of the
first three top-8 deferred codebooks, candidate 3 was exactly UNSAT at a
`+/-10^9` coefficient bound in 8.08 seconds; candidate 1 was exactly UNSAT at
the better-conditioned `+/-10^7` bound in 7.48 seconds.  Candidate 2 was also
exactly UNSAT at both `+/-10^7` and `+/-10^9`, after 2,385 and 2,422 seconds
respectively, with the same 33-row infeasible support.  Thus all three tested
deferred candidates were exact failures.  These results show why deferral must
not be read as evidence of feasibility: it separates proof latency from
discovery, then resolves the queue without contaminating exact nogoods.

### Global collision-graph law test

`analyze_collision_graph_orientation_law.py` tests whether the selected
orientation of each induced collision edge can be predicted directly from
prime, radix-weight, and collision-graph features.  This invariant target is
preferable to fitting raw threshold coefficients, because multiple coefficient
vectors can describe the same Boolean state.

Across training primes 41, 43, 47, 53, 59, 61, 67, and 73, ordinary linear and
depth-limited tree laws gave leave-one-prime-out edge accuracies of only about
0.44--0.53; external tests on 71 and 79 remained about 0.47--0.52.  Fully grown
trees memorized the training orientations and made all training fibers sinks,
but required 840--1,209 leaves and fell back to about chance accuracy on held
out primes, with no held-out prime satisfying every sink constraint.  This is
an exact negative result for these natural low-complexity feature families,
not a proof that no collision-aware map `phi(p, radix, graph)` exists.

The deferred extractor now also emits the 82 selected zero witnesses in the
format consumed by `exactify_fixed_modular_candidate.py`.  This reconnects the
new structural shortlist to the older lazy integer fixed-codebook ILP: the ILP
tests only coefficient existence for an already selected codebook instead of
re-running the combinatorial state search.

The complete bounded fixed-codebook batch tested all 68 queued candidates
(indices 0 and 4--70) at integer coefficient bounds 65,536 and 1,048,576.
The lazy model proved 49 bounded-UNSAT and timed out on 19.  Re-running those
19 codebooks in the eager vectorized model resolved every timeout as
bounded-UNSAT.  Thus all 68 are infeasible inside the larger coefficient box
and none is SAT.  These bounded integer results must not be confused with the
coefficient-unbounded continuous certificates above; they reject this complete
fixed-codebook shortlist at practical coefficient scale, not every possible
codebook or every possible coefficient magnitude.  The consolidated result is
`p83_top8_fixed_exactification_summary_20260805.json`.

## Reproducible artifacts

- `scripts/analyze_p41_collision_selector.py`
- `scripts/analyze_catalog_collision_rewrites.py`
- `scripts/sample_remainder_state_graph_feasibility.py`
- `scripts/summarize_remainder_state_uniform_samples.py`
- `scripts/optimize_remainder_state_checkpoint.py`
- `scripts/analyze_collision_rewrite_scaling.py`
- `scripts/analyze_matched_radix_transfer.py`
- `scripts/rank_collision_rule_ensemble.py`
- `scripts/analyze_collision_graph_orientation_law.py`
- `scripts/extract_deferred_modular_candidate.py`
- `scripts/summarize_fixed_modular_exactification.py`
- `research_results/fixed_modular_qubo/p41_collision_selector_audit_20260804.json`
- `research_results/fixed_modular_qubo/p41_remainder_uniform_summary_8000_20260804.json`
- `research_results/fixed_modular_qubo/p{41,43,47,53,59,61,67,71,73,79}_collision_rewrite_audit_20260804.json`
- `research_results/fixed_modular_qubo/bottom_up_p41_remainder_complement_exceptionorbits_seed4178{0,1,2,3}_20260804.json`
- `research_results/fixed_modular_qubo/collision_rewrite_scaling_20260804.json`
- `research_results/fixed_modular_qubo/matched_radix_transfer_20260805.json`
- `research_results/fixed_modular_qubo/collision_graph_orientation_law_20260805.json`
- `research_results/fixed_modular_qubo/p83_top8_fixed_exactification_summary_20260805.json`
