# CRT-Coordinate QUBO Multiplication and the Linear-Leaf Frontier

**Working technical draft — not submission-ready.** The construction and
finite certificates below are reproducible. Priority, novelty, and comparison
with the full literature still require a dedicated review. In particular,
this draft does **not** claim a linear-variable multiplication theorem.

## Abstract

We give a deterministic, solver-free QUBO construction for fixed-target and
general binary multiplication using Chinese-remainder coordinates. For an
`n`-bit product it uses `O(n log n)` logical variables; the implemented fixed-
target counts are 13,861, 29,637, and 63,039 variables at 1,024, 2,048, and
4,096 product bits. The remaining superlinear term is isolated in independent
modular multiplication leaves.

For a prime `p`, a leaf exposes the relation `xy = 1 (mod p)` by adjoining the
bounded quotient `q=(xy-1)/p` and a small Boolean state. Every one-state
quadratic energy has the canonical form `A(z)+sB(z)`, with quadratic `A` and
affine `B`. Exact exhaustive certificates give the minimum state width for the
fixed binary quotient representation through `p=31`: zero through 11 and one
from 13 through 31. Coefficient-independent four-row trades give cheap
necessary conditions through every prime at most 509 and need at most two
state bits, but they cease to characterize full exposure at 31. At 47 they
prove that one state bit is impossible for the fixed binary quotient, whereas
2,568 of 37,423 redundant width-seven quotient bases eliminate this trade
obstruction without a state bit. Full exposure for primes 37 and above remains
unresolved.

Thus a uniform `O(log p)` state construction would make the complete CRT
factorization QUBO linear in `n`; the finite evidence does not prove that
lemma. We present the exact construction, obstruction framework, negative
results, and the sharply delimited open problem.

## 1. Scope and terminology

A QUBO is a quadratic function on Boolean variables. An **exposure** of a
relation has energy zero on exactly the visible assignments satisfying that
relation after minimizing over its auxiliary variables, and strictly positive
energy otherwise. A stored leaf is called exact only after rational/integer
reconstruction and exhaustive evaluation of its entire lifted Boolean cube.

Three logically different statements recur throughout this work:

1. A **full-exposure certificate** is an exact QUBO witness or an exact
   infeasibility certificate for a fully specified search family.
2. A **trade bound** is a coefficient-independent necessary condition obtained
   from equal quadratic moments. Passing it is not sufficient for exposure.
3. A **fixed-color rejection** proves only that one assignment of latent states
   cannot be exposed. It says nothing about the state width unless every
   coloring at that width has been covered.

Keeping those scopes separate is essential. Several tempting structural
conjectures fail precisely because a restricted coordinate or coloring was
mistaken for the unrestricted problem.

## 2. Exact CRT-coordinate multiplication

Let `a` and `b` be binary words and let the product range have width `n`.
Choose consecutive pairwise-coprime primes `p_i` until

`P = product_i p_i > 2^n - 1`.

For an exposed integer word `x`, introduce canonical residues `r_i` and CRT
idempotents

`E_i = (P/p_i) (P/p_i)^(-1) mod p_i`.

The single equality

`x - sum_i E_i r_i + P q = 0`

binds every residue to `x mod p_i`. Its quotient has only `O(log n)` bits;
the residue coordinates have total width `O(n)`. Squaring this linear equality
is a QUBO.

At each leaf, the current exact implementation exposes the residue-bit cross
products and enforces

`r_a r_b - r_z - p_i q_i = 0`,

or uses the fixed target residue in place of `r_z`. A `k_i`-bit leaf therefore
uses `k_i^2 + O(k_i)` variables. There are `O(n/log n)` primes of width
`O(log n)`, while `sum_i k_i=O(n)`, so

`Q_CRT(n) = O(n) + sum_i O(k_i^2) = O(n log n)`.

Zero energy implies that `ab-z` (or `ab-N`) is divisible by every `p_i`, hence
by `P`. The absolute difference is smaller than `P`, so it is zero. Conversely,
the constructor deterministically emits the residues and quotients of every
valid multiplication witness.

Implemented logical-variable counts are:

| product bits | fixed `ab=N` | general `ab=z` |
|---:|---:|---:|
| 64 | 652 | 796 |
| 128 | 1,458 | 1,743 |
| 256 | 3,014 | 3,561 |
| 512 | 6,527 | 7,609 |
| 1,024 | 13,861 | 15,996 |
| 2,048 | 29,637 | 33,880 |
| 4,096 | 63,039 | 71,477 |

These counts do not solve the hardware problem. A flat CRT reconstruction is
dense and contains coefficients on the scale of `P`; a balanced tree localizes
the equalities at a variable cost. Simultaneously obtaining linear variables,
sparse bounded-degree coupling, and small coefficients remains open.

## 3. The modular leaf problem

For target one and prime `p`, valid rows satisfy

`xy - 1 - p q = 0`, `1 <= x,y < p`.

The binary words for `x`, `y`, and the bounded quotient `q` are visible. The
identity itself cannot simply be squared: `xy` is already quadratic, so its
square has degree four. Instead we seek a quadratic energy whose projected
zero set is exactly the valid rows.

With one state bit `s` and all other variables collected in `z`, every QUBO has
the unique split

`Q(z,s) = A(z) + s B(z)`,

where `A` is quadratic and `B` is affine. Eliminating the state gives

`A(z) + min(0,B(z))`.

This two-chart form is the principal structural object. A Boolean description
of the valid-row labels is secondary: many label interpolants represent the
same quadratic exposure geometry, and a small label separator need not lie in
the projected exposure cone.

For a nonzero target `t`, a target-one leaf can be reused by normalizing the
right residue `y'` and adding

`t y' - y - p u = 0`.

This equality is linear before squaring and costs `O(log p)` variables. A prime
dividing the fixed target is detected by classical `gcd(N,p)` preprocessing.

## 4. Exact finite state ladder

For the fixed bounded binary quotient representation, exhaustive exact
certificates establish:

| primes | exact minimum extra state bits | reason |
|:---|---:|:---|
| 3, 5, 7, 11 | 0 | exact quotient-only exposure |
| 13, 17, 19, 23, 29 | 1 | trade lower bound plus exact one-state exposure |
| 31 | 1 | exact quotient-only Farkas obstruction plus exact one-state exposure |
| 37, 41, 43 | unresolved | full one-state synthesis has not closed |
| 47 | at least 2 only for the binary trade layer | one-state trade contradiction; full two-state exposure unresolved |

At 31, a 12-row integer Farkas certificate has six valid zero-energy rows and
six invalid positive-margin rows with identical complete degree-two moments.
This proves quotient-only infeasibility even though no four-row residual trade
exists. It is the smallest current demonstration that the trade layer is not a
sufficient proxy for full exposure.

The inexpensive trade census extends through every prime at most 509. Each
fixed-binary-quotient residual system has a coloring with at most two state
bits. One bit first fails at 47, usually through three odd-syndrome trades whose
XOR is `0=1`. This establishes a useful family of necessary bounds, not a
uniform exposure construction.

## 5. Redundant radix coordinates at `p=47`

For six Boolean quotient coordinates, all sorted positive complete bases
covering quotients 0 through 45 can be enumerated exactly. There are 281.
Contextual selection among multiple words for the same quotient reduces the
binary trade minimum from two state bits to one for exactly eight bases; none
is stateless. Extending from positive bases to every Boolean affine/signed
six-coordinate representation yields 3,533 basis/interval pairs and still no
stateless trade witness.

At width seven, the result changes sharply. Of all 37,423 positive complete
bases, exactly 2,568 have a contextual stateless assignment that breaks all
124 four-row trades. Their first-five-weight sums range from 11 through 19;
only 30 have sum 11. Therefore the first witness
`(1,1,1,2,6,11,23)` is not evidence for a unique radix recurrence.

This is exact conservation only at the trade layer:

`6 quotient bits + 1 state bit = 7 quotient bits + 0 state bits`.

The width-seven full stateless exposure search has not produced an exact
certificate. It remains possible that higher circuits reject every one of
these trade-compatible representations.

## 6. What fixed-color failures establish

The original `p=47` two-state trade witness colored only rows that appeared in
residual trades and assigned state zero elsewhere. Complete exposure rejects
it. An exact 145-row integer Farkas certificate has zero quadratic moments and
contradiction right-hand side `-900273881`; all of its supported rows happen
to use state zero. Four additional, deliberately diverse completions of the
same trade syndromes are also rejected.

This does not prove that two state bits fail. It proves that five specific
colorings fail. The unrestricted state labels and QUBO coefficients must be
synthesized jointly, or all colorings must be covered, before a width lower
bound can be asserted. The same limitation applies to rejected fixed
one-state witnesses at 37, 41, and 43.

## 7. Exact negative results that constrain a recurrence

The finite program has ruled out several attractive shortcuts:

- A state depending only on the arithmetic quotient cannot satisfy the first
  residual trade at 13, 23, or 29; exhaustive fixed-witness synthesis closes
  the analogous quotient-function family at 17.
- A single normalized four-parameter arithmetic boundary ray is not shared by
  all tested primes.
- Column-sum chart structure works at 13 but is exactly infeasible at 17 and
  19; displacement-only and aggregate integer-polynomial charts already fail
  at 13.
- At 31, every five-coordinate Boolean affine/signed quotient radix is
  stateless-infeasible under full exposure, covered by 14 exact Farkas
  certificates.
- The four-row obstruction alphabet does not collapse to one small predicate
  family: the current exact 31 census contains at least 17 inequivalent
  predicates with arities 6 through 12.

These are family-specific impossibility results. They narrow the form of a
uniform construction without proving that no such construction exists.

## 8. Conditional linear-variable theorem

Let `s(p)` be the additional state width needed by a target-one leaf after the
`O(log p)` operand and quotient coordinates. If a deterministic exact
construction proves

`s(p) = O(log p)`

for a sufficiently dense family of pairwise-coprime moduli, then every leaf
uses `O(log p)` variables and the direct CRT construction becomes

`O(n) + sum_i O(log p_i) = O(n)`.

Constant state width is sufficient but not necessary. The trade census's
empirical bound of two is substantially stronger than required, yet it is not
a full-exposure theorem. Present projected counts—approximately 4,600, 9,100,
and 17,900 variables for 1,024-, 2,048-, and 4,096-bit fixed products with two
state bits—are therefore explicitly conditional, not completed encodings.

The open problem is now precise: construct the state coordinates and quadratic
separator uniformly, or prove a uniform full-exposure bound by a symbolic
nonnegative decomposition. More per-prime solver witnesses can test the
conjecture, but cannot by themselves establish its asymptotic form.

## 9. Reproducibility map

| result | implementation or certificate |
|:---|:---|
| deterministic CRT constructor and planner | `compiler/crt_tree_multiplication_qubo.py` |
| exact leaf search and verification | `scripts/search_modular_quotient_leaf_qubo.py`, `scripts/verify_modular_quotient_leaf_qubo.py` |
| trade ladder through 509 | `research_results/linear_leaf/trade_ladder.json` |
| scope-separated full ladder | `research_results/linear_leaf/full_state_ladder.json` |
| `p=31` quotient-only obstruction | `research_results/linear_leaf/p31_quotient_farkas_sparse.json` |
| `p=31` radix/affine closure | `research_results/linear_leaf/p31_radix_farkas/`, `research_results/linear_leaf/p31_affine_farkas/` |
| complete `p=47`, width-seven trade census | `research_results/linear_leaf/p47_trade_radix_width7_state0.json` |
| rejected original `p=47` two-state coloring | `research_results/linear_leaf/p47_state2_trade_fixed_farkas.json` |
| diversified trade-compatible sampler | `scripts/sample_modular_trade_state_witnesses.py` |
| cyclic-mother representation search | `scripts/search_cyclic_mother_modular_codebook.py`, `scripts/scan_cyclic_mother_coordinate_pairs.py`, `scripts/scan_cyclic_mother_coordinate_triples.py` |
| exact `p=53` within-operand two-mother partition census | `scripts/scan_p53_two_mother_partitions.py`, `research_results/fixed_modular_qubo/cyclic_two_mother_partitions_p53_20260803.json` |
| exact `p=53` single-mother obstruction-core/coset audit | `scripts/analyze_p53_quadruple_phase_cores.py`, `research_results/fixed_modular_qubo/cyclic_mother_quadruple_phase_cores_p53_20260803.json` |
| structured cyclic codebook/QUBO co-design | `scripts/solve_structured_cyclic_mother_joint_milp.py` |
| instrumented `p=83` half-size recognizer A/B | `scripts/analyze_structural_clause_trajectory.py`, `scripts/compare_balanced_half_size_ab.py`, `research_results/fixed_modular_qubo/p83_h5_timing_ab_20260804/` |
| exact vectorized balanced-flip recognizer | `sat_qubo/modular_qubo.py`, `scripts/profile_balanced_flip_combination_counts.py`, `research_results/fixed_modular_qubo/p83_smallside_vector_probe_20260804/` |
| censored clause curves and uncensored sampled residual supply | `scripts/summarize_structural_clause_curves.py`, `scripts/probe_balanced_flip_residual_supply.py`, `research_results/fixed_modular_qubo/p83_clause_curves_live_20260804.json` |

All numerical theorem claims in a future submission should be generated from
these artifacts during the test/build process. Solver statuses such as
time-limit, interrupted, or merely feasible must remain in an experimental
log and must not appear as mathematical bounds.

## 10. Immediate research decision

The next decisive measurement is full, exact exposure at 37, 41, 43, and 47
with state labels synthesized jointly. Agreement with the trade widths would
justify pursuing a proof that trades are extendable; divergence would identify
the higher-circuit layer that must be characterized. Random fixed-color trials
are useful only for finding upper-bound witnesses and should not consume the
main campaign budget after repeated rejection.

In parallel, the exact `O(n log n)` CRT result, the `A+sB` normal form, and the
certificate-backed negative results are already independent of the linear-leaf
conjecture and form the stable core of this draft.

## 11. Finite catalog deliverable

The asymptotic conjecture is not a prerequisite for the immediate factoring
target. For a prime modulus, one exact target-one leaf is sufficient for every
fixed semiprime target: when `N mod p` is nonzero, rescaling one operand by
that unit transports `xy=1` to `xy=N mod p`; when it is zero, `gcd(N,p)` has
already exposed a classical factor. No per-residue table is required.

Using the consecutive prime prefix gives a simple auditable coverage contract.
An exact table through prime 1,481 contains 234 target-one leaves and exceeds
2,048 product bits. A table through prime 2,897 contains 419 leaves and exceeds
4,096 product bits. The compact fixed-modulus cache is currently consecutive
only through prime 79: 22 prime leaves and approximately 101 coverage bits.
Thus the finite missing workloads are 212 leaves for the 2,048-bit target and
397 leaves for the 4,096-bit target. Prime 83 is the first gap.

This table may mix radix systems and state constructions. Admission requires
an exact projected-zero-set certificate; replacement follows the existing
lexicographic priority `(total variables, max |Q|, nonzeros)`. The generated
manifest is `research_results/linear_leaf/fixed_prime_catalog_plan.json`, with
a compact companion text file and generator
`scripts/plan_fixed_prime_leaf_catalog.py`.

The multiplicative action `(x,y) -> (ux,u^-1 y)` permutes the valid semantic
relation, but it is generally nonlinear in a chosen Boolean radix and does not
preserve the degree-two feature space. Consequently semantic orbit
canonicalization is not, by itself, a sound reduction of the QUBO exposure LP.
It becomes usable only for a coordinate family on which the action is affine,
or after explicitly transporting the entire quadratic feature representation.

The same caveat rules out orbit-batched separation for a generic candidate
QUBO.  If one invalid row has negative candidate energy, a multiplicatively
related row need not have the same energy: semantic equivariance of the
relation is not energy invariance of the Boolean lift.  Every proposed cut
must therefore be evaluated by the actual candidate energy unless invariance
has been imposed and checked on the coefficient representation.

Operand exchange is different.  With identical left and right radices it is a
literal permutation of Boolean coordinates and preserves the inverse
relation.  For a nonredundant zero-auxiliary radix, where each semantic residue
has a unique Boolean word, it is lossless to restrict to symmetric
coefficients.  That argument does not extend automatically to the redundant
radices used here: a QUBO and its swapped copy may choose different Boolean
representatives, and adding them can remove every zero in a semantic fiber.
`scripts/search_modular_codebook_cegar.py` therefore exposes
`--operand-swap-symmetry` as an explicit ansatz; the branch and growth drivers
pass it through.  A SAT result is an unrestrictedly valid certificate, but an
UNSAT result bounds only this symmetry-restricted representative/state family.

The catalog also gives a useful but narrower radix prior.  Inside the complete
six-bit prime band, left-radix leading-one counts are
`1,1,2,3,3,5,5`; the observed seven-bit prefix gives `3,3,4,5`.
The exact partial `p=83` radix `(1,1,1,1,1,6,11,21,40)` continues this
sequence with five leading ones.  This does not determine the tail, radix
width, state width, feasibility, or coefficient bound, so it is used to order
candidate families rather than as a generator theorem.  The generated data
and all per-entry metrics are in
`research_results/linear_leaf/fixed_prime_radix_ladder.json`, produced by
`scripts/analyze_fixed_prime_radix_ladder.py`.

Nearest-catalog radix transfer no longer enumerates every complete partition
of the target modulus.  `nearest_gap_free_subset_sum_bases` performs an exact
best-first search around a prior catalog radix.  Its admissible bound solves
the remaining separable absolute-deviation allocation after relaxing
sortedness and gap-free upper bounds; completed bases therefore leave the
queue in nondecreasing scaled L1 distance.  Gap-free feasibility is retained
exactly in the search itself.  On a synthetic adjacent-prime-scale 12-bit,
15-weight case, the nearest 32 bases are obtained locally in about 3.5
seconds.  This removes exhaustive radix generation as the immediate 12-bit
bottleneck, but proximity to a prior radix does not prove that its codebook
or QUBO transfers.

There is nevertheless an exact combinatorial reduction inside this heuristic
family.  All of these symmetric complement radices are complete sequences
whose weights sum to `p`.  At `p=83`, width nine, fixing the largest feasible
leading-one count to five leaves exactly 20 bases out of 92,263 complete
bases, and the current partial certificate is one of those 20.  At `p=89`
the corresponding family contains only six bases.  The generic driver
`scripts/probe_prime_maxleading_radix_cores.py` enumerates this layer exactly
and tests every member with exact CEGAR.  Operand-symmetric probes are an
optional faster/restricted companion, not the default.  Exhaustion of the
unrestricted layer would exclude only the stated complete-radix template, not
other leading-one layers, widths, asymmetric radices, or latent-state
constructions.

The first unrestricted full-scope breadth control now covers all 20 of these
p=83 bases with the same 82 semantic fibers, batch-256 exact structural
recognizer, and ten-minute limit.  All 20 timed out without coefficients;
none is a catalog leaf or an infeasibility result.  Their trajectories are
materially different: processed candidates range from 24 to 55 and learned
structural clauses from 3,049 to 4,111.  The prior partial-growth favorite
`(1,1,1,1,1,6,11,21,40)` ranks tenth by processed candidates in this matched
full-scope experiment.  Long continuations therefore retain two separate
objectives: `(1,1,1,1,1,5,10,21,42)` maximizes candidate progress, while
`(1,1,1,1,1,5,11,20,42)` maximizes exact clause accumulation.  The
machine-readable ranking is
`research_results/linear_leaf/p83_maxleading_full_breadth_20260804.json`.
These timeout rankings select follow-up trajectories; they do not order radix
feasibility.

The first forward probe at `p=89` tested all six width-nine, five-leading-one
bases.  Every operand-symmetric run found an exact 12-required-fiber core in
one CEGAR iteration and closed 21 inverse fibers.  The best raw coefficient
vertex, for `(1,1,1,1,1,6,12,21,45)`, has `max |Q| = 296` before polishing.
These are partial certificates, not catalog leaves; unrestricted companion
probes and exact growth are recorded separately so the symmetry ansatz cannot
silently become a negative conclusion.

The unrestricted companion also solved all six 12-fiber cores in one
iteration.  It provides no automatic swapped closure, as expected; its best
raw coefficient vertex is 405 for `(1,1,1,1,1,6,12,24,42)`.  This confirms
that the micro-family's positive result is not an artifact of coefficient
symmetry.  The unrestricted seed is the source for the current growth tree.
All eight first growth branches then admitted their selected thirteenth fiber
in one iteration.  The branch adding left residue 50 is especially useful: it
is an unrestricted exact 13-fiber core with `max |Q| = 30`.  It is now the
chained-growth seed.  This is early evidence against reading the large raw
coefficients at 73 and 79 as an unavoidable width transition, although only a
full leaf and subsequent polishing can settle catalog-quality coefficient
behavior at 89.

The same exact shortlist method was then applied retrospectively at smaller
variable counts.  At `p=73`, width eight leaves six maximal-leading complete
radices; all six exposed a 12-fiber unrestricted core in one iteration, and
all eight first growth branches also succeeded in one iteration.  The best
partial core retains `max |Q| = 64`.  At `p=79`, width eight leaves the single
radix `(1,1,1,1,5,10,20,40)`; its initial core and all eight first growth
branches likewise succeeded in one iteration.  These use 16 visible
variables rather than the 20-variable catalog radices.  They are now in
chained growth and are not catalog replacements until full closure.

The protected modulus-61 coefficient reproduction completed at
`max |Q| = 1045`, improving the same 18-variable catalog geometry from 1911.
It passed exhaustive verification and has been promoted through deterministic
JSON/text cache regeneration.  The importer now explicitly ignores
standalone `core_sat` and timeout checkpoints; only complete `sat`
certificates are catalog-eligible.

Two tempting readings of the inventory are excluded.  First, the prime
`k=0` relation is simply `x=0 or y=0`; its regular low-coefficient radix does
not generate the inverse relation.  Second, the catalog's square entry at
modulus 32 is a special power-of-two construction, not evidence that prime
square leaves have been completed through 32.  Radix transfer to the square
search remains a worthwhile seed heuristic, but it requires its own exact
certificate.

Coefficient optimization is tracked separately from discovery.  In
particular the modulus-53 fixed codebook was already polished: the catalog
maximum is 360 and an attempted bound of 238 was exactly infeasible for that
codebook.  This is not a global lower bound over other radices or codebooks.
The 59, 61, 67, 71, 73, and 79 fixed witnesses are being re-polished in
parallel; catalog replacement remains lexicographic and happens only after
exact verification.

The current target-one leaves at 71, 73, and 79 must therefore be described
as *coverage-complete but coefficient-provisional*.  Their present maxima are
11,641, 136,497, and 155,737 respectively.  Those values are unacceptable as
annealer-facing claims even though the zero-auxiliary relations are exact.
They remain in the working cache so CRT coverage is not discarded, but paper
tables must flag them until either the fixed codebooks are polished or a
same-variable-count radix/codebook with smaller maximum coefficient replaces
them.  The optimization order remains variable count, maximum absolute
coefficient, nonzero count, then L1 norm; feasibility at a diagnostic bound
does not by itself finish coefficient minimization.

For the stored modulus-71 codebook, the first bounded audit proved
`max |Q| <= 4096` exactly infeasible in 86.558 seconds.  Thus its coefficient
problem cannot be repaired by choosing a better vertex inside that fixed
zero-field face; a coefficient-qualified 71 leaf requires different witness
representatives, a different radix, or more variables.  A fresh search on the
same 18-variable radix with the size-three-through-five structural library is
therefore a replacement-codebook experiment rather than another polish pass.

The analogous fixed-codebook bounds at 73 and 79 did not settle feasibility:
both `4096` and `16384` reached their 900-second Gurobi limits without an
incumbent or an infeasibility proof.  These are unknown bounds, not lower
bounds.  Compute was consequently redirected from the stale 20-variable
codebooks to full searches over the width-eight maximal-leading-one families
and to continuation of their unrestricted semantic-core trees.

The shortlist hypothesis also requires a scope correction.  The p=89
`max |Q| = 30` result is a 13-fiber unrestricted core, not a completed leaf,
so it does not prove that shortlist radices yield tens-scale full QUBOs.  In
the first full complement-equivariant controls, the sole width-eight
maximal-leading radix at 79 was exactly UNSAT after four two-cycle clauses;
one of the six p=73 radices was exactly UNSAT after two.  These results exclude
only complement-equivariant zero-field codebooks.  Unrestricted searches
remain live, resuming the exact 28-fiber p=73 and 34-fiber p=79 cores one
semantic pair at a time.  Thus coefficient consolidation is being tested in
both the cheap symmetry quotient and the more general codebook space without
silently promoting a restricted UNSAT result to global impossibility.

The balanced-coordinate-flip implementation was also generalized from full
codebooks to partial semantic cores.  Completeness is not used by the moment
identity: an equal-sum collection of selected zero rows and its invalid shared
coordinate flips already form an exact obstruction.  The unrestricted CEGAR
solver now tries half-sizes three through five before its LP/Farkas oracle,
including during incremental core growth.  This transfers the structural
library into the actual unrestricted 73/79 completion path rather than
leaving it confined to the faster complement control.

A solved-prime ladder was added specifically to test whether literal
codebooks, rather than obstruction schemas, provide the desired constructive
transfer.  Adjacent catalog leaves with the same visible-variable count were
tested at 29 to 31, 31 to 37, 37 to 41, 43 to 47, 59 to 61, 61 to 67, 67 to
71, and 73 to 79.  Each target used the preceding leaf and, where available,
an ensemble of the preceding three leaves; rank-zero/rank-one choices and
small randomized top-four variants were tried.  Of 48 fixed-codebook LPs, 46
were exactly infeasible and two at 79 timed out.  None reproduced a target
whose valid leaf is already in the catalog.  This falsifies the present
source-energy representative-ranking rule as a positive prime ladder.  It
remains a cheap rejection heuristic, but it cannot support a twelve-bit
scaling claim.

The scalable object under current evidence is therefore the *structural
conflict family*.  The unrestricted solver now persists a clause kind beside
every learned nogood and reports structural/Farkas counts and their ratio.
This makes the next criterion quantitative: a useful prime-to-prime method
must drive the residual Farkas fraction toward zero while preserving enough
master freedom to find a feasible codebook.  On the six restricted p=73
maximal-leading controls, half-size-three-through-five balanced flips, cycles,
and subcubes already account for 85--96 percent of learned conflicts, but the
runs still did not produce a leaf.  The strongest control had 406 structural
clauses and 18 residual Farkas clauses after 424 iterations; it is the first
targeted half-size-six continuation.  These are promising obstruction-transfer
measurements, not yet a fast constructive solver.

The corresponding p=71 maximal-leading layer contains ten radices.  All ten
full complement controls timed out.  Depending on the radix, structural
trades supplied 64--91 percent of their 198--366 learned clauses.  This
exhausts the scheduled controls, but timeout is not an infeasibility result
and the complement restriction is not the unrestricted codebook problem.

The first unrestricted reconstruction calibration sharpens that diagnosis.
Using the catalog radices but no catalog witnesses, separate two-minute runs
at primes 29, 31, 37, 41, 43, and 47 learned respectively 372, 329, 211, 142,
112, and 79 clauses.  Every one of the 1,245 clauses was a recognized exact
structural trade and no Farkas oracle conflict was needed, yet all six runs
timed out without reconstructing their known leaf.  The continuous theory
solver is therefore not the active bottleneck in this band.  The lazy master
was paying for one structural violation per candidate codebook.

A matched run batched up to 32 distinct balanced-flip nogoods from one
candidate.  It still timed out on all six known leaves.  Across 1,119 master
assignments it learned 14,754 clauses, of which 14,727 were structural and 27
were Farkas conflicts.  Batching therefore exposed many more exact nogoods
but did not materially reduce the number of candidate assignments needed.
Finally, a flexible prior-prime repair retained the top eight target rows per
fiber rather than freezing one transferred codebook.  The four solved targets
31, 37, 41, and 47 again all timed out, with 4,830 of 4,841 clauses structural.
Thus literal labels, local top-eight repair, and one-at-a-time or batched lazy
structural separation have all failed the small-prime reproduction gate.  A
future scaling claim requires stronger master-level propagation or a positive
representative construction, not a longer version of these same campaigns.

### Inverse-pair code audit

The dense structural conflicts motivate treating a complete representative
map as a code on the inverse-pair graph, but the analogy needs one
mathematical qualification.  A balanced coordinate flip is an equality of
degree-at-most-two Boolean *integer moments*.  It is not simply a low-weight
linear dependency over GF(2), and the subset-sum radix map is not a group
homomorphism from the cyclic multiplicative group.  Standard minimum-distance
code constructions therefore do not apply without an additional embedding
argument.

The complete catalog leaves at 29, 31, 37, 41, 43, and 47 were nevertheless
audited in discrete-log order.  Duplicate ground states were treated
existentially: p=29 has three fibers with two choices, so all eight maps were
tested; the other five leaves have a unique zero row in every inverse fiber.
For every primitive root, the audit measured exact ANF degree in the joint
binary coordinates `(log r, log r^-1)`, cyclic period, and GF(2) linear
complexity.  It also tested pooled affine and quadratic coordinate rules using
log/inverse-log bits, residue/inverse bits, radix weight, coordinate position,
side, and optionally modulus bits.

No tested pooled degree-at-most-two rule describes even the 29--41 training
leaves.  Nearly every coordinate sequence has full period `p-1`; the only
exception is one p=31 coordinate of period 15.  Maximum linear complexities
for p=29,31,37,41,43,47 are respectively 16,17,19,21,22,24, close to half
the group order rather than a short recurrence.  Per-coordinate quadratic
interpolants aligned across primes are underdetermined, not predictive: in a
29--41/43--47 split, 1,212 of 1,232 holdout labels are unconstrained.  The
MSB-aligned family additionally forces two wrong labels.

A stronger cyclic-sequence audit avoids interpreting high linear complexity
as nonalgebraic by itself.  It tests periodic autocorrelation and exact
equivalence under exponent shift, unit decimation, inversion, and bit
complement.  This exposes a real local pattern: at p=37,41,47 the high left
coordinates are consecutive shifts of one mother sequence.  Their normalized
shift progressions are `(0,35,34)` modulo 36, `(0,14,28)` modulo 40, and
`(0,28,10,38)` modulo 46; the matching right coordinates read the same shifts
under `t -> -t`.  However, extending the identical audit through p=79 rejects
this as a uniform generator.  At p=53,67,73,79 every coordinate is its own
affine-cyclic class; p=61 and 71 have only isolated pairs, and p=59 has only
two left coordinates in its nontrivial class.  The shift ladder is therefore
a radix-specific compression clue, not a prime-independent code construction.

That last conclusion applies to the *catalog-selected* witnesses, not to all
possible representatives.  A subsequent design experiment imposed cyclic
mother sequences before coefficient synthesis.  For a symmetric positive
radix whose weights sum to `p`, the exponent-indexed word `F(t)` was required
to satisfy the exact integer equations

```
sum_j w_j F_j(t) = g^t,             F_j(t+(p-1)/2) = 1-F_j(t).
```

At p=53 with radix `(1,1,1,2,4,8,16,20)`, every arithmetic-shift suffix of
length at least two is representation-infeasible.  This is not an
implementation artifact: the same MILP recovers the known p=37 suffix only
at step 35 modulo 36 and the p=47 suffix only at step 28 modulo 46.  An
order-independent pair scan then found the missing structure.  The weights
`(2,4,8)` admit one mother sequence at offsets `(0,-1,-2)` modulo 52, even
though the catalog's p=53 witness puts those coordinates in distinct cyclic
classes.  Four additional non-arithmetic three-coordinate designs exist, but
the four-coordinate candidate `(2,4,8,20)` is infeasible for all 22
pair-compatible offset assignments.  These are 22 assignments for one
coordinate set, not 22 distinct quadruples.  This proves that arbitrary solver witnesses
can hide a genuine designed cyclic code; it also shows that the p=37--47
suffix rule was too rigid a formulation of that code.

The representation constructor alone is not a QUBO constructor.  The first
fixed representative selected from the clean `(2,4,8)` family has an exactly
infeasible zero-auxiliary coefficient LP, as does the first tested
non-arithmetic `(2,4,20)` family.  The remaining degrees of freedom must be
co-designed with the separator.  A first structured CEGAR kept the mother
offsets as master constraints and converted each coefficient-LP Farkas
support into a no-good over the underlying sequence bits.  Its first supports
still touched 151--156 of 156 master bits, so a joint bounded-coefficient MILP
now exposes all representation, selected-zero, and global-margin constraints
simultaneously.  Forcing the complete right code to be the reflected left
code would impose the raw-swap symmetry that the audit already rejects.
Likewise, the p=37 and p=47 audits show a long mother ladder on the left but
only a two-coordinate mother readout on the right; sharing the entire high
block across operands is stronger than the evidence.

The evidence-aligned formulation therefore imposes the offset ladder on the
left and leaves every right coordinate antipodal but otherwise free.  This is
not merely a relaxation chosen after seeing p=53: at p=37 the formulation
recovers an exact zero-auxiliary QUBO in 44.7 seconds, and exhaustive integer
verification confirms both the complete relation and every designed zero
row.  A still smaller transfer bridge fixes the right map to the catalog's
verified antipodal representatives while synthesizing a new structured left
map and new coefficients.  This bridge also passes p=37 exactly (21.2 seconds)
and reduces the p=53 joint model to only 45 binaries after presolve.

The corresponding p=53 bridge did not close.  With tied left coordinates
`(3,4,5)`, offsets `(0,51,50)`, the catalog right map fixed, and
`|Q| <= 512`, Gurobi reached its 21,600-second limit after 4,952 nodes with
zero incumbents.  The terminal status is `timeout`, not infeasible, and the
run supplies neither a leaf nor a lower bound.  Its exact terminal record is
`research_results/fixed_modular_qubo/structured_cyclic_mother_joint_bridge_p53_20260803.json`.

The first exact enrichment test splits the four high left coordinates between
two mother sequences, while retaining the same total number of represented
coordinates.  Exhausting all 126 pair-feasible nontrivial `(2+2)` partitions
leaves exactly five feasible representation systems and no unknown cases:

```
(3,4):(0,11) ; (5,7):(0,35)
(3,4):(0,17) ; (5,7):(0,35)
(3,4):(0,44) ; (5,7):(0,35)
(3,4):(0,47) ; (5,7):(0,35)
(3,7):(0,33) ; (4,5):(0,51)       (offsets modulo 52)
```

This is a within-operand two-mother construction, not the earlier experiment
that merely assigned independent mothers to the left and right operands.  It
is also not a disguised variable expansion: it replaces the prior `(3+1)`
high-coordinate structure by `(2+2)` at the same radix width.  Representation
feasibility alone is not a QUBO certificate.  In the fixed-catalog-right joint
MILP with `|Q| <= 512`, the `(3,4):(0,44); (5,7):(0,35)` survivor is exactly
infeasible after 391 branch-and-bound nodes.  The other four each reached a
one-hour limit with no incumbent after 928--1,202 nodes.  They remain unknown,
not infeasible.  No two-mother structured QUBO certificate has therefore been
produced or admitted as a leaf.  The exact negative is conditional on both the
coefficient bound and fixed right representative; it does not reject that
left structure with a co-designed right map.

The phrase *two mother* is local to those four high coordinates.  The four
ungrouped coordinates still use independent antipodal sequences, so each new
layout has six independent left sequence blocks in total.  The earlier
three-coordinate mother plus five free coordinates also had six blocks.
Consequently this experiment changes the grouping at fixed representation
dimension; it neither establishes a global mother-count of two nor yet gives
a bounded-parameter constructor.  A meaningful scaling ladder must track both
the number of independent sequence blocks and how many radix coordinates each
shared block covers.

Even a bounded block count would not alone be a uniform constructor.  Every
unconstrained antipodal block currently contains `(p-1)/2` independent Boolean
entries: the six p=53 blocks expose 156 synthesis bits.  For a k-bit prime this
is exponential description freedom in k, irrespective of how many radix
coordinates reuse each block.  A constructive asymptotic result therefore
also requires the mother sequence itself to have a uniform algebraic,
recurrence, or small-circuit description.  Block count measures coordinate
sharing; sequence description and evaluation complexity measure whether the
shared object is actually generatable without a per-prime truth-table solve.

To test the competing coset-mother explanation without interpreting solver
witnesses visually, four deletion-minimal phase cores were extracted from each
of the 22 failed single-mother assignments.  Across the resulting 88 cores,
sizes range from 2 to 6 (mean 3.58).  They show no persuasive concentration in
the index-2, index-4, or index-13 subgroup cosets of the 52-cycle: the observed
one-coset counts are respectively 12, 6, and 0, versus same-size random
expectations 17.20, 4.60, and 0.68.  Thus the evidence currently selects the
two-mother candidates for the expensive full solve; it does not prove that a
coset-indexed family is impossible.  Sweeping primitive roots adds no distinct
cases when all cyclic offsets are already swept, because a generator change
only decimates the exponent coordinate and rescales those offsets.

Cross-prime transfer must consequently be stated in invariant coordinates.
The raw radix-coordinate labels and exponent offsets cannot simply be copied
to p=67: the later catalog radices have different widths and weight layouts,
and an offset depends on the chosen primitive root.  Each offset is therefore
also recorded as the field multiplier `lambda = g^delta mod p`, which is
invariant under reindexing the exponent cycle.  A genuine two-mother generator
must prescribe the partition from the radix weights and prescribe these field
multipliers algebraically; refitting either object at every prime would remain
a per-prime search rather than a transferred construction.

A direct spectral audit of the exact p=37 constructed mother gives no hidden
sparse-spectrum compression.  The independent-left and catalog-right bridge
runs selected the same mother, so they provide one unique sequence rather than
two samples.  Its binary linear complexity is 18 on period 36.  Cyclotomic
division proves that its only zero DFT frequencies are the 18 even frequencies
already forced by antipodality; no allowed odd frequency vanishes.  The four
largest coefficients contain 43.25% of the energy, at only the 16th percentile
of 10,000 random antipodal sequences, while normalized spectral entropy is
0.936 (about the 92nd percentile) and effective support is 14.97 of 18 allowed
frequencies.  Thus this mother is more diffuse, not sparser, than the random
antipodal null under these measures.  This rejects one cheap compression
probe; it is not a lower bound against other descriptions.  The exact-zero and
numerical audit is `scripts/analyze_cyclic_mother_spectrum.py`, with results in
`research_results/linear_leaf/cyclic_mother_spectrum_p37_20260803.json`.

The reproducible tools are
`scripts/search_cyclic_mother_modular_codebook.py`,
`scripts/scan_cyclic_mother_coordinate_pairs.py`,
`scripts/scan_cyclic_mother_coordinate_triples.py`,
`scripts/scan_p53_two_mother_partitions.py`,
`scripts/analyze_p53_quadruple_phase_cores.py`, and
`scripts/search_structured_cyclic_mother_cegar.py`, with the joint formulation
in `scripts/solve_structured_cyclic_mother_joint_milp.py`; their p=53
representation and obstruction artifacts are stored under
`research_results/fixed_modular_qubo`.

One shared algebraic law is exact.  For every audited catalog prime from 37
through 79, both radix sums vanish modulo p and an antipodal selection obeys

```
C(-r) = 1 - C(r).
```

For p=53,59,61,73 the zero set has two duplicated fibers; all choices were
enumerated and the audit explicitly selects a complement-equivariant map
rather than letting an arbitrary representative break the law.  This
antipodal law is the representative-level content of the zero-field
complement construction and halves the semantic choices.  It is not an
inverse/swap code: among the unique-map leaves at 37,41,43,47, the fractions
of selected rows respecting raw inversion and operand swap are only 2/3, 0,
1/7, and 4/23.  Thus
the inverse graph's two-cycles do not carry a common swap-equivariant label.
The antipodal law is being tested separately as a constructor by rebuilding
the four known leaves under complement symmetry from the outset.  All four
matched two-minute reconstructions timed out: p=37,41,43,47 explored 165,
334, 65, and 65 assignments respectively.  Their structural/Farkas splits
were 81/84, 273/61, 25/40, and 40/25.  Hence antipodality materially reduces
the code space but is not the missing representative generator even on
already-solved leaves.  The full audit is generated by
`scripts/analyze_inverse_pair_codebooks.py` and stored
in `research_results/fixed_modular_qubo/inverse_pair_codebook_audit_20260803.json`.
The extended p=37--79 audit is stored in
`research_results/fixed_modular_qubo/inverse_pair_codebook_audit_p37_p79_20260803.json`.
The reconstruction artifacts are in
`research_results/fixed_modular_qubo/prime_complement_reconstruction_20260803`.

The square-leaf search now uses the same exact semantic-core discipline but
requires beam expansion rather than one greedy continuation.  For `p=29`,
input radix `(1,2,4,8,14)`, the quadratic-residue-ranked output scan retained
32 of 3,066 exactly enumerated width-five output bases and tested the leading
16 pairs.  Fourteen pairs admitted the initial 12-input zero-auxiliary core.
The three smallest-coefficient seeds were not the most extensible: several
other pairs admitted 15 or 16 of all 17 possible first additions, while
candidates 10, 13, and 14 admitted every one.  Consequently coefficient size
is used only after feasibility/variable count for discovery as well as for
catalog replacement.

`scripts/branch_modular_square_semantic_core.py` performs an exact fan-out
over missing input fibers and records SAT and UNSAT children separately.  Its
tests make the scope of a negative result explicit.  In the current tree,
candidate 005 has a terminal 17-fiber core, candidate 006 has terminal
18-fiber cores, candidate 013 has a terminal 18-fiber core, and candidate 014
has a terminal 17-fiber core; each statement
means every one-step extension of that named core was exactly UNSAT.  It does
not exclude other active-core paths, output radices, widths, or auxiliary
states.  Full-relation searches with one auxiliary are exactly UNSAT for
candidates 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 14, and 15 (candidate 14 required 524
learned clauses).  Candidates 10 and 13 are the only remaining
one-auxiliary radix searches and remain
experiments until they return `sat` or `unsat`; three two-auxiliary searches
are also running as upper-bound discovery attempts.  Incremental
two-auxiliary growth is materially easier than imposing all 29 witness fibers
at once: candidate 000 has reached an exact 23-fiber core and candidate 013
has reached 22 from 12-fiber seeds.  These remain partial upper-bound
experiments, not square catalog entries.  The best current 23-fiber candidate
has `max |Q| = 260` and 79 nonzero coefficients before polishing.
An independent three-auxiliary path has also reached 23 fibers with
`max |Q| = 278` and 91 nonzeros, but it uses one more variable and is retained
primarily as an easier completion control.

The product growth snapshot has also moved beyond the earlier short cores.
The width-eight `p=73` candidate has reached an exact 28-fiber core.  The
width-eight `p=79` candidate has reached 34 fibers, and the `p=83` candidate
has reached 33.  At `p=89`, resuming the previously timed-out step proved the
29-fiber core SAT after 21 CEGAR iterations.  None is a catalog leaf until all
semantic fibers close; timeouts and currently running successor steps remain
neither SAT nor UNSAT claims.

### Parametric-decoder and signed-square corrections

A proposed cross-prime decoder interpretation suggested comparing the small
`p=89` coefficient vertex directly with the width-eight `p=79` shortlist
vertex.  That comparison is not currently well posed.  The `p=89` value 30
belongs to an unrestricted 13-fiber core, while the new `p=79` radix has only
reached a 34-fiber core.  Neither is a complete leaf, and an LP coefficient
vertex for a partial core is highly non-unique.  Moreover, these searches have
zero auxiliary bits, so they are not the separate canonical-quotient
`A(z)+s B(z)` family.  A coefficient recurrence must be tested as a constrained
feasibility family on complete semantics, not inferred by fitting two
arbitrary partial vertices.

There is a genuine common invariant in the complete catalog.  Every complete
odd-modulus target-one leaf from modulus 37 through 81 has operand bases
summing to the modulus and is a zero-field Ising model.  (The power-of-two
leaves use a different asymmetric construction.)  In Boolean coefficients
this is the exact identity

```text
2 l_i + sum_{j != i} q_ij = 0
```

for every coordinate, hence simultaneous complement implements
`(x,y) -> (-x,-y)` without changing the energy.  The checked-in script
`scripts/analyze_catalog_leaf_symmetry.py` regenerates this audit directly
from the complete JSON catalog.  The stored vertices are not operand-swap
invariant and generally break permutations of repeated equal-weight digits;
that does not exclude other symmetric vertices, but it prevents treating the
raw coefficient arrays as values of an already identified weight-only law.

The superficially analogous signed-square quotient does not transfer for
free.  Suppose an input radix realizes `x -> -x` by complementing all input
bits while output and auxiliary coordinates are fixed.  Invariance of a
quadratic under this partial complement forces every input-output and
input-auxiliary coupling to zero.  After minimizing the auxiliaries its energy
therefore has the separable form `F(x)+G(y)`.  If two inputs have different
square outputs, their two valid zero equations and the two crossed invalid
strict inequalities sum to the contradiction `0 > 0`.  Thus no such
invariant quadratic exposes a nonconstant square graph.  A viable quotient
must transform output/code-state coordinates as well, rather than merely use
a signed input radix.  The Legendre symbol does not supply the missing state:
on valid square outputs it is `+1` for every nonzero output (and `0` only at
zero), so it cannot distinguish the nonzero root fibers.

The first direct consequence of the audit is a bounded structural recheck on
the new high-closure radices, rather than on the older asymmetric discovery
wave: symmetric width-eight bases `(1,1,1,1,5,10,20,34)` at 73 and
`(1,1,1,1,5,10,20,40)` at 79, plus the current width-nine bases at 83 and 89.
These four jobs use the complement-quotiented zero-field alternating engine
and write to `zero_field_shortlist_20260803`.  Until a job emits and verifies
a complete `sat` certificate, it is a structural search rather than a catalog
result.

### Canonical fixed-face experiment

The zero-field observation does not make the ground words a linear kernel.
The condition `C + sum J_ij s_i s_j = 0` is one scalar quadratic equality;
it does not imply `J s = 0`, and the ground-state set is not closed under
linear combination.  Nor does the integer identity `xy - 1 - p q = 0`
immediately give a quadratic Gram penalty in radix bits: squaring that
quadratic residual is quartic, while omitting `q` leaves a union of many
integer product levels.  Consequently a closed-form Gram matrix is a new
lemma to prove, not a consequence of bilinearity.

There is also still discrete non-uniqueness with zero auxiliaries.  Expanded
radices give many raw words for the same residue, so the existential leaf is
a union of fixed-codebook exposure cones.  An analytic center of that union
is undefined.  To test the strongest well-defined version of the proposal,
`scripts/canonicalize_zero_field_leaf.py` fixes the complete raw zero set of
one catalog certificate, fixes invalid margin to one, and minimizes the
strictly convex objective

```text
C^2 + sum_{i<j} J_ij^2.
```

This yields a unique minimum-L2 representative of that stored zero face.
Global inequalities are separated exhaustively over one representative of
each simultaneous-complement orbit, in bounded NumPy chunks.  All eight
instances below reached the unique optimum with invalid minimum energy at
least one and selected-zero error below numerical tolerance.

| modulus | variables | Toeplitz relative residual | residual rank | rank at 90% energy | rank at 99% energy | weight-local residual |
|---:|---:|---:|---:|---:|---:|---:|
| 37 | 12 | 0.8870 | 12 | 5 | 8 | 0.0000 |
| 41 | 12 | 0.7626 | 12 | 5 | 9 | 0.5487 |
| 43 | 14 | 0.7901 | 14 | 4 | 9 | 0.5426 |
| 47 | 14 | 0.8814 | 14 | 6 | 10 | 0.7542 |
| 53 | 16 | 0.8876 | 16 | 5 | 11 | 0.8696 |
| 61 | 18 | 0.8794 | 18 | 7 | 13 | 0.9115 |
| 73 | 20 | 0.8658 | 20 | 5 | 13 | 0.8450 |
| 79 | 20 | 0.8739 | 20 | 7 | 14 | 0.7488 |

Here the Toeplitz fit uses separate displacement channels for the left-left,
right-right, and left-right blocks.  Its residual is large and numerically
full rank in every instance, so the proposed block-Toeplitz plus small-rank
correction is not present on these canonical stored faces.  The weight-local
fit groups entries by `(block, w_i, w_j)`; except for the nonredundant
modulus-37 radix, repeated equal-weight coordinates strongly break a formula
depending only on the two local weights.

Aligned same-width canonical coupling vectors are likewise uncorrelated:
cosine similarities are `0.1121` for moduli 37/41, `-0.0310` for 43/47, and
`-0.0271` for 73/79.  This rejects direct interpolation of the stored-face
canonical matrices.  It does not exclude a generator that first constructs a
different uniform codebook face or depends on the entire radix rather than
local weights.  `scripts/analyze_canonical_zero_field_family.py` generates
the complete comparison in
`research_results/linear_leaf/canonical_zero_field_family_37_79.json`.

### Uniform complement-paired codebook rules

Fixing a codebook does turn coefficient recovery into one convex problem, but
fixed canonical codebooks are not an untested idea.  The earlier modulus-43
exhaustion already rejected lexicographic, reverse-lexicographic,
minimum-Hamming, and maximum-Hamming complete codebooks on all 701 symmetric
width-seven radices.  The stricter proposal tested here first enforces

```text
g_p(-r) = bitwise_complement(g_p(r))
```

and only then applies largest-weight greedy, lexicographic,
reverse-lexicographic, minimum-Hamming, or maximum-Hamming selection to one
representative of each sign orbit.  Left and right operands were allowed to
choose their policies independently, giving 25 ordered rule pairs rather
than silently imposing operand-swap symmetry.

Every one of the 25 fixed codebooks is exactly infeasible already at modulus
37.  All share a cancelling pair of two-cycle trades.  The four selected
valid semantics are

```text
(3,25), (12,34), (7,16), (16,7),
```

and re-pairing their right codewords gives the invalid semantics

```text
(3,34), (12,25), (7,7), (16,16).
```

For every ordered policy pair, the valid and invalid four-row collections
have exactly the same sums of every Boolean monomial of degree at most two.
Therefore every quadratic assigns the two collections the same total energy;
it cannot make all four selected rows zero and all four invalid rows strictly
positive.  This is an integer moment identity, not a numerical optimizer
verdict.  `scripts/audit_uniform_complement_codebooks.py` regenerates the raw
rows and certificates in
`research_results/linear_leaf/uniform_complement_codebook_p37_trades.json`.

The successful catalog face shows the required correction is genuinely
representation-dependent.  Even the closest rule pair,
reverse-lexicographic/reverse-lexicographic, matches only 20 of the 36 stored
modulus-37 semantic witnesses.  Within the displayed obstruction it matches
the catalog at `(7,16)` and `(16,7)` but must change the representations at
`(3,25)` and `(12,34)` (and their complement partners) to escape the trade.
Thus complement symmetry is a sound quotient, but complement symmetry plus
any of these independent per-residue canonical selectors is not the missing
uniform face rule.  A surviving generator must make more contextual choices,
for example depending jointly on the inverse pair or on accumulated trade
constraints, rather than decode each residue independently by a standard
canonical expansion.

### Contextual patch radius at modulus 37

The matching-decoder interpretation needs one precision.  For target one,
each nonzero residue `r` has only the valid partner `r^-1`; a selected
representation of `3` is never separately chosen for the invalid partner
`34`.  The obstruction creates that invalid row by recombining the left and
right halves of *different* selected valid witnesses.  The extra freedom in
a joint selector is therefore the ability to coordinate those halves across
the entire inverse matching, destroying the factorization
`left_code(r) + right_code(r^-1)`.  It is not literal dependence on a second
valid partner.

`scripts/analyze_contextual_patch_radius.py` tests the proposed local repair
architecture on the reverse-lexicographic modulus-37 codebook.  The four
valid fibers in the first exact trade lie in four distinct simultaneous-
complement orbits.  Each anchor fiber has four raw representatives.  The
script exhausts all

```text
4^4 = 256
```

complement-symmetric reassignments of exactly these named fibers and their
complement partners.  Every resulting fixed-codebook LP is infeasible.  In
particular, changing the two trade witnesses that differ from the catalog
does remove all currently recognized two-cycle, three-cycle, and subcube
trades, but the complete LP remains infeasible.  Thus absence of the present
small trade alphabet is not sufficient for quadratic exposure, and a trade
does not in general identify a self-contained repair neighborhood.

As an oracle diagnostic, reverse lexicographic differs from the stored face
on 16 fibers, or eight complement orbits.  Replacing catalog orbits in order
of Hamming radius gives no feasible fixed LP through radius three.  At radius
four, the following eight fibers give a feasible mixed codebook:

```text
(9,33)  (28,4)
(11,27) (26,10)
(12,34) (25,3)
(17,24) (20,13)
```

The LP point rationalizes with denominators at most four to an integer
zero-field Ising certificate.  Exhaustive exact evaluation of the 2048
simultaneous-complement quotient rows gives selected energy zero, minimum
valid energy zero, and minimum invalid energy four; the largest absolute
integer coefficient is 694.  This proves that a contextual patch can be
sparse at `p=37`, but not that the displayed four-orbit patch is uniquely or
globally minimum.  The radius search uses a previously discovered catalog
face as an oracle, and the infeasible LP outcomes have not each been supplied
with exact rational Farkas certificates.  It is therefore a measurement of
the architecture, not a prime-uniform generator.

The decisive methodological correction is that "detect and patch" is still
a finite constraint search: the recognizer names an obstruction, while the
choice among alternate witnesses must avoid both present and future
obstructions and ultimately pass the full fixed-codebook LP.  The complete
machine-readable audit, including the selected mixed codebook and exact
integer feasible certificate, is stored in
`research_results/linear_leaf/contextual_patch_radius_p37.json`.

The same unchanged reverse-lexicographic base is less favorable at modulus
41.  Its first trade has only 32 complement-symmetric local assignments, all
fixed-LP infeasible.  The base agrees with the catalog on 18 of 40 fibers and
differs on eleven complement orbits.  Exhausting all `2^11 = 2048`
base-versus-catalog mixtures finds only the full eleven-orbit catalog
replacement feasible.  This does not exclude other raw representatives, so
`scripts/search_contextual_codebook_hamming_ball.py` performs the stronger
catalog-independent enumeration.  It permits every alternate raw witness on
each changed complement orbit.  All 2898 codebooks through Hamming radius
three are infeasible:

| radius | codebooks |
|---:|---:|
| 0 | 1 |
| 1 | 27 |
| 2 | 335 |
| 3 | 2535 |

Radius four remains open.  Hence a constant patch bound of four is not yet
formally excluded, but the certificate-local architecture is: the named
trade cannot be repaired inside its own fibers at either modulus, and at 41
even three arbitrary contextual orbit changes anywhere in the codebook do
not suffice.  The p=41 audit files are
`research_results/linear_leaf/contextual_patch_radius_p41.json` and
`research_results/linear_leaf/contextual_hamming_ball_p41_r3.json`.  As at
p=37, the feasible endpoint has an exact integer certificate, while the many
infeasible fixed-LP decisions are solver results rather than individually
rationalized Farkas certificates.

### Exact missing circuits and transfer

The preceding negative results do not prove that a closed-form generator does
not exist.  They exclude several concrete selector classes and a radius-three
neighborhood of one base.  Radius four, other bases, nonlocal constructions,
and different radix families remain open.  They also do not establish that
the obstruction alphabet already implemented is complete: the p=37 local
repair is a direct counterexample to "no recognized trade implies feasible."

Exactifying fixed-face infeasibility is inexpensive.  The rational extractor
`exact_modular_qubo_farkas_certificate` takes about 0.2 seconds on the
12-variable reverse-lexicographic faces.  To expose genuinely missing
structure rather than rediscover a four-row cycle, the checked-in analysis
first chooses a base/catalog mixture on which the old cycle and subcube
recognizers return nothing, extracts a rational ray, and deletion-shrinks its
selected-row support.

At modulus 41 this produces a six-selected-row, six-invalid-row certificate
with weights `-1` and `+1` and contradiction six.  It is therefore an exact
equal-moment trade, not an opaque numerical ray.  More importantly, it has a
simple combinatorial description.  Toggle one fixed Boolean coordinate on
each of six selected rows.  Three selected rows have toggle bit zero and
three have toggle bit one; the sums of every other coordinate agree between
those two triples.  Consequently the toggle preserves all constant, linear,
and quadratic moment sums.  When all six toggled rows are invalid, no
quadratic can expose the selected six rows.

This gives a new bounded-cost recognizer,
`find_balanced_coordinate_flip_trade`.  For each coordinate and fixed small
half-size it hashes subset coordinate-sum vectors on the zero and one sides.
The p=41 circuit is found with half-size three, without an LP.  Thus the first
Farkas experiment expands the obstruction alphabet rather than showing that
the higher circuits are structureless.

A catalog-wide reverse-lexicographic scan finds this same *family* at 10 of
13 applicable complementing radices: moduli 41, 43, 47, 49, 53, 59, 61, 71,
79, and 81.  It is not found on that one base at 37, 67, or 73.  Every found
instance is independently verified as an exact equal-moment identity; it is
not inferred by coefficient similarity.  This is the first positive evidence
for transfer at the level that matters for a no-good library: the literal
rows vary, while one small combinatorial obstruction schema recurs across
prime and composite moduli.  The scan is reproducible with
`scripts/scan_balanced_coordinate_flip_trades.py` and stored in
`research_results/linear_leaf/balanced_coordinate_flip_scan_20260803.json`.

Transfer is a separate question.  The first exact audit uses a deliberately
strict coefficient-free family: operand swap, coordinate permutations or
injections, and constant added coordinates.  Such maps preserve every
degree-at-most-two moment identity exactly.  Neither the shrunk p=37 circuit
nor the p=41 six-row circuit has even a valid-zero embedding under this family
at any other tested catalog radix among moduli 37, 41, 43, 47, 49, and 53.
This is evidence against *direct coordinate transfer*, not against all
semantic or graph-template transfer.  A reusable no-good library will need a
broader embedding language, and its transfer density must be measured rather
than assumed.

The extractor, shrinker, and transfer audit are implemented in
`scripts/analyze_fixed_codebook_farkas_circuits.py`; the complete rational
rows and embedding counts are in
`research_results/linear_leaf/fixed_codebook_farkas_transfer_20260803.json`.

### Matched p=83 pruning experiment

The transferred family is currently a *lazy* propagator, not a set of clauses
precompiled into the SAT master.  It checks each selected codebook before the
LP/Farkas oracle.  It therefore reduces expensive residual theory calls but
does not reduce construction of the width-18 truth table or initial option
domains.  Claims that the solver already starts fully pre-pruned would be
premature.

A matched A/B experiment used modulus 83, target one, symmetric radix
`(1,1,1,2,3,5,10,20,40)`, seed 83041, the same persistent SAT master and
Gurobi theory oracle, four threads, and a three-minute search budget.  Cheap
recognizers were ordered as two-cycle, balanced coordinate flip (library arm
only), subcube, then three-cycle.  Dense rational certification was deferred
in both arms so that this run measured pruning throughput; structural trade
clauses remain exact, while residual Farkas supports in this run are marked
heuristic until separately exactified.

| metric | balanced library | baseline |
|---|---:|---:|
| completed iterations / clauses | 32 | 18 |
| exact structural clauses | 26 | 9 |
| balanced-coordinate clauses | 22 | 0 |
| subcube clauses | 3 | 8 |
| two-cycle clauses | 1 | 1 |
| residual heuristic theory supports | 6 | 9 |
| loop seconds | 190.81 | 187.35 |
| clauses per loop second | 0.168 | 0.096 |

Thus the library arm processed 78% more candidates, improved clause
throughput by approximately 1.75 times, and encountered fewer residual theory
conflicts despite exploring farther.  Both arms timed out and neither found a
QUBO.  This is direct evidence of useful width-nine pruning, but it does not
show that new-family counts are bounded, that p=83 closes, or that twelve-bit
leaves are reachable.  The matched checkpoints, logs, and generated
comparison are in
`research_results/fixed_modular_qubo/balanced_flip_ab_throughput_20260803`
and `research_results/linear_leaf/balanced_flip_p83_ab_20260803.json`.

A later provenance audit narrows the scope of these historical comparisons.
Their 41-entry `group_sizes` vectors match exactly the option domains obtained
from `semantic-lefts=1,...,41`; the current full target-one problem has 82
ordered semantic fibers.  The old script did not store that active-fiber
metadata and encoded clauses with unstable small selector identifiers.
Consequently the throughput ratios above are evidence for pruning on a
41-fiber partial core, not measurements of a complete 82-fiber p=83 master.
They remain valid exact obstruction-discovery experiments, but the scope must
not be inflated into full-leaf progress.

The same comparison was repeated on the other two symmetric p=83 radices
from the geometric campaign.  These change the representative domains rather
than merely changing a nominal seed; the persistent SAT path was observed to
be deterministic, so repeated seed values alone do not provide independent
trajectories.

| radix | clauses library/base | throughput ratio | balanced clauses | residual supports library/base |
|---|---:|---:|---:|---:|
| `(1,1,1,2,3,5,10,20,40)` | 32 / 18 | 1.75 | 22 | 6 / 9 |
| `(1,1,1,2,2,5,10,20,41)` | 28 / 19 | 1.47 | 17 | 3 / 6 |
| `(1,1,1,2,2,5,10,21,40)` | 31 / 21 | 1.50 | 22 | 3 / 6 |

The improvement therefore survives three materially different p=83 option
domains: 1.47--1.75 times higher clause throughput, with fewer residual
theory supports in every case.  None of the six arms solved the leaf.  The
cross-radix checkpoints and comparisons are stored under
`research_results/fixed_modular_qubo/balanced_flip_ab_radices_20260803` and
as `research_results/linear_leaf/balanced_flip_p83_ab_r2_20260803.json` and
`balanced_flip_p83_ab_r3_20260803.json`.

The first residual library support was audited separately rather than trusted
as a heuristic clause.  Rational exactification reduced its retained 37
options to an exact 29-option no-good with 74 lower rows and positive
contradiction `2545935929351/259126168312`.  Its 29 selected-row weights are
all distinct, as are its 74 lower-row weights; only one selected weight has
unit magnitude.  This ray therefore does not immediately expose another
small unit-weight combinatorial family.  It is a valid exact no-good, but
classifying or shrinking it further is a separate circuit-discovery task.
The full rational certificate is
`research_results/fixed_modular_qubo/balanced_flip_ab_throughput_20260803/`
`p83-library-clause23-exact.json`.

#### Half-size-four expansion

The coordinate-flip identity is not specific to triples.  Equal-size subsets
of any fixed size preserve every quadratic moment under the same hypotheses.
Adding half-size four therefore gives an exact eight-row recognizer, not a
heuristic generalization.  On matched 120-second p=83 runs, sizes three and
four together initially replaced every residual oracle conflict on all three
tested radices:

| radix | processed clauses | half-size 3 | half-size 4 | other exact | residual |
|---|---:|---:|---:|---:|---:|
| `(1,1,1,2,3,5,10,20,40)` | 20 | 4 | 14 | 2 | 0 |
| `(1,1,1,2,2,5,10,20,41)` | 20 | 5 | 11 | 4 | 0 |
| `(1,1,1,2,2,5,10,21,40)` | 18 | 7 | 9 | 2 | 0 |

These first measurements used tuple-valued subset-sum keys and exposed a
recognizer-cost bottleneck.  Packing each coordinate-sum vector into a
collision-free base-`(h+1)` integer reduced a representative half-size-four
scan from about 3.90 seconds to 0.31 seconds, while placing the half-size loop
outermost ensures that all cheaper size-three matches are exhausted first.
The focused regression suite verifies the packed identity exactly.

A later lossless implementation packs combination indices directly into
NumPy arrays, forms signatures with vectorized integer kernels, and sorts only
the smaller coordinate side before probing the larger side.  The same p=41
half-size-four control fell further to 0.0048 seconds and returned an exact
verified certificate.  The bounded vectorized path has an explicit scalar
fallback when either the packed signature exceeds signed 64-bit range or a
side exceeds its configured 20-million-combination memory guard.

With that implementation, a matched three-minute run on the first radix
processed 61 candidates, versus 32 with half-size three alone and 18 with the
coordinate-flip family disabled.  It learned 55 exact structural clauses
(28 size-three, 24 size-four, and 3 two-cycle) plus 6 residual supports.  Its
rate was 0.316 clauses per loop second, approximately 1.89 times the
size-three rate and 3.29 times the disabled-family baseline.  The six
residuals show that sizes three and four do not complete the obstruction
alphabet; the gain is a deeper exact frontier, not closure of p=83.

The same half-size-four family occurs on 10 of the 13 previously scanned
catalog codebooks.  The union of half-sizes three and four occurs on 11 of
13, adding modulus 37; only the tested reverse-lexicographic bases at 67 and
73 lack sizes two through five.  The expanded scans are in
`research_results/linear_leaf/balanced_coordinate_flip_scan_h34_20260803.json`,
`balanced_coordinate_flip_scan_h4_20260803.json`, and the two holdout scan
artifacts.  The p=83 checkpoints and logs are under
`research_results/fixed_modular_qubo/balanced_flip_half4_ab_20260803`.

The first residual after this deeper structural prefix, clause 56 of the
optimized run, was also rationalized.  Exactification shrank 36 retained
options to a valid 29-option no-good with 105 lower rows and contradiction
`3337215198441392072/432416545059469077`.  All 29 selected weights are
distinct and negative, with only one unit weight; the 105 positive lower
weights contain 103 distinct values and no unit weights.  As with the earlier
residual ray, this certificate is exact but does not immediately reveal a
small unit-weight combinatorial schema.  It is stored as
`h34-fast-clause56-exact.json` in the p=83 experiment directory.

Crucially, the opaque rational ray did **not** mean that the candidate lacked
a simple obstruction.  Extending the same exact coordinate-flip recognizer
to half-size five crossed clause 56 without invoking Farkas.  In the matched
three-minute run, sizes three through five processed 74 candidates and every
learned clause was structural: 28 half-size-three, 35 half-size-four, 7
half-size-five, and 4 two-cycle clauses.  The rate was 0.385 clauses per loop
second, 1.22 times sizes three/four, 2.30 times size three alone, and about
4.01 times the original disabled-family baseline.  The run still timed out,
so this is not a p=83 solution, but it extends the exact zero-residual prefix
beyond the previous frontier and shows that a complicated Farkas certificate
can conceal a member of the same simple parameterized family.  The run is
stored as `h345-fast.json` with aligned per-clause provenance in
`clause_kinds`.

The legacy h345 clauses cannot safely seed the current solver.  The option-size
profile uniquely reconstructs the old 41-fiber scope, but group-major versus
globally sorted row orders and zero- versus one-based selector origins all
recover zero of the 58 complete balanced-flip identities independently.  The
file therefore lacks enough provenance for lossless migration.  The importer
now reports its imported-clause count, and an optional strict flag rejects a
silent zero-clause cold start.  The migration audit is reproducible with
`scripts/audit_p83_legacy_clause_migration.py` and stored as
`research_results/fixed_modular_qubo/balanced_flip_h6_ab_20260803/`
`legacy_h345_migration_audit.json`.

A fresh matched five-minute experiment then compared half-sizes 3--5 against
3--6 on the full 82-fiber master.  Both arms followed the same 31 candidates
and learned exactly the same 31 structural clauses: 15 cycle clauses and 16
half-size-three coordinate-flip clauses.  Neither arm invoked sizes four,
five, or six, neither called the Farkas oracle, and neither solved the leaf.
Thus this run validates a zero-residual exact prefix on the full scope but
provides no evidence that half-size six improves pruning.  Its checkpoints
and logs are under
`research_results/fixed_modular_qubo/balanced_flip_h6_ab_20260803`.

The required full-scope enabled/disabled control gives a much smaller effect
than the historical partial-core comparisons.  With the same five-minute
budget, seed, 82 semantic fibers, SAT master, and Gurobi theory backend, the
half-size-3--5 arm processed 31 candidates and the disabled arm processed 29,
a 1.069 throughput ratio.  The enabled arm learned 15 cycle and 16
half-size-three clauses; the disabled arm learned 12 cycle and 17 subcube
clauses.  Every clause in both arms was structural and neither arm reached the
Farkas oracle.  Balanced flips therefore provide a small positive full-scope
frontier gain on this trajectory, but the current experiment does not show a
large reduction in theory calls or anything close to closure of p=83.  The
artifacts are under
`research_results/fixed_modular_qubo/balanced_flip_full_ab_20260803`.

Learning several exact coordinate-flip clauses per codebook is materially more
effective than merely extending the recognized half-size.  On the same full
82-fiber problem and approximately equal five-minute loop times, structural
batch size eight processed 43 master candidates versus 31 for batch size one
(a 1.387 ratio) and learned 155 exact clauses versus 31 (exactly 5 times as
many).  The batched arm learned 128 half-size-three and 27 cycle clauses; the
control learned 16 half-size-three and 15 cycle clauses.  Neither invoked the
Farkas oracle or solved the leaf.  This is a genuine full-scope solver
acceleration from amortizing one codebook scan, while remaining only a bounded
trajectory result.  The raw runs and generated comparison are
`research_results/fixed_modular_qubo/balanced_flip_batch_ab_20260803` and
`research_results/linear_leaf/balanced_flip_p83_batch_ab_20260803.json`.

The longer batch-eight continuation does not show clause-supply decay at its
current frontier.  In a snapshot covering iterations 44--347, 304 candidates
added 2,145 exact clauses.  Mean clauses per candidate rose from 6.14 in the
first 64-event window to 7.67 in the last 64; cap-eight saturation rose from
73.4% to 95.3% (and reached 97.9% in the latest 48-event window).  The family
also shifted from predominantly half-size three toward half-size four.  This
is evidence against near-term exhaustion under the current cap, not proof that
SAT closure is impossible.  The snapshot analysis is
`scripts/analyze_structural_clause_trajectory.py` and
`research_results/linear_leaf/balanced_flip_p83_batch8_trajectory_20260803.json`.

A continuation-relative batch-eight/batch-32 control confirms that cap eight
was an engineering bottleneck rather than an exhausted family.  Both arms
started from the identical iteration-340 checkpoint containing 2,251 exact
structural clauses and ran for approximately 309 and 314 loop seconds.  The
batch-32 arm processed 37 new candidates and learned 533 new clauses, versus
26 candidates and 138 clauses for batch eight.  These are 1.400 times the
candidate rate and 3.800 times the clause-learning rate; the cumulative
checkpoint totals are deliberately not used in either ratio.  Every
non-cycle structural event filled its requested cap in both arms.  The final
status of both arms was timeout with no Farkas certificate and no p=83 leaf,
so the result establishes a stronger bounded accelerator, not convergence or
asymptotic scaling.  The comparison and trajectories are
`research_results/linear_leaf/balanced_flip_p83_batch32_ab_20260803.json`,
`research_results/linear_leaf/balanced_flip_p83_batch8_matched_trajectory_20260803.json`,
and
`research_results/linear_leaf/balanced_flip_p83_batch32_matched_trajectory_20260803.json`.

The next matched continuation doubled the cap again from 32 to 64.  Starting
from the same iteration-380, 2,849-clause checkpoint, batch 64 processed 57
candidates and learned 1,884 clauses in 601 loop seconds; batch 32 processed
50 and learned 980 in 606 seconds.  The resulting ratios are 1.150 for
candidate rate and 1.939 for clause-learning rate.  The mean latency of a
multi-clause structural event was nearly unchanged (19.94 seconds for batch
64 versus 19.71 for batch 32), and every multi-clause event filled its cap.
This isolates the dominant cost as the codebook scan rather than collecting
the additional 32 witnesses, and makes cap 64 the evidence-backed campaign
setting at this frontier.  Both arms still timed out without invoking Farkas
or closing p=83.  The exact comparison is
`research_results/linear_leaf/balanced_flip_p83_batch64_ab_20260803.json`.

Batch 128 preserves the same fixed-cost effect.  From the identical
iteration-437, 4,733-clause checkpoint, batch 128 learned 3,478 clauses over
49 candidates in 605 loop seconds; batch 64 learned 1,814 over 50 candidates
in 613 seconds.  Candidate rate was effectively unchanged (0.994 ratio),
while clause-learning rate increased by 1.945.  Mean multi-clause event
latency was 21.71 seconds versus 21.35, and all 27 and 28 such events filled
their respective caps.  Thus the extra 64 clauses cost only about 0.36 seconds
per recognized candidate in this run.  Neither arm closed p=83 or reached the
Farkas oracle.  The comparison is
`research_results/linear_leaf/balanced_flip_p83_batch128_ab_20260803.json`.

The final cap-doubling control compared 128 with 256 from the shared
iteration-486, 8,211-clause checkpoint.  Batch 256 learned 6,673 clauses over
43 candidates in 626 loop seconds; batch 128 learned 3,600 over 44 candidates
in 618 seconds.  Clause-learning rate increased by 1.830 while candidate rate
fell by only 3.5%.  Unlike the earlier doublings, mean multi-clause event
latency now rose visibly, from 21.53 to 23.96 seconds.  All such events still
filled their cap, and the larger batch reached 123 half-size-five clauses in
addition to the half-size-three/four families.  We therefore retain 256 as
the frontier campaign setting but stop the cap sweep at the first measured
latency increase; this is an engineering choice, not evidence that 256 is a
global optimum.  The exact comparison is
`research_results/linear_leaf/balanced_flip_p83_batch256_ab_20260803.json`.

A later frontier control tested whether the first latency increase meant the
batching benefit had ended.  From the identical iteration-610,
27,205-clause checkpoint, batch 512 learned 8,721 clauses over 34 candidates
in 634 loop seconds; batch 256 learned 6,415 over 40 candidates in 607
seconds.  Clause-learning rate improved by 1.301, while candidate rate fell
to 0.813 of the control.  This is the first clear throughput tradeoff rather
than an almost-free doubling, so batch 256 remains the primary setting and
batch 512 is retained as an independent richer-clause trajectory.  The exact
comparison is
`research_results/linear_leaf/balanced_flip_p83_batch512_ab_20260804.json`.

Per-iteration instrumentation then separated master-solver time from exact
recognizer time.  On the leading candidate radix
`(1,1,1,1,1,5,10,21,42)`, a matched continuation from iteration 100 and
10,300 structural clauses compared active half-sizes 3--4 with 3--5.  The
3--4 arm processed 45 candidates and learned 2,936 clauses in 614.5 loop
seconds; the 3--5 arm processed 18 candidates and learned 2,823 clauses in
627.1 seconds.  Their candidate-rate ratio was 2.551 and clause-rate ratio
1.061 in favor of 3--4.  Mean master time was only 1.36 ms and 1.63 ms,
whereas mean exact structural-scan time was 13.65 s and 34.83 s; the largest
observed scans were 24.01 s and 63.52 s.  The expensive component on this
trajectory is therefore exact trade recognition, not SAT-master solution.
The 3--5 arm did learn 573 new half-size-five clauses, so the comparison does
not show that this family is logically redundant or can never supply a
decisive cut.  It does justify retaining 3--4 as a separate higher-candidate-
throughput trajectory while the 3--5 trajectory remains active.  Neither arm
closed p=83.  Exact logs, trajectories, and the matched comparison are under
`research_results/fixed_modular_qubo/p83_h5_timing_ab_20260804/`.

A second matched continuation tested half-size five every fourth candidate
rather than on every candidate.  From iteration 145 and 13,236 clauses, the
cadenced arm processed 34 candidates and learned 2,937 clauses in 611.8 loop
seconds, including 721 new half-size-five clauses.  The 3--4 control processed
36 candidates and learned 2,791 clauses in 601.7 seconds.  Cadencing retained
92.9% of candidate rate, improved clause rate by 3.5%, and increased mean scan
time by only 7.7%.  It is therefore the measured compromise when the scalar
recognizer is used; neither timeout is a closure result.  The exact comparison
is under `research_results/fixed_modular_qubo/p83_h5_cadence_ab_20260804/`.

The vectorized recognizer was then tested from the same iteration-145,
13,236-clause checkpoint with all half-sizes 3--5 active.  Sorting only the
smaller coordinate side and probing the larger side processed 41 candidates
and learned 5,651 exact clauses in 609.2 loop seconds.  The conservative
vectorized control processed 16 candidates and learned 2,821 clauses in 621.2
seconds.  Candidate and clause rates improved by factors 2.613 and 2.043;
mean scan time fell from 38.81 to 14.85 seconds while mean master time stayed
below 2 ms.  The winning run learned 249 size-three, 2,484 size-four, 2,899
size-five, and 19 cycle clauses.  It timed out without coefficients, so this
is an exact recognizer-throughput result rather than p=83 closure.  The fixed
combination profile, logs, and comparison are under
`research_results/fixed_modular_qubo/p83_smallside_vector_probe_20260804/`
and `p83_h5_cadence_ab_20260804/combination_profile.json`.

The resulting long trajectories do not yet identify a decay curve because
their clause yields are completely censored.  In 32-candidate windows,
candidate 000 rose from 128.5 to 216.2 learned clauses per candidate,
candidate 001 from 152.4 to 224.1 on its last complete window, and the
small-side continuation from 192.3 to 240.1.  Every multi-clause event reached
the 256 cap, however, while every remaining event was a cycle priority
short-circuit that did not scan the larger families.  These observations are
therefore lower bounds, not the total residual obstruction counts.  The
combined censored-curve artifact is
`research_results/fixed_modular_qubo/p83_clause_curves_live_20260804.json`.

An uncensored diagnostic then rebuilt one remaining master model from the
iteration-390, 60,911-clause checkpoint and exhausted each balanced-flip
family separately.  It found exactly 166 size-three, 2,078 size-four, and
21,454 size-five trades: 23,698 fresh exact obstructions on that one late
candidate.  This rules out near-term exhaustion of the recognized family on
the sampled model, but neither proves an infinite supply nor measures all
remaining SAT-master models.  The exact artifacts are
`research_results/fixed_modular_qubo/p83_balanced_residual_supply_20260804.json`
and `p83_balanced_residual_h5_65536_20260804.json`.

Because the vectorized recognizer made large batches cheaper, the earlier
scalar batch knee was remeasured.  From the identical iteration-390,
60,911-clause checkpoint, batch 4,096 processed 35 candidates and learned
24,188 clauses in 615.6 loop seconds; batch 256 processed 32 candidates and
learned 5,642 in 602.1 seconds.  Candidate rate improved by 1.070 and clause
rate by 4.193.  None of the 17 multi-clause batch-4,096 events reached its
cap, so those counts are exact rather than right-censored; their mean was
1,421.8 fresh balanced trades.  Eight-candidate windows contained mean exact
multi-clause counts 1,690.0, 1,342.0, 1,424.5, and 1,189.3, followed by a
partial-window value 1,388.0.  This is a noisy downward shift, not a monotone
decay and not yet evidence of convergence.  The matched comparison and the
uncensored window trajectory are under
`research_results/fixed_modular_qubo/p83_smallside_batch4096_ab_20260804/`.

The promoted batch-4,096 continuation subsequently supplied a longer,
uncensored trajectory.  Between iterations 426 and 608 it grew from 85,099
to 174,314 clauses.  Across its eleven complete 16-candidate windows, the mean
fresh-trade count conditional on a full structural scan was 1,473.8, 835.0,
742.3, 644.4, 563.9, 525.9, 511.2, 471.8, 482.9, 478.8, and 457.1; the following
partial window averaged 457.2.  No multi-clause event reached the 4,096 cap.
Thus the measured residual supply fell by about 69% rather than remaining
flat at its early value.  The four latest complete windows occupy a much
narrower 457--483 band, providing the first evidence of a positive h3--h5
plateau.  This is not a closure or impossibility result, and cycle-priority
events still short-circuit before the larger families are enumerated.  The
snapshot and exact analysis are
`batch4096-continue-current.log` and
`batch4096_continue_current_trajectory.json` in the same result directory.

That plateau motivates a larger-family continuation rather than another
batch increase.  The recognizer now orders coordinates by exact subset-
enumeration cost within each half-size; this is sound because coordinate order
changes only which exact clauses are returned first.  The first iteration of
a half-size 3--6 continuation from the late checkpoint learned the complete
4,096-clause batch in 49.2 seconds: 12 size-three, 185 size-four, 1,569 size-
five, and 2,330 size-six trades.  Size six therefore supplied 56.9% of the
batch and restored right-censoring immediately.  This does not close p=83,
but it overturns the earlier h6 control's absence of evidence: that control
never reached sizes four through six because a priority family fired first on
every candidate.  The next ten events confirmed that this was not a one-
candidate accident: six of the first eleven events were full 4,096-clause
scans and five were cycle short-circuits.  Across the six full scans, size six
supplied 16,298 of 24,576 clauses (66.3%), with mean iteration time 50.7
seconds.  The new pilot is under
`research_results/fixed_modular_qubo/p83_h6_cheapest_coordinate_20260804/`.

The early h6 supply is not yet an h6 plateau measurement.  At iteration 645,
35 of 55 total events had reached the 4,096 cap.  In the last three complete
16-event windows, 28 of 34 full structural scans were capped; the six
uncapped scans averaged 3,835.7 trades.  The h5 tail is an uncensored plateau
candidate with weighted mean 473.4, while h6 is still right-censored.  The
machine-readable comparison is
`research_results/fixed_modular_qubo/p83_recognizer_plateau_curve_20260804.json`;
`scripts/summarize_recognizer_plateau_curve.py` refuses to label a capped tail
as a plateau.  Two further non-overlapping h6 rounds are queued to measure the
floor rather than infer it.

Those rounds completed without closure.  At iteration 871 the h3--h6 arm had
1,004,329 clauses and had learned 835,491 exact structural clauses during the
continuations.  Only 62 of 210 multi-clause events were uncensored; over the
last four complete windows the uncensored weighted mean was 3,736.4 clauses
per scan and 21 of 49 scans still reached the 4,096 cap.  Thus h6 did not
produce the hoped-for lower plateau.  In contrast, the two h5-only ranked
radices continued below their earlier apparent plateau: their latest partial
windows average about 318 and 316 exact clauses, with no capped scans.  The
recognizer ladder is strongly radix-dependent, but direct h6 enumeration
remains a clause-ocean mechanism rather than a construction.

### Affine-checksum codebooks

A compact obstruction certificate replaces the half-size ladder.  Let all
selected zero rows satisfy

```text
a_1 x_1 + ... + a_d x_d = c (mod q),
```

where every `a_j` is nonzero modulo the prime `q`.  A balanced coordinate-flip
trade of half-size `h` preserves the coordinate sums outside `j` but changes
the two checksum sums by `h a_j`.  It is impossible whenever `q` does not
divide `h`.  One affine invariant consequently excludes every such trade for
`1 <= h < q`; it does not enumerate or cache the trades.

The vectorized constructor `scripts/search_affine_checksum_codebook.py`
searches coefficient vectors and checks that the hyperplane intersects every
semantic product fiber.  For the leading p=83 radix
`(1,1,1,1,1,5,11,20,42)`, it found a q=11 hyperplane after 10,073 random
trials.  It eliminates every balanced flip whose half-size is not divisible
by 11, including all searched sizes one through ten.  Half-size counts rows,
not coordinates, so trades of half-size 11, 22, and so on are not excluded.
The same q=11 construction was found for the catalog radices at p=71, 73, and
79 after 15, 0, and 0 trials, respectively.  This is the first structural
restriction in this campaign that becomes cheaper, rather than
combinatorially more expensive, across the full seven-bit band.

This is not yet a QUBO certificate: the checksum chooses a valid
representative in every fiber but does not itself prove quadratic separation
from every invalid row.  `search_modular_codebook_cegar.py` can now consume
the certificate with `--affine-checksum-codebook`, restrict every master
fiber to the hyperplane, and soundly skip all protected balanced-flip scans.
Exact Gurobi theory runs for the q=7 and q=11 restrictions are under
`research_results/fixed_modular_qubo/p83_affine_checksum_20260804/` and
`p83_affine_checksum_q11_20260804/`.

The remaining full-row theory bottleneck was removed by exact constraint
generation.  Instead of loading all `2^18 = 262,144` global energy
inequalities, the persistent Gurobi oracle begins with the selected zero rows,
adds batches of the most violated Boolean rows, and retains those cuts across
codebooks.  Infeasible supports are independently confirmed on the resulting
unbounded small subsystem before becoming SAT clauses; infeasibility of a
subsystem is a sound certificate for the full LP.  On p=83 the first codebook
needed four 512-row batches.  After also disabling a redundant dynamic cycle
scan whose clauses had already been precompiled, the first ten exact Farkas
iterations took 3.52 seconds total, with individual theory checks between
0.21 and 0.84 seconds.  The former path took roughly 40 seconds per iteration.
This changes the practical search rate by about two orders of magnitude while
preserving the full-row verification at a candidate separator.

Coefficient quality is now included in discovery: the cut LP optionally
minimizes the L-infinity or L1 coefficient norm, followed by bounded-
denominator integer reconstruction and exhaustive Boolean verification.  The
q=11 experiment is active at p=71, 73, 79, and 83.  At 20 coordinates the
global space has 1,048,576 rows, but the first exact p=73 and p=79 theory
conflicts remain on the scale of seconds because only violated rows enter the
LP.  These are search-rate and construction results, not catalog leaves until
integer verification succeeds.

The checksum search itself no longer enumerates combined Boolean words.
`search_checksum_factorized_dp` propagates reachable `(residue mod p,
checksum mod q)` states separately through each operand radix, then joins the
two `p*q` tables on the target product fibers.  Its per-coefficient work is
`O((m_L+m_R)pq + |S|q^2)` in the current implementation, polynomial in the
state space and linear in p for fixed q.  It exactly reproduced the p=83
q=11 certificate at the original trial 10,073 in about one second.

Radix entropy, rather than prime width, controlled the larger tests.  A first
13-digit p=521 radix covered only 518/520 inverse fibers after 200,000 trials.
A modularly uniform 13-digit radix with 12--19 representations per residue
covered all 520 fibers at q=13 on trial zero.  At the 12-bit prime p=4093, a
17-digit radix with 23--42 representations per residue likewise covered all
4,092 fibers at q=17 on trial zero in 10.8 seconds.  The resulting leaves
would have 26 and 34 original variables, respectively.  These are complete
checksum codebooks, not quadratic separators; they eliminate half-sizes not
divisible by q but do not rule out q-multiple trades.

A quadratic-rank audit rules out the naive next step at p=4093.  In the 596-
dimensional feature space of 34 binary variables, the 4,092 chosen witnesses
have rank 596 over GF(2).  The same square minor is nonsingular over the
rationals, so only the zero quadratic vanishes on all witnesses; an invalid-
row separation oracle cannot expose this fixed codebook.  Adding four bits
for the exact integer checksum quotient gives a 742-dimensional space and
rank 699.  After removing the 39-dimensional ideal generated by the checksum
equation, four representative-specific quadratic directions remain, but
their maximum margin on 19,995 sampled invalid checksum-slice rows is zero.
Greedy rank-aware reselection lowers the GF(2) rank to 680 (numerical real rank
682) but still has zero sampled margin.  Coverage, quadratic rank, and positive
margin are therefore three distinct gates; future representative selection
must optimize the last two jointly.

At p=521 the zero margin can be certified by an explicit quadratic-span
collision.  The original augmented valid matrix has exact rational rank 411;
adding an invalid checksum-satisfying row with residues `(12,417)` and product
315 does not increase that rank.  Every quadratic vanishing on the selected
valid witnesses therefore vanishes on this invalid row.  Collision-aware
representative selection breaks this particular obstruction: a repaired
codebook has rank 398, increasing to 399 when the same invalid row is appended.
Thus the obstruction is not an invariant of the checksum slice, although a
new collision remains.  This motivates a joint finite-cut master that selects
one representative per fiber and coefficients simultaneously, followed by
global valid/invalid CEGAR separation.

A loose-tolerance bound-1000 joint-master incumbent was subsequently rejected
by independent validation.  Its selected rows missed zero energy by as much as
1.095; choosing the lowest-energy candidate per fiber still left 0.0935, and
the fixed-codebook coefficient LP was infeasible.  It is therefore a numerical
false positive.  The coordinated master must use strict feasibility and
integrality tolerances and pass an explicit postsolve check before it is
reported as SAT.

The known p=31 12-row quotient circuit supplies one higher-circuit control.
An exact `q^rank` syndrome DP proves that no all-nonzero q=11 affine
hyperplane contains all six of its upper rows.  Thus this particular circuit
is removed by a q=11 restriction in that quotient coordinate system.  The
result does not establish that every higher circuit is removed, nor transfer
automatically to an unrelated modular radix.  The certificate is
`research_results/linear_leaf/p31_circuit_checksum_q11_20260804.json`.

Closing p=83 after a bounded number of recognizer sizes would establish a
finite-prime search result, not by itself a width-independent constructor.
The direct size-h recognizer enumerates on the order of `binomial(p,h)`
subsets; for fixed h and a k-bit prime this is exponential in k.  Transfer of
the resulting clause structure, a more compact recognizer, or a uniform leaf
formula is still required before the ladder can support an asymptotic `O(n)`
construction claim.

The exact residual census establishes that the tested obstruction family is
large at one sampled model; it does not provide a growth law in prime width.
In particular, the 166/2,078/21,454 split is confounded by the rapidly growing
number of possible coordinate subsets at half-sizes three, four, and five.
At the same iteration-390 model, the total one-sided subset enumerations over
all coordinates were 603,600, 8,396,758, and 99,380,970, growth factors 13.9
and 11.8.  The corresponding obstruction counts grew by smaller factors 12.5
and 10.3.  This denominator is not a probability measure on matched trades,
but it shows that the raw census is consistent with ordinary combinatorial
opportunity rather than an increasing obstruction density.  The exact profile
is
`research_results/fixed_modular_qubo/p83_balanced_residual_combination_profile_iter390_20260804.json`.
The later decay also rules out treating that single census as evidence of
flat per-candidate supply.  Candidate rate is likewise not a residual-size
measurement,
because a stronger learned clause can remove many unvisited masters without
producing an additional candidate.  The appropriate terminal evidence is an
exact SAT leaf, exact master UNSAT, or a completed residual/cardinality bound.
Until one of those lands, describing batching as either a width-breaking
method or merely a faster route to the same wall would overstate the data.

Allowing auxiliary bits is a distinct lower-envelope representation, not a
relaxation of correctness.  A composable relation penalty must still have the
same minimum on every valid semantic fiber and a strictly larger minimum on
every invalid fiber; otherwise adding the leaf to a factoring Hamiltonian can
bias which valid factors are ground states.  More auxiliaries can change the
representable family, but do not make those semantic inequalities optional.
The existing fixed-codebook two-auxiliary calibration regenerated p=67, while
a five-radix p=71 campaign consumed roughly 6--7 GiB per job for 42 minutes
without an intermediate checkpoint.  A bounded p=83 one-auxiliary fixed-
codebook control was therefore run separately from the free-codebook zero-
auxiliary frontier.  Two p=67-ranked codebooks on the leading p=83 radix both
reached their 900-second limits without verified coefficients, after adding
41,041 and 32,847 active rows.  These are timeouts, not infeasibility
certificates, but they contradict the prediction that one auxiliary makes
this width-nine instance solve in seconds.  The records are under
`research_results/fixed_modular_qubo/p83_fixed_codebook_one_aux_control_20260804/`.
The suggested p=13 pilot is not discriminating because p=13 already has a
zero-auxiliary leaf.

Compiling an inversion circuit remains a valid search-free fallback, but it
does not inherit an `O(k log k)` QUBO bound merely because Euclid has a linear
number of arithmetic iterations.  The live state is a k-bit register: a
conditional subtraction, comparison, or multiplexed register update costs
`Theta(k)` Boolean wires under the available local tiles.  A straightforward
binary-Euclid unrolling is therefore quadratic-size, before quadratization
overheads, unless a separate subquadratic circuit construction is supplied.
The repository's existing Montgomery-REDC factoring construction is a useful
empirical warning rather than such a construction: it has a verified small
witness, but exceeded the 2-GiB construction guard at 128 bits.  Circuit
compilation is consequently retained as a guaranteed fallback and comparison
baseline, not treated as evidence that the compact CRT leaf problem is solved.

These results justify prioritizing exact obstruction recognizers as a solver
engineering path, but not the stronger conclusion that compact generators do
not exist or that the leaf is information-theoretically incompressible.  Full
period, failed low-degree fits, and failed tested recurrence families exclude
those particular description classes; they are not circuit-complexity or
Kolmogorov lower bounds.  The generator hypothesis is weakened within the
audited families, while obstruction recognition is presently the only route
with a controlled positive throughput measurement.

## Constructive supplement, 2026-10-27: non-unit dyadic valuation routing

This supplement supplies missing recursive-CRT target classes; it does **not**
solve the uniform unit-leaf problem or give a linear encoding for factoring
odd integers. The new ports overlap and include affine offsets, so they must
not be inserted into the legacy disjoint-radix JSON under its old semantics.
The on-demand recipe catalog is
`sat_qubo/data/qubo_mod_n_eq_k_valuation_recipes.json`, with a compact TXT peer.
It stores constructor parameters rather than large, cheaply generated QUBOs.

Take an independently verified shared unit leaf modulo `2^q`, on `d` physical
coordinates, with decoders `U=alpha+sum(A_l*x_l)` and
`V=beta+sum(B_l*x_l)`. Both offsets are odd and all weights even. Let `t>=0`
and work modulo `2^(q+t)`. A domain wall `s_j=1 iff j<i`, `0<=j<t`, chooses
`i=v_2(a)` from `0..t`. Introduce `t` free high digits `h_j`, product states
`w_jl=s_j(1-x_l)`, and `z_j=s_j(1-h_j)`. The intended decoders are

`a=2^i U + sum_{j>=i} 2^(q+j) h_j`,

`b=2^(t-i) V + sum_{j<i} 2^(q+t-1-j) h_j`.

Using `2^i=1+sum_j 2^j s_j` and
`2^(t-i)=2^t-sum_j 2^(t-1-j)s_j`, these are affine functions of the physical
coordinates, with no products left in either decoder. Every new coordinate
has a nonzero weight in at least one port. The energy is the parent energy
plus one nonnegative cell

`E(s,x,w)=s-s*x-2*s*w+2*x*w+w`

for each product state, and domain-wall penalties
`s_{j+1}(1-s_j)`. Each cell vanishes exactly on its specified relation.
At any zero, the high-digit cross terms in `ab` vanish modulo `2^(q+t)`,
leaving `ab=2^t UV=2^t`. Conversely, every pair with that nonzero product has
`v_2(a)+v_2(b)=t`; its normalized unit pair is covered by the parent, and its
remaining high digits can be selected freely. The witness constructor
accounts for *unwrapped* affine parent sums when selecting those digits.
Multiplying the right decoder by any odd `c` retargets the same QUBO to
`2^t*c`. Both soundness and completeness concern all semantic pairs, not all
redundant representations.

The unreplicated native-variable count is `d+(d+3)t`. If parent-coordinate
fanout matters, use `m` COPY-linked replicas per parent coordinate, where
`m` is the smallest positive odd integer at least `t`. Distribute the base
decoder coefficient among replicas with signs summing to one. Branch `j`
then uses its own replica, giving `dm+(d+3)t` variables. For fixed `q` and a
fixed parent, both variants have `O(q+t)` variables and interactions; the
replicated variant also has bounded degree, QUBO coefficients and Ising
fields. This is a **fixed residual-width** statement, not a bound uniform in
`q`. At `t=0` the construction simply returns the parent.

For `q=1..6`, the parent itself is a free affine inverse cube:
`U=1+sum_{j=1}^{q-1}2^j*x_j`,
`V=1+sum_j(((1+2^j)^(-1) mod 2^q)-1)*x_j`.
The compiler exhaustively verifies its at most32 assignments. That affine
formula fails at `q=7` and is explicitly rejected there. Larger residual
widths use content-bound existing shared unit leaves, not an extrapolation.

Representative verified children are `n=128,k=2`:13 shared variables,
18 quadratic terms, max physical `|Q|=6;` and `n=64,k=4`:15 shared variables,
25 quadratic terms, max `|Q|=5`. These are **not** claims about disjoint-radix
size or the cost of a complete factoring QUBO. Existing exact linear-modulo
binding equations accept these same shared ports; their cost is not erased.
The `q=1` specialization yields `3r-3` variables, `4r-5` quadratic terms,
max `|Q|=2` and degree at most4 for target `2^(r-1)` modulo `2^r`. It trades
more variables for sparsity compared with the existing dense top-gcd
construction, and does not apply to the unit target of an odd RSA integer.

The component verifier independently interpolates each local truth table,
matches the *entire* child energy polynomial, re-audits the parent cube, and
checks symbolic decoder identities at every domain-wall position. Seven
published small recipes additionally receive complete child-cube audits;
all eight have every semantic pair constructively replayed. No optimizer
is needed to instantiate them. This does not establish that the resulting
recipes minimize variable count or coefficients.

For example, the directly usable shared-port API is:

```python
from sat_qubo.dyadic_valuation_leaf import compile_catalog_valuation_leaf, witness
from sat_qubo.shared_inverse_leaf import binary_binding_equations

leaf = compile_catalog_valuation_leaf(128, 6)  # odd retargeting of the k=2 recipe
bits = witness(leaf, 2, 3)
layout, equations = binary_binding_equations(leaf, 7, 7)
# Energy: leaf['constant'] + sum(leaf['linear'][i]*x[i])
#         + sum(v*x[i]*x[j] for i,j,v in leaf['quadratic']).
```

The binding equations are exact linear-modulo interfaces, not an already
coefficient-bounded compilation of those adapters. An odd-target request
has valuation zero and is intentionally not present in this recipe catalog.

## Unit-catalog addendum, 2026-10-27: copy refinements and coefficient profiles

Cross-checking the existing strict-Q2 source catalog against the variable-first
shared catalog recovered useful smaller cores. These are exact restrictions
of existing source polynomials, followed by Boolean complement gauges with
their affine offsets retained. An independent scalar Gray-code oracle checks
the entire child cube; interpolation at zero, singleton and pair words also
checks the complete source-polynomial and decoder substitution identities.

The shared variable-first catalog now includes `n=27,k=1` at nine physical
variables, maxQ2 and26 couplers. For `n=81,k=1`, the previous13-variable,
maxQ7,66-coupler record is replaced by12 variables, maxQ3 and24 couplers.
A separate13-variable, maxQ2,29-coupler point is retained for a hard coefficient
cap. At2048, retaining one copy that full contraction would identify gives
20 variables, maxQ2,55 couplers, zero Ising field, max `|J|=1/2` and maximum
degree14. Its direct ten-bit binary controller is preserved. The smaller
19-variable/maxQ3 default is **not** overwritten by that capped point.

The finite source-relative accounting is important. The source2048 copy
classes have one full19-coordinate quotient, whose merged couplers exclude
maxQ2 under every literal gauge. Of the12 one-extra-coordinate refinements,
only one has couplers small enough; all its Boolean gauges were checked.
This proves a minimum *within that source copy-partition/gauge family*, not
a global19-coordinate lower bound or an all-width inverse compiler.

The new coefficient-specific catalog is
`sat_qubo/data/qubo_mod_n_eq_k_shared_maxQ2.json` with its generated TXT peer.
It covers every modulus already present in the strict disjoint-Q2 source
catalog, including previously known prime cases13,17,19 and23; recovering
those API cases is not new prime discovery. The unit-modulus2 case has zero
native coordinates and constant decoder values1. The legacy disjoint main
and strict-Q2 JSONs remain unchanged: the2048 COPY bridge ties their31-variable,
maxQ3 incumbent but loses on nonzero count, so it is correctly rejected.

```python
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf

compact = compile_shared_inverse_leaf(81)                    # 12 variables, Q3
capped = compile_shared_inverse_leaf(81, coefficient_cap=2)  # 13 variables, Q2
capped2048 = compile_shared_inverse_leaf(2048, coefficient_cap=2)  # 20, Q2
```

These are overlapping residue-decoder counts, not full factoring or embedding
counts. Existing non-unit recipes now bind to a fingerprint of the actual
parent polynomial, offsets and weights. Unrelated catalog changes therefore
do not invalidate them, while changing a parent coefficient or offset fails
closed. The old whole-file hashes remain provenance records.

The new2048 Q2 zero chart was also tested as a parent of4096. An exact search
found no representation of its next carry as an affine old-coordinate phase
plus two parallel or cascaded AND2/majority3 outputs. This rejects that fixed
append-only architecture, not other charts, multi-output state replacements,
or a general compact recurrence. Short source-neighborhood coefficient runs
at43,53,59 and61 produced no verified improvement and do not establish
infeasibility outside those neighborhoods. The uniform linear unit-leaf
construction and new prime frontier remain open.
