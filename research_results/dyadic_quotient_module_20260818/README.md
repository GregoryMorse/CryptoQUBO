# Exact quotient-module architecture, 2026-08-18

This campaign replaced Boolean-column beam scores with an exact reusable
quotient of the surviving affine decoder over `Z/(2**r)`.

## Correctness repair

`solve_modular_affine_weights` formerly selected one arbitrary GF(2)
representative at each lift.  That is incomplete: another nullspace
representative can be the only point that lifts.  It now calls the exact
power-of-two Howell/Smith solver.  The regression counterexample is the
mod-8 matrix with packed columns `(9, 3, 3, 10)`.

`compile_full_rank_power_two_quotient` now compiles a full-mod-2-rank fixed
matrix once.  Its additive syndrome is zero exactly on the matrix column
module, and the minimum 2-adic valuation of the syndrome is the exact number
of represented low bits.

## Controls

- `r8_singleton_hensel_control.json`: deleting both nonlinear r=8 states is
  recovered by the exact singleton Hensel tree in three quotient nodes.
- `r8_application_hensel_control.json`: the complete-application search
  recovers the same verified decoder in 2.41 seconds.
- All emitted SAT controls were independently refit and exhaustively checked.

## r=10 cut-9 closure at three replacement states

The audited source has six nonlinear states.  Removal index 9 deletes four;
a successful three-state replacement would give a 23-variable affine dyadic
leaf.

Direct relation-cell application census:

- 233,328 deduplicated applications;
- 17,249 distinct exposed truth columns;
- 1,878 quotient parity classes (including zero).

Resolved families, all with best lift 9/10 and zero complete decoders:

1. One state per valuation (`[1,1,1]`): 905 exact paths on cut 9.
2. Same-valuation partitions (`[1,2]` and `[2,1]`): 61,536 exact quotient
   nodes across 32 shards, all exhausted.
3. All three states at one valuation (`[3]`): 1,481,464 full modular triples.
   The first 32 shards timed out after 1,314,814 disjoint tests; the resumed
   tail starts at the earliest outstanding ordinal 1,239,994 and reaches the
   common terminal ordinal 1,481,464 in every shard.  The union is complete.
4. Every mod-2-rank-deficient triple whose parity span contains the target:
   1,908 signature classes and 808,628 actual triples, checked by the general
   Howell solver.  All 32 shards exhausted.

The rank-three partition searches are complete because a rank-three triple
has a unique coefficient vector modulo two.  The separate dependent-triple
census covers the nontrivial parity kernels that can expose divided 2-adic
differences.  Together they exclude every three-column affine decoder drawn
from the complete direct-output alphabet for cut 9.  This is a scoped
technology-alphabet result, not a lower bound for arbitrary Boolean states.

## Nested two-level DAG

`r10_i9_nested_shards/` permits a direct first relation cell and a second cell
whose inputs may include the first cell's states.  Exact results:

- 458 obstruction-compatible roots;
- 1,917,196 generated nested successors;
- 7,368 obstruction-compatible full modular tests;
- 32/32 shards exhausted;
- zero complete decoders; best lift 9/10.

This excludes the high-valuation two-cell nested architecture.  It does not
exclude a decoder-neutral first cell that creates a nonlinear coordinate used
by a later cell, nor three or more nested cells.

## Files

- Core quotient: `sat_qubo/modular_qubo.py`
- Flat quotient join: `scripts/search_dyadic_quotient_module_cells.py`
- Singleton Hensel tree: `scripts/search_dyadic_singleton_hensel_paths.py`
- Complete direct applications: `scripts/search_dyadic_application_hensel_paths.py`
- Decoupled column paths: `scripts/search_dyadic_column_hensel_paths.py`
- Same-valuation triples: `scripts/search_dyadic_column_triple_hensel.py`
- Rank-deficient triples: `scripts/search_dyadic_column_dependent_triples.py`
- Nested DAG: `scripts/search_dyadic_nested_application_hensel.py`

The next evidence-backed architecture is a decoder-neutral root followed by a
quotient-active nested cell.  Such a root is invisible to the current first
obstruction but may create the nonlinear input needed by the second cell.

## Decoder-neutral and three-level follow-up

The decoder-neutral root experiment is now complete.  Of 233,328 direct cell
applications, exactly 118 roots have zero signature at the current quotient
obstruction.  With three exposed replacement states, all 32 shards exhausted:

- 5,058,744 genuinely nested successors generated;
- 818 obstruction-compatible exact module tests;
- zero decoders; best lift 8/10.

Allowing four exposed replacement states also exhausted all 32 shards:

- 31,826,638 nested successors generated;
- 10,288 obstruction-compatible exact module tests;
- zero decoders; best lift 8/10.

The final tested architecture has three cell levels: a decoder-neutral root,
a second cell that consumes the root and advances the quotient, and a third
cell that consumes a newly exposed second-stage state.  At a three-state
budget every useful second-stage state already occupies the entire width, so
no third output can be added.  At four states there are exactly 814 eligible
second-stage states: 56 under the 110 ordinary roots and 379 under each of the
two exceptional one-output roots.

The exceptional roots were partitioned exactly rather than timed out:

- 30 ordinary root shards;
- 28 completed residue classes modulo 16 for the two heavy roots;
- 28 completed refinements of residue classes 11 and 13 modulo 128;
- 32 input-triple shards covering the final four heavy candidates.

Across this disjoint coverage, the runner generated 3,148,613 third-stage
successors and performed 906,610 exact module evaluations (the evaluation
count is not claimed unique across independently generated DAGs).  Every
shard exhausted, no decoder closed, and the best lift was 9/10.  Thus depth
does help—the ninth bit is recovered for the first time in this architecture
round—but the complete neutral-root three-level technology family does not
produce the desired 24-variable leaf.

Follow-up artifacts are in:

- `r10_i9_neutral_nested_shards/`
- `r10_i9_neutral_nested_max4_shards/`
- `r10_i9_three_level_neutral_max4_pruned_shards/`
- `r10_i9_three_level_neutral_heavy_shards/`
- `r10_i9_three_level_neutral_heavy_tail/`
- `r10_i9_three_level_neutral_final_tail/`

The next search should not add a fourth cell blindly.  The surviving 9/10
cases give a much smaller target: extract their final quotient obstruction and
resynthesize a cell specifically against that signature, or enlarge the
technology alphabet with a multi-output relation not expressible as a cascade
of the current three-input cells.

## Extracted tenth-bit residual and signature-specific cell

The four captured 9/10 candidates have rank-deficient enlarged decoder
matrices, so the residual was derived from an exact particular solution modulo
512 rather than by assuming a full-rank quotient chart.  Exposing the Boolean
correction column closes the same decoder modulo 1024 exactly.  Affine decoder
gauge freedom reduces the correction to six inputs.  Its smallest ANF in the
complete gauge orbit has nine terms:

```
x0*x1*x2 ^ x0*x1*x3 ^ x0*x2*x3 ^ x1*x2*x3 ^
x0*x3 ^ x0*x4 ^ x2*x4 ^ x0*x5 ^ x1*x5
```

There are 8,192 gauge solutions but only 2,048 distinct six-input functions;
all have algebraic degree three and none has a scalar quadratic graph.  The
fixed-gauge one-companion joint MILPs are exactly infeasible.  Fixed-gauge and
all-gauge two-companion MILPs, and the all-gauge one-companion MILP, reached
their 900-second bounds without a feasibility decision.  The exact
transversal Benders lanes likewise returned bounded unknowns after 5,855
one-companion and 2,544 two-companion charts, not UNSAT conclusions.
The legacy arbitrary-substitution ideal-QUBO formulation was then run directly
on the sparsest nine-term gauge with two and three exposed companions.  Both
used 24 threads and reached 900 seconds without an incumbent; both results are
unknown, not infeasibility proofs (`r10_i9_residual_allsubs/`).

The sparse residual nevertheless has the exact three-AND factorization

```
u  = x0 XOR x2
v  = x0 XOR x1
g0 = v AND (x0 XOR x3)
g1 = u AND (x0 XOR x4 XOR g0)
g2 = v AND (x0 XOR x5)
e  = x0 XOR g1 XOR g2.
```

This identity was checked on all 64 input words.  It led to a
signature-specific multi-output alphabet of product and carry states.  Every
one of the 512 projections containing `e` was tested with an exact unbounded
rational quadratic-separator LP.  Exactly one nine-output projection is
feasible at the minimum observed width; all 466 projections with one through
eight outputs are infeasible:

```
(h01, h03, g0, h05, g2, h02, c4, e, cf)
```

where `h0j=x0*xj`, `c4=floor((x0+x4+g0)/2)`, and
`cf=floor((x0+g1+g2)/2)`.  The first recovered separator had max absolute
coefficient 29.  Direct L-infinity polishing gives an integer separator with
max absolute coefficient 12 and 83 nonzero terms.  Its continuous relaxation
also has optimum 12, proving max-Q 12 is integer-optimal for this fixed cell
and normalization.  This is an
exact new multi-output technology cell and a restricted minimality result in
the stated ten-signal factorization alphabet; it is not a global auxiliary
lower bound.  Adding it to the 24-variable 9/10 leaf yields a verified
33-variable route to the tenth bit (the required residual plus eight other
new state variables).  The arbitrary-companion lanes remain the route to a
smaller cell.

Artifacts and tools:

- `r10_i9_residual_capture/root_17_second_0_residual.json`
- `r10_i9_residual_signature_cell.json`
- `scripts/extract_dyadic_residual_cell_targets.py`
- `scripts/synthesize_dyadic_residual_signature_cell.py`
- `scripts/synthesize_residual_cell_allsubs.py`

## Restricted residual-cell exhaustions beyond the 33-variable fallback

The structural seeded arbitrary-substitution model was first tested with the
fourteen named states in the factorization above.  All 14 choices of one known
state plus one arbitrary companion are exact UNSAT.  All 91 pairs of known
states plus one arbitrary companion are also exact UNSAT.  This excludes
27- and 28-variable closures only in those stated structural seed families.

The scalar three-input technology alphabet was then closed completely.  Of
all 256 Boolean functions of three inputs, exactly 40 have a zero-auxiliary
quadratic graph.  Those 40 functions are exactly constants/literals, the
signed two-input AND family and its output complements, and signed
majority/minority.  Composing the complete alphabet with the fourteen named
states produced 338 distinct signed pair-family functions and 1,208 genuinely
new majority-family functions.  Each was tested together with one arbitrary
companion.  All 1,546 models are exact UNSAT.  This is a complete negative for
one scalar three-input zero-auxiliary cell composed with those states, not a
global auxiliary lower bound.

The wider two-output route uses the 1,570 inequivalent unbounded quadratic
two-output functions of three inputs.  Applying them to every triple of named
states and quotienting output swap/complement symmetries gives exactly 260,544
distinct output pairs.  The 23,502 candidates of GF(2) feature rank at most 35
were tested locally by exact rational separation.  On the server, all 235,247
remaining candidates that survive a sound GF(3) full-rank rejection were
tested in 32 exhaustive shards.  The other 1,795 candidates are rationally
full-rank because they are full-rank modulo 3.  There are zero feasible cells
in all 260,544 cases.  Consequently the 27-variable closure is impossible in
this complete composed three-input/two-output technology family.  This is a
restricted architecture theorem; it does not exclude arbitrary six-input
companion functions.

The first 128 low-rank two-output pairs were also tested with one additional
arbitrary companion (a 28-variable target).  Eighty-one are exact UNSAT and
47 reached the 60-second bound without a decision; none produced an incumbent.
Those timeouts remain unknown.  Rank-stratified and longer retry portfolios are
recorded separately when they finish.

All four captured 9/10 leaves were then extracted independently.  They remove
the same decoder indices, have the same four minimum six-signal supports, and
their complete 2,048-function affine gauge orbits are identical.  Thus the
other three successful leaves do not provide an easier tenth-bit residual;
the signature above is the common obstruction, not an artifact of choosing
`root_17/second_0`.

Additional artifacts and tools:

- `r10_i9_vector_complete_shards/`
- `r10_i9_vector_plus_free_portfolio_summary.json`
- `r10_i9_vector_cell_lowrank_manifest.json`
- `r10_i9_vector_cell_stratified8_manifest.json`
- `scripts/search_residual_vector_cell_closure.py`
- `scripts/run_residual_vector_companion_portfolio.py`

The 47 low-rank arbitrary-companion timeouts were retried at 180 seconds;
40 became exact UNSAT.  The final seven were retried at 600 seconds and all
became exact UNSAT.  Therefore all 128 members of that low-rank portfolio are
now exactly infeasible.  A separate 144-pair rank-stratified portfolio gave 35
exact UNSAT and 109 timeouts, with no incumbent; those 109 remain unknown.

Named companions did not resolve them.  Across the 144 rank-stratified pairs,
all 18,107 affine/symmetric companion tests and all 240,325 tests from the
complete composed scalar three-input zero-auxiliary technology closure are
exactly infeasible.

## Genuine four-input vector technology

A complete complement-canonical census of all 32,768 scalar four-input
functions found exactly 45 with an unbounded zero-auxiliary quadratic graph.
After composition with every four-state window of the residual DAG, their
1,480 distinct coordinates are all already present in the earlier scalar
three-input/analytic closure.  Raising scalar arity therefore adds no new
coordinate to this problem.

The corresponding genuinely multi-output experiment is different.  Among all
1,473,570 complement/swap-canonical four-input/two-output maps having at least
one independently scalar-exposable projection, exact enumeration found 6,035
quadratic vector cells.  Five thousand have a second projection that is not
independently scalar-exposable, so this is a genuinely larger technology
alphabet rather than a cascade restatement.  Composing the catalog with all
1,001 four-state windows yielded 3,356,215 shard-local unique output pairs.
The residual closure search found no hit in 10,565 candidates of GF(2)
feature rank at most 32, no hit in 209,111 candidates of rank 33--35, and no
hit in 3,269,438 high-rank candidate evaluations.  Thus all 6,035 cells on all
1,001 four-state windows are covered, with 3,489,114 separator evaluations and
zero feasible certificates.  The complete restricted four-input/two-output
architecture therefore does not yield a 27-variable closure.  Duplicate
output pairs can occur in different shards/windows, so the evaluation count is
not claimed to be a global unique-pair count.

Four-input artifacts and tools:

- `scalar4_cell_shards/`
- `vector4x2_seeded_shards/`
- `vector4_residual_rank32_shards/`
- `vector4_residual_rank33_35_shards/`
- `vector4_residual_rank36_46_shards/`
- `scripts/enumerate_scalar4_unbounded_cells.py`
- `scripts/enumerate_vector4x2_seeded_cells.py`
- `scripts/search_residual_vector4_cell_closure.py`

The scalar-projection restriction was then removed in a joint logic-Benders
experiment on all 104 four-state windows that realize the complete 16-word
local cube.  Each master chose both output truth tables simultaneously; an
exact rational Farkas core was required before adding each local or global
cut.  Across 104 bounded 60-second runs, the models learned 240,300 certified
local cuts and 117 certified global cuts, but produced no feasible closure.
Seventy-one runs ended with no master incumbent at their remaining time limit,
26 reached the outer timeout, and seven stopped because a floating dual could
not be rationalized into an exact global core.  These are unknown outcomes,
not UNSAT results.  The experiment identifies repeated local-cell recognition
as the bottleneck: nearly all time was spent rediscovering the same local
infeasibility structure independently in every window.

`scripts/search_shared_vector4_residual_benders.py` implements the resulting
shared architecture: learn a local Farkas cut once, enumerate a genuinely
coupled local cell once, then test that cell against all 104 windows before
excluding only that complete map.

Eight independent five-minute shared runs learned 11,594 local Farkas cuts,
enumerated seven distinct fully coupled local cells, and tested every cell on
all 104 windows (728 global tests).  None closed the residual; all runs ended
at their time bounds, so this is a bounded search result rather than an
infeasibility proof.  The two productive seeds were rerun with durable cell
and cut serialization, recovering seven exact cells and 3,185 distinct
reusable local cuts.  The cells are promoted to:

- `sat_qubo/data/qubo_vector4x2_coupled_gadgets.json`
- `sat_qubo/data/qubo_vector4x2_coupled_gadgets.txt`

One recovered cell has max absolute coefficient 2, only eight nonzero
coefficients, and no auxiliary variables beyond its two exposed outputs.  The
catalog is an observed technology set, not a complete fully coupled 4x2
census.  Future shared seeds can import the serialized cut/cell records rather
than relearning those regions of coefficient geometry.

## Direct latent-codebook compression of the tenth-bit residual

The shared-cell search was accelerated by applying every exact local Farkas
cut under the safe `S4` input-permutation and output-swap orbit. Learning the
orbit lazily produced eight exact cells and 832 exact global tests in 180
seconds, versus one cell for either up-front imported-cut variant. The new
cells expand the observed coupled 4x2 gadget catalog from seven to fifteen.
They still do not close the residual, and eight subsequent 300-second seeds
found no additional cell, so the technology-cascade route remains a bounded
negative rather than an impossibility result.

The successful architecture instead treats the auxiliary coordinates as a
latent codebook for the exact seven-variable relation
`e == residual(x0,...,x5)`. Once a codebook is fixed, its QUBO exposure is a
convex linear problem. Alternating exact row separation with minimum-energy
fiber relabeling, followed by rational reconstruction and exhaustive lifted-
cube verification, gives the following strict sequence:

| latent bits | total r=10 variables | verified outcomes | best max-Q |
|---:|---:|---:|---:|
| 7 | 32 | 8 | 8 |
| 6 | 31 | 18 | 10 |
| 5 | 30 | 5 | 8 |
| 4 | 29 | 4 | 7 |
| 3 | 28 | 3 | 7 |

The premium three-bit chart was subsequently polished with the fixed-codebook
lexicographic objective (max-Q, then nnz). Gurobi proved max-Q 7 with 48
nonzero coefficients in 0.276 seconds and one search node. The complete
coefficient vector is the `aux=3` entry in the promoted catalog.

The important structural fact is not merely the five-variable saving. Four
bits did not close when seeded by projections of the original arithmetic
state alphabet. After a five-bit nonlinear codebook had been learned,
deleting one of its coordinates produced exact four-bit encodings in as
little as 0.195 seconds; projecting those learned codebooks again produced
three-bit encodings in 0.093 seconds. Coordinate learning therefore exposes
a nested chart that the named carry/product state alphabet concealed.

The learned three-bit map is genuinely nonlocal: its three coordinates are
balanced, have ANF degrees 4, 5, and 4, and add three new directions beyond
the affine span of all fourteen named product/carry states. All eight state
labels occur. It nevertheless has an exact global symmetry:
`label(~x) = label(x) XOR 7`. Individual input flips do not induce a
deterministic state transition (maximum branching is four or five), so this
particular chart is not yet a simple finite-state compiler recurrence.

Zero auxiliaries are exact UNSAT in 0.32 seconds and one auxiliary is exact
UNSAT after 434 SAT/theory iterations in 31.96 seconds. The two-auxiliary
decision is recorded separately when its bounded exact runs finish. Thus
three latent bits are the smallest verified positive at this point; they are
minimal if and only if the two-bit exact model closes UNSAT. Timeouts are not
lower bounds.

All promoted integer certificates, including their complete auxiliary truth
masks and QUBO coefficient vectors, are in:

- `sat_qubo/data/qubo_dyadic_r10_residual_codebooks.json`
- `sat_qubo/data/qubo_dyadic_r10_residual_codebooks.txt`
- `scripts/search_residual_latent_codebook.py`
- `scripts/promote_dyadic_residual_codebooks.py`

The catalog generator independently reconstructs every lifted codebook and
checks nonnegativity, the unit invalid-row gap, and a zero witness on every
satisfying row over the complete Boolean cube.

## Exact 23-variable affine decoder frontier

The latent-codebook result above improves the 33-variable residual fallback,
but it does **not** beat the existing complete r=10 leaf: the current global
best remains the verified 24-variable max-Q-2 affine-dyadic certificate in
`sat_qubo/data/qubo_mod_n_eq_k_affine_dyadic_maxQ2.json`.  The following
experiment targets the missing one-variable reduction directly.

Two top-bit majority states in the 24-variable construction have identical
decoder weight 512 modulo 1024.  Consequently their two contributions can be
replaced exactly by one XOR state, since

```
512 (a + b) == 512 (a XOR b)  (mod 1024).
```

This produces an exhaustively verified 23-variable affine decoder with offset
1 and weights

```
(682, 204, 568, 240, 992, 960, 960, 896, 384, 768, 768, 256, 512, 512).
```

It is a decoder result, not yet a QUBO certificate.  For each of the 512 input
semantics the five state bits admit exactly two valid raw labels.  The inherited
XOR chart, the full fixed semantic chart, and every chart that chooses one label
uniformly for each of the sixteen label-pair types are LP-infeasible.  The last
family was closed exactly by a direct 16-binary MILP in 5.29 seconds and 15
nodes.

Two broader finite selector families are also closed exactly: all 1,024 affine
selectors and all 16,262 degree-at-most-two ANFs containing at most three
monomials.  Every fixed chart was continuous-LP infeasible; there were no
timeouts.  These results reject the simplest local rules without proving that
the 23-variable leaf is impossible.  The unrestricted two-label transversal
remains the correct open object.  A 600-second monolithic solve visited 10,964
nodes without an incumbent, while the first Farkas-Benders round learned 198
independently validated partial-transversal exclusions.  Cumulative Benders
and full degree-two/degree-three ANF masters continue from those cuts rather
than restarting.

The raw Farkas supports were not close to minimal.  Independent greedy row
deletion followed by a second Gurobi infeasibility check shrank all 387 cuts
from means near 45 rows to 4--13 rows.  After exact row/choice deduplication the
two waves contain 198 distinct compact clauses.  The second raw wave therefore
added much less new compact information than its raw count suggested.

The compact clauses expose a new group-theoretic structure.  All 58 distinct
four-row clauses lie on affine planes
`(a, a XOR u, a XOR v, a XOR u XOR v)`, and every forbidden choice pattern on
those planes has even parity.  Moreover, the decoder's two valid labels are
unchanged by flipping any of input bits 6, 7, or 8.  For unbounded-coefficient
feasibility an input complement preserves quadratic degree, so these three
exact relation automorphisms generate a sound eight-element orbit for every
cut.  The 198 compact clauses expand without collision to 1,584 valid master
clauses.  This affine-plane/second-derivative system is the first concise
description of the residual obstruction; it now drives the diversified
unrestricted and low-degree ANF masters.

That eight-element subgroup is not the full relation group.  Exhaustively
matching input translations to affine permutations of the five output bits
finds 64 exact automorphisms.  Their input translations are generated by the
three high-bit flips and the simultaneous complement of the lower six bits;
four affine endpoint actions exist for every such translation.  Closing the
198 compact clauses under this complete discovered group yields 11,696
distinct valid clauses.  The reproducible census is
`joint_scalar_replacement/relation_affine_group.json`, generated by
`scripts/analyze_dyadic_five_state_relation_group.py`.

A second evidence-driven round generated 512 SAT transversals satisfying the
11,696-clause closure and 64 MaxSAT projections lying only 46--63 fiber changes
from the inherited quadratic chart.  Fixed-chart separator LPs decided 485 of
the broad candidates and all 64 projected candidates infeasible, with no LP
timeouts; 27 broad tail candidates were not reached by the bounded batch.
Compacting the resulting 549 cores added 108 genuinely new clauses.  The final
bank currently has 306 unique compact cuts, including 86 four-row affine-plane
even-parity obstructions, and its 64-automorphism closure has 18,016 distinct
clauses.  The updated census is
`joint_scalar_replacement/relation_affine_group_enlarged.json`.

The complete projected-core master subsequently closed.  Starting from 260
compact, independently separator-validated cores (15,232 clauses after the
64-element relation-affine closure), nine additional separator calls supplied
512 new orbit clauses and made the 512-choice master infeasible.  An
independent CaDiCaL reconstruction confirms UNSAT with 15,744 distinct CNF
clauses (1,962 conflicts).  Therefore the particular 23-variable decoder in
this directory has no quadratic transversal; searching more representative
assignments for that decoder cannot succeed.  This does **not** rule out a
different 23-variable decoder or multi-output state replacement.  The durable
artifacts are `relation64_projected_feasibility/run_3.json` and
`five_state_master_unsat_audit.json`.

Relevant tools and artifacts:

- `scripts/analyze_dyadic_scalar_pair_merges.py`
- `scripts/search_fixed_dyadic_pair_merge_global_qubo.py`
- `scripts/search_dyadic_five_state_transversal.py`
- `scripts/search_dyadic_five_state_transversal_benders.py`
- `scripts/search_dyadic_five_state_structured_choices.py`
- `scripts/search_dyadic_five_state_anf_benders.py`
- `scripts/shrink_dyadic_five_state_transversal_cuts.py`
- `scripts/analyze_dyadic_five_state_relation_group.py`
- `research_results/dyadic_quotient_module_20260818/joint_scalar_replacement/`

## Contribution-quotient audit

The successful 24-variable r=10 leaf has six exposed majority states, but their
weighted decoder contributions take only 16 distinct values.  Three of the
nine input ports are also completely free in this contribution map.  The
resulting essential relation therefore has six input bits and four binary
contribution bits.  Replacing the four-bit code by four binary radix ports and
one unrestricted latent bit would give a 23-variable leaf.

That architecture is now closed exactly.  After removing the three free input
ports, the SAT/LP model has only 64 witness bits.  Conflict minimization proved
the witness CNF UNSAT after 565 SAT iterations and 13,700 LP checks in 510.87
seconds.  Independent one-shot joint MILPs agree: both integer coefficient
models and the continuous-coefficient model are infeasible in the box
`[-4096,4096]`.  Thus the obstruction is not the old 512-bit chart search; the
four-binary-plus-one-latent contribution code itself has no ideal quadratic
separator.

The arithmetic pair-merge census supplies a useful structural identity.  Of
all Boolean mergers of two of the six source states, exactly one both preserves
contribution labels and retains a linear five-weight decoder.  The two final
states have equal weight 512, so

```
512*a + 512*b == 512*(a XOR b)  (mod 1024).
```

This uniquely recovers the five-state decoder previously studied in the exact
23-variable affine-decoder frontier.  Its arithmetic compression is genuine,
but its quadratic transversal is exactly UNSAT, confirming that arithmetic
compressibility and quadratic exposability are separate requirements.

The broader five-weight radix family is finite.  Up to state-coordinate
permutation, exactly 4,220 weight multisets in `Z/16Z` have subset sums covering
all 16 contributions.  A 32-shard exhaustive grouped-integer census decided
all 4,220 at coefficient bound 4,096 and again at 524,288: every model was
infeasible, with zero timeout and zero SAT.  This is a complete negative for the
fast sufficient grouped-energy construction, not yet a proof against arbitrary
one-zero-per-fiber charts.  Affine state offsets do not create new unbounded
feasibility classes: because every complete codebook represents every residue,
an offset is a subset sum and can be removed by complementing the corresponding
state coordinates.  With 67 constant/linear/quadratic coefficients in the
11-variable reduced relation, the larger 524,288 box exceeds the conservative
`67*4096` accumulation bound and therefore safely covers every complemented
form of a practical 4,096-bounded offset variant.

The exact unrestricted successor is
`scripts/search_dyadic_contribution_joint_codebook.py`.  It chooses the five
weights, the shared residue label of every five-bit state word, exactly one zero
representative for every input semantic, and all QUBO coefficients in one
model.  Unlike the grouped census, a resolved SAT or UNSAT from this model is a
decision for the complete five-state linear-radix architecture within its
coefficient box.

Relevant new tools and artifacts:

- `scripts/search_dyadic_contribution_stripped.py`
- `scripts/search_dyadic_contribution_joint_milp.py`
- `scripts/search_dyadic_contribution_redundant_code.py`
- `scripts/scan_dyadic_contribution_grouped_codes.py`
- `scripts/search_dyadic_contribution_joint_codebook.py`
- `contribution_stripped/minimized.json`
- `contribution_joint_milp/`
- `contribution_redundant_merges/`
- `contribution_grouped_code_census/`
- `contribution_grouped_code_census_q524288/`

## Multi-output obstruction audit at r=10

The first direct enlargement of the technology alphabet replaces three of the
six exposed contribution-state coordinates by two Boolean outputs.  The exact
scanner `scripts/search_dyadic_contribution_vector_quotients.py` first tests
the residual affine radix identity over `Z/16Z`, then tests a surviving chart's
complete quadratic graph.  All 32,560 distinct charts from the 1,628 max-Q-2
3-to-2 cells fail already at the affine-decoder stage.  The unrestricted
zero-auxiliary 3-to-2 catalog gives 249,600 charts and also has zero affine
survivors.

The coefficient-free restriction was then removed completely: all 65,536
Boolean 3-to-2 maps were tested at each of the 20 triples, for 1,310,720 exact
charts.  There are 96 affine-decoder survivors.  Every survivor has exactly
two valid five-state words per input semantic, but all 96 exact grouped-integer
QUBO models are infeasible at coefficient bound 4,096 (zero timeout; one root
node each).  Thus arithmetic quotientability is again strictly weaker than
quadratic exposability.

The next architecture jointly synthesizes a deterministic local relation cell
and its affine radix decoder.  Every dependency-closed four-state removal and
every four-coordinate survivor window was tested with three cell outputs:
all 4,950 `4 -> 3` masters are exact arithmetic-UNSAT.  For `5 -> 4`, 1,511 of
1,512 cut/window masters are exact arithmetic-UNSAT.  The unique unresolved
short-run window removes source states `(6,8,10,11,14)` and uses survivor
coordinates `(0,1,2,3,4)`.  It is genuinely affine-feasible: a focused Benders
run generated and rejected seven distinct charts using independently exact
rational Farkas cores of sizes 26--31.  A direct joint QUBO model searched
152,897 nodes for 600 seconds without an incumbent.  Both focused runs remain
unknown; neither is an infeasibility result for that last window.

The Farkas implementation was hardened during this audit.  When independent
decimal rationalization misses an equality at `1e-15`, the sparse HiGHS basic
support is now solved directly over `Q` with SymPy and reverified exactly.
This removed the prior certificate crash and allows only certified compact
cuts to support an exact master closure.  Exact pattern deletion then shrinks
the first seven raw cores from sizes 26--31 to `11,4,9,4,7,8,4`.  A fresh
600-second run learned nine fully certified shrunk cuts (final sizes
`11,4,9,5,6,4,4,4,4`) but remained unknown; the next arithmetic-master call
consumed the remaining budget.  This is a real search acceleration and a
localized open window, not yet a 23-variable certificate.

Durable artifacts and entry points:

- `contribution_vector_quotients/q2.json`
- `contribution_vector_quotients/unbounded.json`
- `contribution_vector_quotients/all_maps/`
- `contribution_vector_quotients/grouped/`
- `joint_5x4_focus/direct_q64.json`
- `joint_5x4_focus/benders_exact.json`
- `joint_5x4_focus/benders_shrunk.json`
- `scripts/search_dyadic_contribution_vector_quotients.py`
- `scripts/search_dyadic_vector_quotient_grouped.py`
- `scripts/search_dyadic_vector_cell_logic_benders.py`
- `scripts/search_joint_dyadic_vector_cell.py`
