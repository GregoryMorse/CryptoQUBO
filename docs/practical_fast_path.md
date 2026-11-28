# Toward a practical SAT-first QUBO compiler

## Scope of the target

There are two different targets:

1. construct a verified ideal QUBO quickly;
2. prove that its auxiliary width is globally minimum.

The first can often be fast in a satisfiable, deliberately overprovisioned
regime.  The second contains NP-hard coloring and an unbounded signed-circuit
closure, so it cannot honestly carry a worst-case minutes guarantee for every
Boolean truth table.  The implementation should expose these as separate APIs
and descend in width only after obtaining an upper bound.

## What the octahedral layer does and does not do

The 48 switched/complemented forms enumerate every four-versus-four
degree-two Boolean moment trade.  They are an exceptionally effective first
SAT layer and every UNSAT result is a sound auxiliary lower bound.

They do not form a finite complete hierarchy.  Six-row and 17--24-row positive
circuits survive, and sign-compatible circuit support grows even when global
symmetry is present.  Algebraic equality moves may be composed from small
trades, but a composition can introduce rows with the wrong sign.  Face
exposure needs the positive/oriented circuit system, not merely the equality
lattice.

The scalable use of octahedra is therefore as a front-end filter, followed by
lazy exact rank and signed-circuit cores.  It is not to enumerate an imagined
larger finite group.

## Gaussian facet experiment

`compiler.gaussian_qubo` tests a coefficient-free constructive ansatz.  SAT
selects lifted zero rows, and exact rational elimination either recovers the
unique quadratic normal or learns a rank/sign basis clause.

The experiment falsified Gaussian elimination as a complete stand-alone
encoder:

- only 18 of 256 ternary predicates are recovered by the full-facet ansatz;
- allowing one auxiliary still recovers the same 18;
- the complete six-bit one-sided prefix census has only two cases where the
  first minimum-width trade coloring directly yields a valid unique Gaussian
  normal;
- for `0..62`, 1,565 trade/rank/sign candidates and roughly 1,900 batched basis
  clauses did not recover the known two-auxiliary QUBO in 55 seconds.

The reason is geometric.  Most QUBOs expose an intersection of several facets,
so the selected witnesses have a normal cone of dimension greater than one.
The known three-auxiliary `1..62` atom construction has selected-witness
nullity seven and complete-zero-face rank 43 in a 46-dimensional moment space.
The solver-free 2-by-3 multiplier is much farther from the facet regime: its 32
zero rows have rank 29 in a 92-dimensional space, hence nullity 63.

Gaussian elimination remains valuable in two roles:

- reject full-rank auxiliary candidates before any coefficient oracle;
- recover coefficients immediately when a candidate has nullity one, or drive
  a fixed-dimensional exact cone solver when nullity is small.

## The constructive dual: atoms and potentials

The useful dual of moment circuits is a bank of certified nonnegative
quadratic atoms.  SAT selects auxiliary labels and a set of atoms; their sum is
already the QUBO.  There is no deferred coefficient LP.

Current measurements:

- all 256 ternary predicates are constructed at their zero/one-auxiliary
  width in 7.25 seconds total;
- representative six-bit ranges construct in 0.8--7.6 seconds and require only
  two to four SAT models;
- the 2-by-3 multiplier reaches the SAT/coverage loop at widths two and three,
  but the local atom catalogue does not find the known width-three construction
  within 90 seconds.

The six-bit timings show that catalogue expansion and compatibility encoding,
not CDCL, dominate easy instances.  At 24 lifted variables the current local
arity-four catalogue contains 628,592 atoms, and eagerly materializing a
`2**24`-row positive mask per atom is impossible.  The next engine must:

1. store each local atom as `(support, local coefficients, local positive mask)`;
2. instantiate atom/witness compatibility clauses lazily;
3. keep only one global uncovered-row bitset for the currently selected atoms;
4. index or generate atoms positive on a separated false row on demand;
5. cache every newly discovered global atom across predicates and widths.

Sums of individually nonnegative atoms are still not universal.  The direct
2-by-k construction uses telescoping carry potentials: local tiles may be
negative, while boundary potentials cancel in the sum.  The atom bank must
therefore grow into a certificate bank with two types:

- nonnegative facets/hypermetrics for dense global relations such as ranges;
- potential-balanced transition tiles for sparse functional relations such as
  multiplication and finite-field maps.

## Practical portfolio architecture

The proposed compiler has a fast constructive path and a separate proof path.

### Construction

1. Apply solver-free formulas (symmetric functions, sparse prefixes, known
   arithmetic tiles).
2. Build a compact direct upper bound from a reduced BDD or arithmetic
   transducer.  A path-flow BDD penalty is a small-coefficient QUBO for every
   Boolean relation, although an unstructured truth table may have an
   exponential BDD.
3. Run lazy atom/potential SAT at a generous auxiliary width, seeded by the
   direct construction's states.
4. Validate the resulting QUBO exactly by exhaustive bitsets when the lifted
   cube is small, and by a SAT/PB minimum-energy separation oracle otherwise.

### Compression and minimum proofs

1. Descend from the verified upper bound instead of searching widths upward.
2. Compile octahedral syndrome constraints immediately.
3. Reject full-rank witness sets by exact Gaussian basis clauses.
4. Use low-nullity exact cone solving or relation-directed atoms before a full
   coefficient LP.
5. Learn exact signed-circuit/Farkas clauses only for the residual candidates.
6. Call a width globally impossible only after a sound SAT UNSAT proof; atom
   catalogue UNSAT and rank-ansatz UNSAT remain explicitly relative results.

This architecture cannot promise the globally minimum encoding of every
16-input truth table within minutes.  It can plausibly promise a verified
construction within minutes for structured 12--16-variable relations and then
spend additional time only on compression/proof.  That is the correct
benchmark for ranges, 2-by-3 multiplication, GF(2^4),
`modinv_gf2_8` (formerly `func256`), and 3-by-3 multiplication.

## Implemented compact engine

`compiler.lazy_atom_qubo` implements the first construction stage.  It stores
local atoms without global coefficient vectors or global truth masks, switches
between eager and lazy witness compatibility according to a work estimate,
separates uncovered false rows lazily, and imports an existing telescoping QUBO
as one certified global potential atom.  Importantly, supplying a potential
atom does not require supplying its auxiliary Boolean functions: SAT recovers
them from the zero pattern.

The complete arity-four local banks now have the following measured sizes:

| lifted variables | unique atoms | build time | peak RSS |
|---:|---:|---:|---:|
| 13 | 12,922 | 8.9 s | 23 MB |
| 20 | 82,880 | 13.8 s | 54 MB |
| 24 | 179,264 | 35.6 s | 104 MB |

The 24-variable measurement is the first evidence that a 16-input plus
eight-auxiliary SAT master can be represented practically.  It is not yet a
claim that every such master solves quickly.

An end-to-end 16-semantic-variable test gives a stronger calibration.  The
dense predicate `not (x0 and x1)` has 49,152 true rows.  Starting from the full
31,872-atom local bank, the lazy engine constructs and exhaustively verifies
its exact one-term QUBO in 15.2 seconds.  It needs 33 SAT models, 32 deduplicated
compatibility clauses, and no false-row coverage clause.  Thus large truth
tables no longer force a large initial CNF when their useful atom is local.

For 2-by-3 multiplication the generic local bank remains unknown after the
bounded run, confirming that representation was not the only limitation.  The
known telescoping carry construction, imported as one potential atom but with
its auxiliary functions withheld, is recovered and exhaustively verified in
0.51 seconds and one SAT model.  This makes automatic potential discovery and
a persistent potential bank the next expressiveness target.

## Automatic transition-potential discovery

`compiler.potential_qubo` now implements that target for ordered functional
relations.  A caller supplies only a truth table and a block layout identifying
fixed parameter coordinates, repeated input/output symbol coordinates, and
the terminal state coordinates.  The implementation does not receive an
arithmetic carry formula, auxiliary truth functions, or a known QUBO.

Internal states are inferred from zero-input continuations of relation
prefixes.  The learned stationary automaton is exhaustively checked against
the original truth table before coefficient synthesis.  A small continuous LP
then searches for one quadratic transition tile and parameter-dependent state
potentials.  Reduced transition costs are constrained nonnegative; bad
zero-cost accepting paths become linear path cuts.  The final floating solution
is rationally reconstructed, scaled to integers, and checked over every local
transition plus the complete bad-path product automaton.  Gurobi is therefore
not part of the trusted certificate, and no integer variables are used.

The first acceptance experiment learned a new 2-by-k multiplication tile from
the 2-by-3 truth table:

- 14 stationary legal transitions inferred from the relation;
- carry-state populations 1, 2, 3, 3 across the four boundaries;
- 19 continuous-LP solves and 18 exact bad-path cuts;
- 0.23 seconds for discovery;
- simple parameter-specific potentials containing only zero and one;
- exactly three automatically inferred internal carry coordinates;
- exhaustive verification over all 8,192 lifted 2-by-3 assignments.

The tile is not the previously checked-in tile.  Transferring it unchanged to
the independently learned 2-by-4 transition system produces the expected five
auxiliaries and passes exhaustive verification of all 131,072 lifted rows.
The same learned transition and accepting-state tables were independently
recovered at widths 3, 4, 5, and 6.  Their 14 edges are exactly the finite
identity

``A*b_j + c_j = y_j + 2*c_(j+1)``

on the parameter-specific reachable carry states.  Multiplying these
identities by ``2**j`` and summing telescopes to ``A*B=Y`` when the terminal
state is aliased to the two high output bits.  Together with the exact
arbitrary-path potential certificate, this proves that the automatically
discovered tile generates the 2-by-k family for every ``k >= 3`` using
``2*k-3`` auxiliaries.  Width two is already covered by the direct local-atom
construction.

This removes the coefficient-search bottleneck for relations admitting a
small stationary transducer.  The next generalization is automatic phase/state
refinement when a raw block layout is not stationary, followed by a reduced-BDD
fallback for arbitrary Boolean relations.  Those routes may use more states,
but they feed the same potential synthesizer and exact verifier.

## Phase and sparse-patch refinement

`compiler.layered_potential_qubo` now performs the first generalization.  It
learns separate reachable state sets at every block boundary, assigns each
boundary its minimum binary width, synthesizes phase-specific tiles, and can
split a chosen boundary by a Boolean function of the prefix history.  A split
partition is extracted from the relation and layout; no arithmetic state
formula is required.

When a local telescoping certificate is still too restrictive,
`compiler.refinement_cegar_qubo` searches a Boolean witness column directly.
SAT owns only its truth values.  A persistent continuous exposure model either
finds global quadratic coefficients or returns a Farkas ray.  The active
support is reduced to an LP IIS when possible, reconstructed by rational
Gaussian elimination, and learned as a partial clause over the implicated
truth values.  Sparse refinement adds a cardinality bound on Hamming distance
from a seed atom; it does not enumerate patch positions.

This path now reconstructs a complete 3-by-3 multiplication QUBO:

- semantic variables: 12;
- auxiliaries: 6;
- scaffold: `p00,p01,p02,p10,p20`;
- seed atom: `p12`;
- automatically discovered changes: the `2*3=6` and `2*7=14` rows;
- seven exact Farkas conflicts and eight SAT models;
- 59.4 seconds end to end in the recorded run;
- 172 integral coefficients, maximum absolute value 3,370;
- exhaustive exact verification of all `2**18 = 262,144` lifted rows.

This automatically found witness is different from the recovered historical
certificate, which changes the `3*6` and `6*3` rows.  The latter admits a
smaller verified coefficient vector with maximum absolute value 445 and is
exposed as the solver-free `three_by_three_sparse_patch_qubo()` construction.
The automatic run is therefore evidence for the search architecture, while
the checked-in smaller certificate is the practical generator.

This historical run established `q(3) <= 6`. Alternating latent-label search
first improved this to five auxiliaries, then compressed a learned codebook
to four. The selected exact four-auxiliary certificate has maximum coefficient
280 and passes all `2**16` lifted rows. It is exposed as
`three_by_three_four_aux_qubo()`. The exact lower bound remains `q(3) >= 3`,
so only the three-auxiliary case is still open. For 4-by-4 and arbitrary
relations such as `func256`, sparse-patch refinement is now a concrete
candidate generator, but a useful scaffold or seed atom is still required;
the current result is not a universal 12--16-input solver.

## Current 4-by-4 frontier

The exact solver-free schoolbook construction uses 15 auxiliaries: all 16
partial products except the least-significant one, which is identified with
the least-significant output bit.  Thus the current constructive bound is
`q(4) <= 15`.

Automatic phase/state inference gives boundary populations `(1,8,12,14,15)`
and an 11-bit nonstationary scaffold.  Exact feasibility checks ruled out that
raw scaffold, every tested single partial-product split at width 12, six
structured two-split variants at width 13, and all four three-of-four low
partial-product variants at width 14.  These are restrictions of the witness
ansatz, not global lower bounds on 4-by-4 multiplication.

The scalable fixed-witness oracle makes a different width-14 experiment
practical.  It starts from 14 raw partial-product functions, solves a
continuous coefficient master on a small row set, and asks two persistent
binary-QUBO models for a negative lifted row or an invalid zero row.  Violating
rows and their Hamming-one neighborhoods are added lazily.  One natural
scaffold, omitting `p11`, is exactly infeasible on 12,526 generated rows; its
IIS touches 191 of the 256 multiplication witnesses.  Several sparse patches
were also excluded by that inherited core.  This does not prove `q(4) >= 15`,
but it provides a resumable exact search path over a lifted cube of size
`2**30` without materializing it.

Every reported construction must pass
`verify_fixed_multiplication_qubo_exhaustive()`.  The verifier evaluates the
entire lifted cube using integer arithmetic and a meet-in-the-middle split of
the auxiliary coordinates, so numerical MIP tolerances cannot create a false
positive.

A second experiment synthesized exact arithmetic-column macro tiles.  Single
columns require respectively `1,2,3,2,1,0` stored partial products in addition
to their shared binary carries.  Two-column fusion saves carry coordinates but
still bottoms out at the 15-auxiliary bound.  The strongest split fuses columns
1--3 and 4--6: the exit tile needs five product witnesses and the entry exposes
with eight, giving 15 auxiliaries after its two-bit carry interface.  Reaching
14 would require a seven-product entry tile.  All 36 raw seven-of-nine product
faces are exactly infeasible.  SAT/Farkas refinement also proves that every
patch of Hamming distance at most two is impossible for representative low,
middle, and high seed products.  A distance-four search remains open after 140
exact theory conflicts.  The summary and resumable conflict data are stored in
`research_results/atom_qubo/`.
