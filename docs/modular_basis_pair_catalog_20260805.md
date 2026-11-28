# Exhaustive compact basis-pair catalog campaign

## Objective

The campaign records every zero-auxiliary QUBO basis pair in a precisely
defined compact family, rather than stopping after the first feasible radix.
The resulting data is intended for structural analysis: target symmetries,
radix-weight motifs, coefficient distributions, and product-versus-square
comparisons.

## Relation to the legacy ideal-QUBO solvers

`iqp_ideal_qubo_encoding_allsubs` and
`ilp_ideal_qubo_encoding_allsubs` express the general substitution-search
problem.  The catalog scanner uses their specialized zero-auxiliary analogue.
It avoids enumerating irrelevant substitution functions while retaining the
same existential condition: each valid residue pair must have at least one
zero-energy representative.

The solver sequence is:

1. continuous coefficient relaxation with representative selectors projected
   out exactly using row-specific energy upper bounds;
2. exact integer-selector solve for every relaxation survivor;
3. exhaustive truth-table verification;
4. global coefficient polish with representative selectors still free.

For a semantic fiber `G`, the projected relaxation uses
`sum(E(x)/U(x) for x in G) <= |G|-1`, where `U(x)` is a valid row-energy
upper bound.  This is the exact projection of continuous representative
selectors and is necessary for every feasible encoding.  The superficially
attractive unscaled inequality `sum(E(x)) <= |G|-1` was tested and rejected:
it incorrectly declares the verified max-23 `p=37` leaf infeasible.

An infeasible projected relaxation is a sound infeasibility certificate
*within the declared coefficient box*.  A relaxation timeout is not a result.
At the large width-six layer, a complete relaxation-only census is run first;
only its survivors should pay for exact integer selectors.  Every terminal
outcome is recorded by pair index so undecided pairs can be selectively
retried.

The polish order matches the catalog policy after variable count is fixed by
the basis pair:

1. minimum maximum absolute coefficient;
2. minimum number of nonzero coefficients;
3. minimum L1 norm.

This is stricter than the legacy `ilp_ideal_qubo_encoding` L1-style trim.  It
is not tied to the first discovered witness codebook: the representative in
each semantic fiber can change while the coefficient objectives are solved.

## Exhausted families

`complete-all` means every sorted, gap-free, non-wrapping subset-sum basis of
the selected width emitted by `find_valid_bases(..., nowrap=True)`.  For the
minimal widths, the largest counts are:

| prime | width | bases | unordered product pairs |
|---:|---:|---:|---:|
| 31 | 5 | 2 | 3 |
| 37 | 6 | 854 | 365,085 |
| 41 | 6 | 554 | 153,735 |

`boundary` is the complete subfamily whose total is `p-1` or `p`.  It has
157 bases at 37 and 123 bases at 41.  This gives 12,403 and 7,626 unordered
pairs respectively.

This scope distinction is essential.  Enumerating every modular-covering
basis (including wrapped non-complete bases) would yield 295,360 bases and
about 43.6 billion unordered pairs at `p=41` alone.  The campaign does not
mislabel the compact family as that intractable superset.

The base and queued campaigns cover:

- `complete-all`, target 1, at minimum width for primes through 31;
- `complete-all`, target 1, at minimum width for primes 37 and 41;
- solver-free target 0 generation for every retained prime radix pair;
- exact unit-scaled transfer from target 1 to every nonzero prime target on
  demand, without materializing redundant rows;
- explicit wider-radix layers (minimum by minimum-plus-one and
  minimum-plus-one by itself), with family and width recorded per row;
- square relations for every modulus from 2 through 32 except 29, including
  both same-width `complete-all` pairs and every smaller genuinely modular
  output basis covering the quadratic residues.

Minimum width is only a control layer.  It has no feasible pair at `p=29` or
`p=31`, although wider leaves are known, so it must not be reported as the
whole basis experiment.  The focused added-width family uses bases whose
weights sum exactly to `p`; all currently observed wider 6/7-bit catalog
radices have that property.  It is an evidence-backed finite layer, not a
claim to exhaust the billion-pair unrestricted `+1` family.

For square relations, the output need only cover the quadratic residues.
Input and output widths are therefore independent, and the output enumeration
uses every nonzero-weight modular-cover basis at the stated width.

More precisely, a radix coordinate need only cover the projection of the
valid relation onto that coordinate.  Hence a square-output radix has the
information lower bound

```text
ceil(log2 |{x^2 mod n : 0 <= x < n}|),
```

subject to the stronger requirement that one additive subset-sum basis
actually covers that image.  This is not available to a nonzero fixed-product
prime operand: its projection contains all `p-1` nonzero residues, and the
unavoidable all-zero raw word also occupies residue zero, giving the usual
`ceil(log2 p)` lower bound in the zero-offset radix model.

The compact-output correction strictly improved the active square leaves at
`n=3,4,5,6,8,9,10,12,15,17`.  In particular, the fully polished `n=15`
certificate is

```text
X=(1,1,3,4,5), Y=(9,10,12), variables=8, auxiliaries=0, max|Q|=3.
```

Here `Y` covers the six-element image `{0,1,4,6,9,10}` using only three
bits.  All 12 `4+3` pairs are infeasible within the normalized max-`|Q|=64`
box, while expanding the input to five bits closes with eight total variables,
one fewer than the former `4+4+1` leaf, and removes its opaque auxiliary.
This establishes the square search order:
minimize total input-plus-output-plus-auxiliary variables, then auxiliary
count, then `(max|Q|, nnz, L1)`.

## Unrestricted-first expanded-radix discovery

An August 2026 audit restored the legacy finite-difference/slack one-shot
ideal-QUBO formulation as the primary expanded-radix feasibility backend.
Maximum coefficient is no longer constrained during discovery.  A continuous
relaxation runs first and may prune only on proved infeasibility; timeout falls
through to unrestricted integer feasibility.  A verified codebook is then
polished first with its representatives fixed and finally with all semantic
representatives free, using the catalog order `(max|Q|, nnz, L1)`.

At `p=23`, 254 sampled `6+5` pairs produced 34 unrestricted zero-auxiliary
certificates.  Every LP relaxation was feasible, showing that the LP layer is
sound but not discriminating for this particular expanded family.  Global
polishing produced the verified Pareto point

```text
L=(1,2,3,7,3,7), R=(1,3,6,12,1), variables=11,
max|Q|=3, nnz=50, L1=96.
```

The maximum 3 is proved optimal for that radix; support 50 is the best
incumbent rather than a proof of minimum support.  This point does not replace
the 10-variable/max-|Q| 4 production entry under variable-count-first policy,
but it belongs on the width/coefficient Pareto frontier.  No sampled expanded
radix reached max-|Q| 2, so bounded-2 feasibility remains open and must not be
inferred from unrestricted feasibility.

The first identical-budget scale probe found two unrestricted certificates at
each of `p=29` and `p=31`.  The LP stage proved 1/13 and 7/13 sampled radices
infeasible respectively, while integer mode proved another 6/13 and 4/13.
At `p=37` and `p=41`, all 13 sampled trials per prime remained unknown under
the two-second LP and 60-second integer limits.  This establishes a practical
width transition in the current implementation, not infeasibility.  The four
new 29/31 radices polished to coefficient floors 16, 23, 41, and 131, so none
replaces the existing catalog choices.

## Width layers and the low-coefficient discriminator

Expansion is indexed by **total** extra radix variables, modulo exchanging the
two product operands.  If `w=ceil(log2 p)`, the exhaustive allocations are:

- extra 0: `(w,w)`;
- extra 1: `(w,w+1)`;
- extra 2: `(w,w+2)` and `(w+1,w+1)`;
- extra 3: `(w,w+3)` and `(w+1,w+2)`; and so on.

This accounting prevents an apparently symmetric expansion campaign from
silently omitting `(w,w+2)`.  Unrestricted wider basis families become huge,
so the first added-width discriminator is the exact-sum-`p`, `max|Q| <= 2`
slice.  The current native training set is generated separately as
`qubo_basis_pairs_maxq2.txt`.

The first exact observations are:

- every `max|Q| <= 2` basis participating at `p=11` and `p=13` sums to `p`;
- the longstanding `p=17` and `p=19` `max|Q|=2` leaves are inputs to this
  campaign, not new discoveries produced by it;
- the new all-pairs census records at least 32 such minimum-width pairs at
  `p=17` on the sum-`p` layer (87
  additional pairs remain undecided under the short integer timeout);
- `p=19` likewise has multiple recorded minimum-width witnesses;
- all 1,035 minimum-width pairs at `p=23` are infeasible in the integer
  coefficient box `[-2,2]` (945 by relaxation and 90 by exact integer proof).

The completed coefficient ladder sharpens the last observation substantially.
Every one of the same 1,035 pairs is infeasible at bounds 1, 2, and 3, while
bound 4 has the exhaustively verified pair
`L=(1,2,4,6,10), R=(1,2,4,8,8)`.  Hence the normalized minimum-width
threshold is exactly `Q*(23,10)=4`.  This proves the first coefficient jump;
it does not settle whether an added radix variable restores maxQ two.

Thus tiny coefficients persist beyond 13, but not at minimum width for every
prime.  The immediate question is whether p=23 regains `max|Q| <= 2` at total
extra-bit layer 1 or 2.

### Pareto width and coefficient frontier

The research JSONL retains every verified basis pair rather than only the
single entry selected for the production cache.  This distinction is now
explicitly summarized by
`scripts/summarize_modular_basis_pareto.py`.  For each canonical target-one
prime it records the unrestricted minimum-variable point, the
minimum-variable observed point subject to `max|Q| <= 2`, and the full
nondominated metric tuples

`(total variables, max|Q|, nonzero coefficients, L1)`.

The resulting `observed_e2_upper_bound` is not labelled exact merely because
a certificate exists.  Exactness additionally requires complete scans proving
that every smaller total-width layer has no `max|Q| <= 2` certificate.  This
prevents an expanded low-coefficient entry from being discarded behind a
minimum-width high-coefficient cache winner without turning an incomplete
scan into a lower bound.

### Early compact-leaf assembly probe

`scripts/probe_compact_crt_assembly.py` performs the early adapter diagnostic
suggested by the `e2` program.  It uses only catalog leaves whose raw maximum
coefficient is at most two, then separately measures one complete
binary-to-radix modular block and several blocks sharing the factor bits.  The
controlled exact results are:

| factor bits | moduli | raw maxQ | block maxQ | shared maxQ | shared vars | localized maxQ | localized vars |
|---:|---|---:|---:|---:|---:|---:|---:|
| 4 | 2,3,5,11 | 2 | 23 | 26 | 83 | 23 | 107 |
| 5 | 2,3,5,7,11 | 2 | 23 | 37 | 114 | 23 | 154 |
| 6 | 2,3,5,7,11,13 | 2 | 34 | 51 | 170 | 34 | 230 |
| 7 | 2,3,5,7,11,13,17 | 2 | 34 | 69 | 226 | 34 | 310 |
| 8 | 2,3,5,7,11,13,17,19 | 2 | 34 | 101 | 287 | 34 | 399 |

The coefficient gcd is one in every assembled case, so this increase cannot
be removed by a global rescaling.  It is not a failure of the compact leaves:
the increase is already visible in the residue adapters and then accumulates
on variables shared by several modulus blocks.  Conversely, this probe uses
the current repeated binary-to-radix CRT implementation; it does not prove
that a future localized or mixed-radix adapter must have the same growth.
The seven/eight-prime rows use exhaustively verified max-two research leaves
for 17 and 19 as a process-local overlay; the production cache is not mutated.
The figures are constructive upper bounds for the selected radix choices, not
proofs that a better assembly cannot lower them.

The coefficient decomposition shows that the apparent accelerating curve is
not a geometric interaction between blocks.  Its largest coefficient is an
input-bit linear bias, and at eight moduli it decomposes exactly as

`101 = 7 + 14 + 7 + 23 + 21 + 10 + 19`.

Input/auxiliary couplings remain at eight and auxiliary linear coefficients at
31.  A diagnostic construction gives every modulus a local factor-bit copy
and connects consecutive copies with unit penalties `(x_i-x_j)^2`.  Since all
modular blocks are nonnegative, these coefficient-two equalities preserve the
common zero set without a domination weight.  The localized column above
therefore removes all shared-input accumulation and holds maxQ to the largest
single-block value, 34 through eight moduli.  This is an exact finite fix, but
it adds `2*k*(m-1)` variables for `k`-bit factors and `m` moduli, so it is a
diagnostic rather than the desired asymptotically linear adapter.  The next
construction problem is to obtain the same bounded interface load without
replicating every binary factor bit once per modulus.

A proposed balanced accumulator tree does **not** reduce that replica count.
Balancing is useful, but only for the equality-distribution topology.  There
are `2*k` independent input signals, and every one must be available to each
of the `m` local modular blocks in this adapter architecture.  Consequently
there are `2*k*m` block/input incidences and at least `2*k*(m-1)` replicas
after one occurrence of each signal is reused.  A chain and a balanced
spanning tree on those occurrences both have exactly `2*k*(m-1)` equality
edges.  The balanced version changes equality depth from `m-1` to
`floor(log2(m))` (and maximum equality degree from two to at most three), but
not variables or asymptotic size.  One `O(m)` scalar tree can distribute one
Boolean signal; it cannot distribute `2*k` independent signals.  This is a
lower bound for the local scalar-copy architecture, not a general lower bound
against a genuinely joint word/residue adapter.

The probe now constructs both topologies explicitly and records their equal
variable counts.  Thus a real missing-middle construction must change the
adapter semantics—for example by sharing a multi-bit residue computation or
using a different joint coordinate system—not merely rebalance the equality
edges between the same per-block scalar copies.

There is nevertheless a useful finite middle inside the scalar-copy family.
Partition the moduli into `g` sharing groups and give each factor bit one
occurrence per group.  With `s=2*k` independent input signals this uses
`s*(g-1)` replicas.  If the largest group contains `ell` modular blocks, the
incidence identity gives

`(replicas + s) * ell >= s * m`.

This is an exact load/replica conservation law for grouped scalar sharing;
it is **not** a `variables * maxQ` lower bound, because coefficient signs,
cancellations, and alternative QUBO representations can change maxQ.  The
probe exhausts every unlabeled set partition for the controlled cases (4,140
partitions at eight moduli), then minimizes `(maxQ, nnz, L1)` at each group
count.  The least replication that reaches the fully localized coefficient
bound is:

| factor bits | moduli | shared vars/maxQ | groups | best grouped vars/maxQ | winning partition |
|---:|---:|---:|---:|---:|---|
| 4 | 4 | 83 / 26 | 2 | 91 / 23 | `[2,3,5] [11]` |
| 5 | 5 | 114 / 37 | 3 | 134 / 23 | `[2,3,5] [7] [11]` |
| 6 | 6 | 170 / 51 | 2 | 182 / 34 | `[2,3,5,11] [7,13]` |
| 7 | 7 | 226 / 69 | 3 | 254 / 34 | `[2,3,11] [5,7,13] [17]` |
| 8 | 8 | 287 / 101 | 4 | 335 / 34 | `[2,3,11] [5,17] [7,13] [19]` |

The eight-modulus row removes the observed coefficient growth with 48 extra
variables instead of full localization's 112.  This is a substantial finite
adapter improvement.  Its required group count is still growing in this
small sample, so it is not evidence of an asymptotically bounded-coefficient
linear-variable construction.

That next finite optimizer is now implemented.  One MILP jointly chooses the
sharing group, every verified max-two radix candidate, and its multiplicative
unit gauge.  It deduplicates candidates with identical interface signatures,
then materializes the selected QUBO and checks that the measured maxQ equals
the MILP objective.  The complete group curves are:

| factor bits | joint `(groups:variables/maxQ)` curve |
|---:|---|
| 4 | `1:81/22, 2:92/16, 3:98/16, 4:108/16` |
| 5 | `1:117/30, 2:126/19, 3:135/19, 4:145/19, 5:157/19` |
| 6 | `1:160/39, 2:172/23, 3:183/18, 4:191/16, 5:206/16, 6:219/16` |
| 7 | `1:221/57, 2:237/31, 3:251/23, 4:268/19, 5:281/19, 6:293/19, 7:313/19` |
| 8 | `1:280/89, 2:295/47, 3:312/34, 4:331/34, 5:344/34, 6:361/34, 7:378/34, 8:394/34` |

The strongest controlled endpoint is therefore **312 variables at maxQ 34**
for eight moduli.  It needs only three sharing groups and 32 factor-bit
replicas, versus 335/34 for partitioning the production-cache leaves and
399/34 for per-modulus localization.  The machine-readable selections,
partitions, units, and radices are in `crt_adapter_catalog_grouped.json`.
This is a real practical adapter improvement, but the group count required
to hit each case's internal block floor still grows from two to four across
the sample; it does not yet establish a bounded-group asymptotic family.

One further accounting correction is important for the joint-residue route.
A residue modulo `p_i` contains `ceil(log2(p_i))`, not `k`, bits, and over a
covering CRT basis `sum(log2(p_i)) = Theta(k)`.  The `k`-bit quotient introduced
by independently imposing `x = r_i + p_i*q_i` at every modulus is therefore
an implementation artifact, not irreducible output information.  The existing
`compiler/crt_tree_multiplication_qubo.py` already demonstrates the two main
alternatives: a product/remainder tree, and one CRT-coordinate reconstruction
with only the residue words plus a global quotient.  With ordinary local
partial products it proves `O(n log n)` variables; conditionally replacing
every leaf by an `O(log p)` compact catalog leaf makes the variable count
linear.  Its current global equality has huge coefficients and density, so
coefficient-controlled reconstruction—not information volume—is the actual
remaining obstacle.

The practical program is therefore two-dimensional: determine `e2(p)` for
the leaves and construct a coefficient-controlled adapter family in parallel.
`assembled-block maxQ` is not stored as one intrinsic scalar on a leaf: it
depends on the factor width, requested target unit, neighboring selected
moduli, and which interface coefficients collide.  The research catalog must
retain the leaf Pareto candidates, while the CRT planner computes an
assembly-context interface signature and chooses candidates jointly.  A
single leaf-level tie-break by an adapter number would again optimize the
wrong object.

The first joint interface optimization also exploits a symmetry that is
invisible at leaf level.  For any unit `u mod p`,

`(L,R) -> (u*L,u^(-1)*R)`

preserves the raw leaf QUBO and its product relation, but changes both radix
adapters.  `scripts/optimize_crt_adapter_unit_gauges.py` enumerates these
gauges and solves one MILP selecting a unit per modulus to minimize the
largest accumulated interface coefficient.  It adds no variables:

| factor bits / moduli | baseline shared maxQ | unit-gauge maxQ |
|---:|---:|---:|
| 4 | 26 | 24 |
| 5 | 37 | 33 |
| 6 | 51 | 45 |
| 7 | 69 | 65 |
| 8 | 101 | 95 |

This proves that unit-equivalent leaves are adapter-distinct and must be
generated on demand by the planner.  The improvement is nevertheless modest:
unit gauges redistribute the positive input load but do not supply enough
signed cancellation to bound it.  Candidate-radix interface optimization and
new centered/signed adapter gauges remain live between the two established
extremes: zero-extra-variable unit balancing, and exact but asymptotically
expensive per-modulus input replication.

The planner has also been extended from the single production-cache winner
to **every** verified target-one `maxQ <= 2` radix pair in the research
catalog, together with every unit gauge.  A joint MILP chooses one complete
adapter candidate per modulus.  This is still a zero-extra-variable move and
improves the same controlled cases further:

| factor bits / moduli | baseline shared maxQ | one leaf's unit orbit | full catalog + units |
|---:|---:|---:|---:|
| 4 | 26 | 24 | 22 |
| 5 | 37 | 33 | 30 |
| 6 | 51 | 45 | 39 |
| 7 | 69 | 65 | 57 |
| 8 | 101 | 95 | 89 |

This establishes that leaf-equivalent and leaf-Pareto radix diversity has
real assembly value.  It does **not** establish bounded coefficients: the
optimized sequence still grows strongly.  The generated
`crt_adapter_catalog_gauges.json` records candidate counts, selected units,
and selected left/right bases so that the result is reproducible rather than
merely a reported MILP objective.

A bounded-scan bug was caught during this experiment: rationalizing a
continuous solution can multiply through its denominators, so the resulting
integer certificate must be checked against the declared coefficient bound
*after* rationalization.  The scanner now performs that check.  Older bounded
runs with SAT rows above their requested bound are isolated from the bounded
catalog; unrestricted certificates from them remain mathematically valid.

The generated catalog retains one target per multiplicative-unit orbit.  For
primes, that is only `k=0` and `k=1`.  A requested nonzero target `t` is
obtained from a `k=1` leaf by replacing one radix with
`R'=(t R) mod p`; materializing all `p-1` copies adds no information.  For a
composite modulus the canonical nonzero representative is `gcd(n,k)`, matching
the normalization already used by the CRT constructor.  Unit scaling
preserves coefficient magnitude and sparsity, although the displayed radix
can move outside the original non-wrapping enumeration family.

Prime target zero is solver-free for every positive covering basis pair:
`Hamming(left) * Hamming(right)` is zero exactly when one raw operand is the
all-zero representative, and is at least one on every invalid nonzero/nonzero
row.  The scanner constructs and exhaustively verifies this max-coefficient-1
QUBO directly.

## Artifacts and commands

- Scanner: `scripts/scan_modular_basis_pair_catalog.py`
- Deterministic merger: `scripts/merge_modular_basis_pair_catalog.py`
- Resumable global coefficient polish: `scripts/polish_modular_basis_pair_catalog.py`
- Server campaign: `scripts/run_basis_catalog_campaign.sh`
- Queued width/square extensions: `scripts/run_basis_catalog_extensions.sh`
- Added-width sum-`p` enrichment: `scripts/run_basis_catalog_enrichment_campaign.sh`
- Selective undecided retries: `scripts/retry_modular_basis_catalog_timeouts.py`
  and `scripts/run_basis_catalog_retries.sh`
- Sharded global coefficient polish: `scripts/run_basis_catalog_polish.sh`
- Exact bounded-coefficient frontier:
  `scripts/run_basis_catalog_maxq2_frontier.sh`
- Current compact view:
  `research_results/fixed_modular_qubo/basis_pair_catalog/qubo_basis_pairs.txt`
- Current native certificates:
  `research_results/fixed_modular_qubo/basis_pair_catalog/qubo_basis_pairs.jsonl`

The server-side JSONL shards contain every attempted pair.  The merged JSONL
contains only verified SAT certificates, choosing the best duplicate by
`(max|Q|, nonzero, L1)`.  The text view can be regenerated at any checkpoint.

## First completed strata

The first exact target-one product layers already show a sharp transition:

- `p=11`: 89 of 91 unordered pairs are SAT;
- `p=13`: 8 of 21 are SAT;
- five-bit `p=29`: 0 of 21 are SAT;
- five-bit `p=31`: 0 of 3 are SAT (the known useful leaves are six-bit).

At `p=13`, the two strongest self-pairs are
`(1,2,3,7) x (1,2,3,7)` and `(1,2,4,6) x (1,2,4,6)`, both currently at
`max|Q|=2`.  Both radix totals equal 13.  Seven of the eight feasible pairs
touch one of these two bases; the exception is
`(1,2,4,5) x (1,2,4,8)`.  This is the first clean evidence from an exhaustive
layer that the total-`p` boundary is a high-value family rather than merely a
successful hand-picked motif.

For `p=13` squaring, only 3 of the 36 same-width ordered pairs are SAT.  Every
one uses input `(1,2,4,7)` or `(1,2,4,8)` and output `(1,2,3,6)` or
`(1,2,3,7)`.  The separate four-input/three-output modular-cover scan rejects
all 12 pairs in its declared coefficient box, so the existing four-bit output
is not being missed by the smaller obvious output family.

## Independent p=83 result

The prior fixed-codebook exactification batch is complete.  Of 68 deferred
codebooks, the lazy formulation proved 49 infeasible within both tested
coefficient boxes and timed out on 19.  The stronger eager formulation proved
all 19 remaining cases infeasible within those boxes.  Thus the batch closes
with 68 bounded-infeasible cases and no `p=83` leaf; it is not an unbounded
nonexistence proof.
