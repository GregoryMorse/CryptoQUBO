# Carry-aware multiplication pattern results

The primary objective is auxiliary count, followed by maximum absolute
coefficient and quadratic-term count.

| relation or macro | result | auxiliaries | max coefficient | scope |
|:---|:---|---:|---:|:---|
| complete 3x3 learned codebook | constructive | 4 | 280 | exact exhaustive 2^16-row certificate |
| complete 3x3 learned codebook | constructive | 5 | 312 | exact exhaustive 2^17-row certificate |
| complete 3x3 structural learned codebook | constructive | 5 | 1067 | exact; one witness is `a2*b2`, five ANFs total 55 monomials |
| complete 3x3 five-of-six / pair fusions | infeasible | 5 | - | 51 fixed descendants |
| complete 3x3 rank-five linear quotients | infeasible | 5 | - | all 63 GF(2) kernel directions |
| complete 3x3 four-signal cover plus learned bit | unknown | 5 | - | 16 covers; 4,439 exact conflicts retained |
| complete 3x4 learned-core extension | constructive | 9 | 283 | exact solver-free composition; 47 valid-row states |
| complete 3x4 nonlinear quotient | constructive | 8 | 13130 | exact exhaustive 2^22-row certificate; 48 valid-row states |
| complete 3x4 second nonlinear quotient | constructive | 7 | 318412 | exact exhaustive 2^21-row certificate; 41 valid-row states |
| complete 3x4 schoolbook | constructive | 11 | 4096 | baseline |
| complete 3x4 weighted windows | constructive | 10 | 768 | exact, solver-free |
| complete 3x4 binary serial carries | infeasible | 8 | - | fixed eight carry bits |
| complete 3x4 minimum trade covers | infeasible | 8 | - | first 12 nonlinear codebooks |
| complete 3x4 layered carry plus one learned bit | unknown | 9 | - | 132 exact conflicts retained |
| low columns `[0,2)` | exact certificate | 1 | 8 | beats generic two witnesses |
| low columns `[0,3)` | exact certificate | 4 | 256 | beats one fused generic five-witness atom |
| low 3-bit streaming product | exact certificate | 5 | 42 | rank-five quotient, kernel `011101` |
| middle columns `[2,4)` with carry | infeasible through 4 | <=4 | - | complete nine-signal subsets; generic cost is 5 |

The exact low-column macro is installed as
`low_two_column_multiplication_tile`. Raw failed-search checkpoints are not
catalog entries; compact aggregate records are retained instead.

The four-auxiliary 3x3 result was obtained by deleting the `a2*b2`
coordinate from a structural five-bit certificate and allowing the remaining
labels to be relearned by the QUBO response fields. The initial projection
used 14 labels; the exact result uses only 11. Only 19 of 64 raw labels stayed
unchanged, so this is not a fixed coordinate deletion or a linear quotient.
Its four coordinate ANFs have degrees `(6,5,6,3)` and `(25,19,17,6)`
monomials. The last coordinate has the compact form
`b1 & majority(a0, ~a1, ~b0)`, while the others are nonlocal patched-product
functions. See `mul3_four_certificate_summary.json` for compact provenance.

Together with the existing lower bound, the exact range is now
`3 <= q(3) <= 4`. Three-auxiliary alternating searches are running from all
four coordinate deletions; each deletion happens to use only seven or eight
distinct initial labels.

The four-auxiliary 3x3 relation also composes with three zero-auxiliary
`L+c*d=0` column atoms. Retaining the high three bits of the low 3x3 product
and two extension carries gives an exact 3x4 construction with nine
auxiliaries, maximum coefficient 283, and 162 nonzero coefficients. This
strictly improves the previous ten-auxiliary, coefficient-768 weighted-window
construction. Its valid witnesses use 47 states; deleting one coordinate
leaves 36--45 states, and all nine eight-auxiliary nonlinear quotient searches
are being tested.

One quotient has now closed exactly. It deletes the first extension carry and
relearns only 15 of 128 valid-row labels, producing an eight-auxiliary 3x4
QUBO with 48 states. All nine fixed coordinate deletions are infeasible, so
the relabeling is essential. The current exactified coefficients are large
(maximum 13,130) and should be polished after auxiliary-count discovery, but
the variable-count result is already a strict improvement.

The quotient step has now succeeded again at seven auxiliaries. Two
independent state families closed exactly even though all eight fixed
coordinate deletions were infeasible. The selected certificate changes 47 of
128 labels after projection, uses 41 states, and retains a six-term
degree-three carry-like coordinate. Its current maximum coefficient is
318,412; auxiliary-count discovery still has priority over polishing. Both
seven-bit state families are seeding the six-auxiliary frontier.

The degree-three coordinate is not merely similar across runs: it is exactly
the same Boolean function in the 3x3 four-auxiliary certificate and both the
3x4 eight- and seven-auxiliary certificates,
`b1 & majority(a0, ~a1, ~b0)`. This is the first stable symbolic state basis
element observed across multiplier widths.

The low-three-column certificate also has a stronger streaming
interpretation. Its initial solver-free transducer used two carry states and
four mined witnesses. Exhausting all 63 rank-five GF(2) quotients found an
exact quotient with kernel direction `011101`. It eliminates the high carry
and XORs it into three witnesses, leaving the explicit state
`(carry0, a0b1^carry1, a0b2^carry1, a1b1, a2b0^carry1)`. The installed
certificate has maximum coefficient 42 and 80 nonzero coefficients.
Here `carry1` is exactly the all-ones monomial
`a0*a1*a2*b0*b1*b2`, so the XOR states are product witnesses punctured at
`7*7`. The initially exactified QUBO had one alternate zero label at `2*4`;
the unit implication penalty `q2*(1-a0)` removes it without new variables or
raising the maximum coefficient. This gives a concrete sparse-patch rule to
test in wider multiplication windows.
Exhaustive projection over `2**14` rows now finds one zero state for every
operand pair. For a 4x4 multiplier, a continuation using `t` fresh
variables now yields a complete exact construction with `5+t` internal
variables.
All 63 rank-five directions were checked and direction 29 was the unique
success. All 31 rank-four linear descendants of that codebook are infeasible;
nonlinear four-state encodings are not excluded. Compact provenance is in
`low3_five_state_certificate_summary.json`.
The dedicated search is `scripts/search_mul4_streaming_continuation.py`.
The earlier six-state decomposition has a rigorous zero-extension lower bound
recorded in `mul4_streaming_aux0_audit.json`. The improved five-state core is
also infeasible with zero fresh variables even when all five states are
available to the continuation. Its active one-variable frontier therefore
targets a six-internal-variable 4x4 multiplier.

The five high output bits are each individually infeasible with zero fresh
variables. For the joint high continuation, all 20 natural fixed one-bit
witnesses (carry bits, carry thresholds, and remaining partial products) are
also exactly infeasible. Therefore a six-variable 4x4 result requires a
nonlinear learned continuation coordinate; seven variables remain the
parallel fallback. See `mul4_five_state_frontier_summary.json`.
All 190 unordered pairs among those 20 structural witnesses are likewise
infeasible, so a seven-variable continuation cannot be a plain pair of
ordinary carries, thresholds, or partial products. Learned 3x4-state transfer
pairs have now also been exhausted: all 91 unordered pairs among the 14
transferred coordinates are exactly infeasible. Mixed structural/learned
pairs have now also been exhausted: all 280 are infeasible. Consequently all
`C(34,2)=561` pairs in the combined candidate library have exact negative
certificates. The active seven-variable route must learn at least one new
nonlinear coordinate; unrestricted nonlinear relabeling remains active.

## Restriction-core lower bounds

The complete multiplication graphs form a variable-fixing partial order.
After swapping operands if necessary, `(r',s')` is a restriction of `(r,s)`
whenever `r'<=r` and `s'<=s`: fix the high operand bits and the consequently
impossible high product bits to zero. Thus lower bounds propagate upward and
upper bounds propagate downward without changing the auxiliary set. The
checked implementation is `compiler.multiplication_restrictions`.

`compiler.multibit_refinement_cegar_qubo` can now require zero witnesses for
only a selected subset of valid rows while keeping every invalid semantic row
strictly positive and the entire lifted cube nonnegative. UNSAT for such a
subset is therefore a sound lower bound for the full relation; omitted valid
rows are don't-care fibers, not accidentally treated as invalid rows.

For 3-by-3 at three auxiliaries, static 24--64-row cores each learned hundreds
of exact Farkas no-goods but timed out, while 20 and 21 rows were satisfiable.
The adaptive solve/rank/add chain then found that `(6,6)` was the hardest row
omitted by the 21-row QUBO (all eight labels positive) and incorporated it in
an exact 22-row certificate immediately. Its hardest 23-row extension then
excluded 683 labelings and accumulated 743 exact no-goods before its first
600-second bound. The resumed run ultimately remained unknown after checking
5,121 labelings and retaining 5,864 exact conflicts, so the campaign has been
redirected to 3-by-4 rather than spending more time on the same stalled core.
Whenever another SAT core is found, the chain adds its hardest omitted row. Reaching 64 rows would
prove `q(3,3)=3`; subset UNSAT at any step would prove `q(3,3)=4` and transfer
that lower bound to every larger rectangular multiplier.

For 3-by-4 at six auxiliaries, three independent 24-row cores are exactly
satisfiable. A closure-selected 28-row core then extended exactly through 29
and 30 explicitly required rows. More importantly, direct evaluation of the
30-row QUBO found zero-energy labels on 15 additional valid product rows.
Because the QUBO is unchanged and every invalid semantic row remains strictly
positive, this promotes it immediately to an exact 45-row subset certificate.
The closure-aware campaign now adds all such free rows before forcing the next
positive-energy row; its first genuine extension is therefore 45 to 46 rather
than 30 to 31. This is still a subset result, not yet a six-auxiliary encoding
of all 128 products, but it is the strongest exact 3-by-4/q=6 core currently
known in this repository.

The two preceding extensions, 28 to 29 and 29 to 30, changed no labels on
their previously covered rows. The first closure-aware hard extension forces
the product `(7,13)`, however, and exact cardinality-constrained CEGAR excludes
all continuations at label distance zero, one, and two from the 45-row
certificate. A conflict-enriched replay subsequently closed distance three as
well, so this particular 45-to-46 extension requires at least four coordinated
row-label changes. These are neighborhood exclusions, not unrestricted lower
bounds. Minimum-distance MaxSAT and the bounded replays initially
inherited 1,214 exact conflicts from the completed beam campaign. After folding
in the unrestricted 46-row run and other completed lanes, the latest server
replay starts with 1,942 directly applicable no-goods to locate the first
viable relabeling radius.

## Auxiliary-growth conjecture

Write `q(r,s)` for the minimum number of internal variables in an ideal QUBO
for the complete unsigned multiplication graph, including all `r+s` product
bits as semantic variables. The certified facts are presently
`q(2,2)<=1`, `q(2,3)=2`, `q(2,4)<=3`, `q(2,5)<=5`,
`3<=q(3,3)<=4`, and `q(3,4)<=7`.  The generic width-independent bound
`q(2,s)<=2*s-3` remains useful but is not a matching lower bound.  The new
2-by-3 and 2-by-4 certificates follow the striking `M-1` count; the active
2-by-5/four-auxiliary search is the first test of whether this is a true
width-two recurrence rather than a small-width coincidence.

The matching 2-by-3 lower bound is unusually compact. Three one-bit
octahedral trade equations use only six multiplication rows; XORing them
cancels every row label twice but leaves the three odd right-hand sides, so
it proves `0=1`. The human-checkable certificate is
`mul2x3_q1_trade_core.json`; the full subset-CEGAR certificate is
`mul2x3_q1_lower_bound.json`.

The new 2-by-4 three-bit codebook is still structurally small.  With
`A=2*a1+a0` and `B=sum(2**j*bj)`, one minimum-width gauge is
`z0=a1*b1*(~a0 OR (~b0 AND ~b2))`,
`z1=a0*a1*((b0 AND b1) OR (b2 AND ~b0) OR (~b0 AND ~b1))`, and
`z2=a1*b2*(b3 OR ~a0 OR ~b1)`.  It differs at only four factor pairs from a
three-coordinate quotient of the older four-bit run-state code.  The exact
2-by-5/five-bit certificate is even closer to its arithmetic seed: only
`(A,B)=(3,27)` changes, from label 19 to label 3.  These sparse punctures are
strong evidence that a general construction should combine a stationary
run/carry code with a small hierarchy of context-dependent exception states.

The most useful working hypothesis is nevertheless subquadratic. With
`m=min(r,s)` and `M=max(r,s)`, a diagonal-column stream has only `O(m)`
numeric carry values and hence `O(log m)` bits of carry information per
column. If learned QUBO states can absorb the partial-product witnesses as
the five-state quotient does, this suggests
`q(r,s)=O(M*log2(m))`, up to boundary terms. The tiny data are compatible:
`floor(M*log2(m))` gives 4 for 3x3 and 6 for 3x4, making the active
six-auxiliary 3x4 and six/seven-auxiliary 4x4 frontiers especially
informative. It is not yet a
theorem: QUBO exposure may require more bits than carry information alone,
and complete-graph QUBOs are nonlocal enough that a column-cut argument is
not automatically a lower bound. The next decisive measurements are an exact
3x4 lower bound and any 4x4 certificate below eight variables.

For tiled multiplication, a square `m x m` kernel replaces `m**2` raw
partial-product witnesses by `2*m` product-output wires plus `q(m,m)` internal
variables. It strictly compresses that product-generation layer exactly when
`q(m,m) < m**2 - 2*m`. Thus a three-auxiliary 3x3 kernel only ties the nine
raw products, while a seven-auxiliary 4x4 kernel is the first decisive target:
`8 + 7 = 15 < 16`. At 5x5 the corresponding useful threshold is
`q(5,5) <= 14`. These comparisons do not include the adders used to combine
neighboring tile outputs, so they are kernel crossovers rather than complete
multiplier-size bounds.

The earlier three-auxiliary 3x3 runs covered only four coordinate deletions
and four random starts. The strengthened campaign `mul3_q3_sparse_gauges`
tests every nonzero GF(2) quotient direction of three exact four-state gauges,
including the sparse `(7,2)` and `(7,7)` shears, with stable separation. The
queued `mul4_q7_sparse_gauges` campaign targets the five-state-core plus
two-continuation-state construction using transferred 3x4 orientations and
the same rare-event principle. Previous five-state continuation jobs were
interrupted after only a handful of alternating iterations and did not use
stable separation; their absence of a certificate is not evidence that seven
auxiliaries are impossible.

For factoring, `x*y=N` is a restriction of this graph obtained by fixing the
product bits, so every complete-graph construction gives the same auxiliary
upper bound. Its true minimum is `N`-dependent and may be smaller (sometimes
much smaller for sparse or degenerate factor sets). Any size-only conjecture
should therefore concern the complete graph, or the worst case over `N`, not
claim the exact minimum for every fixed integer.

The six-bit perfect-hash campaign uses stable separation: latent labels are
held fixed until the current QUBO satisfies every lifted-row lower bound.
Earlier alternating runs could relabel after a partial cut batch and then
fall from a promising near-codebook into the constant-one 128-violation
plateau. This policy change makes the search a genuine incumbent-preserving
block alternation rather than inference from a still-invalid response field.

## Diagonal recurrence frontier

The direct subquadratic route now has a finite mathematical interface. A
steady diagonal column satisfies
`carry_in + sum_i(a_i*b_i) = output + 2*carry_out`, with carry in `0..m-1`
and therefore `ceil(log2(m))` carry bits. Every `a_i*b_i` is already a legal
quadratic coupling; only exposure of the zero set is at issue.

`diagonal_information_width.json` now measures this distinction directly.
The reduced arithmetic carry MDD has exactly `m` states: zero future product
populations emit the binary expansion of the current carry, proving that all
states are pairwise distinguishable. For `m=4,B=2`, only two internal bits of
information cross the middle boundary, while the best current exact exposure
uses seven auxiliaries (`q(4,2)<=7`, or 3.5 per column). Closing this measured
exposure-information gap, rather than reducing arithmetic carry width, is the
precise target of the multi-column search.

Exact finite audits show zero local auxiliaries at `m=1` and infeasibility at
`m=2,3,4`. Learned/product-state certificates close `m=2` with one local bit
(maximum coefficient 10), `m=3` with two (maximum 34), and `m=4` with three
(maximum 36). The `m=1,2,3,4` transition tiles are installed and compose into
arbitrary rectangular multipliers. The 2x2 composition is exhaustively
projected, and zero witnesses are checked for every factor pair at 2x3, 3x3,
3x4, and 4x4.

Crucially, the one-column route cannot have logarithmic local exposure.
Fixing `carry_in=0` gives the complete `m`-product population-sum graph. Its
verified trade cliques force at least 3, 4, and 5 auxiliaries for `m=4,5,6`.
All seven rank-two GF(2) quotients of the exact three-state `m=4` certificate
are correspondingly infeasible. Therefore an `O(M*log(m))` direct QUBO must
amortize those witnesses across multiple adjacent columns. The first fused
test contains two full `m=4` columns. Separate optimal tiles give an exact
eight-bit state: three local witnesses, a two-bit boundary carry, and three
local witnesses. More importantly, treating both columns as one weighted
integer balance absorbs one of their eight partial products and witnesses the
other seven, with no internal carry. This is an exact solver-free `q(4,2)<=7`
certificate. Direct random jumps to three/four bits fell into a degenerate
exposure basin; the active staircase now deletes each coordinate from each of
the four equivalent seven-product source codebooks and lets the quadratic
response relabel the remaining six. All 28 variants run independently. A
success becomes the source for five bits, and so on. Compact provenance is in
`diagonal_recurrence_summary.json`.

For a `B`-column exact tile write `q(m,B)` for its internal variables,
excluding semantic factor/output bits but including internal window carries.
Tiling the `M+m` output diagonals costs approximately
`ceil((M+m)/B)*q(m,B)`, plus `O((M/B)*log(m))` boundary state. Thus the direct
goal is not a one-column `q(m,1)=O(log(m))`--that route is disproved--but a
family with `q(m,B)=O(B*log(m))` for a suitable growing block width. The
`m=4,B=2` descent is the smallest finite experiment that can reveal such
amortization without asking a solver to discover the complete construction
at once.

## The invariant is an exposed quadratic lift

Comparing independent exact certificates rules out a search for one literal
carry formula as the primary invariant.  The nine exact 2-by-4/four-auxiliary
codebooks have no nontrivial common equality partition of their 64 valid
factor pairs: overlaying their label partitions connects every pair.  Raw
auxiliary coordinates are therefore gauge-dependent.  In contrast, the
independent 3-by-3 and 3-by-4 certificates retain a robust three-class
`48/15/1` quotient, so useful arithmetic state can still appear inside a
particular width family without being universal across all multipliers.

The common mathematical object is instead an exposed lift.  For a valid
multiplication row `v`, choose a label `z(v)` in `{0,1}^q` and form all degree
at-most-two features of `(v,z(v))`.  A codebook succeeds exactly when those
lifted valid rows form the zero face of a linear functional while every other
visible/auxiliary assignment has positive energy.  Octahedral moment trades
are the smallest obstructions to such a face; general signed circuits of the
quadratic feature configuration are the complete obstructions.  Thus the
minimum auxiliary count is the minimum Boolean lift dimension that destroys
all adverse moment circuits.  Gate values, carries, run boundaries, and
affine coordinates are structured proposals for that coloring, not the
definition of it.

This also explains two otherwise conflicting observations.  The original
2-by-5 `patch-or` seed breaks all 536 octahedral trades but its fixed exposure
is infeasible, so four-row trades are necessary but higher signed circuits
are decisive.  The CEGAR search repaired that higher obstruction by changing
one label and then passed exhaustive verification.  Conversely, a certificate
may look arithmetically opaque in one gauge while a relabeling exposes a
simple state interpretation.

`scripts/search_multiplication_multibit_cegar.py` now searches this object
directly.  SAT owns only the valid-row labels, a continuous LP tests whether
the proposed lift is exposed, and an exactly reconstructed Farkas circuit is
returned to SAT as a no-good.  Seeds supply arithmetic locality without
restricting the final coordinate functions.  Its first campaign found exact
2-by-3/two-bit, 2-by-4/three-bit, and 2-by-5/five-bit codebooks.  Five quotient
lanes plus one unrestricted lane now test 2-by-5/four-bit exposure.

The trade layer has also been made width-scalable.  It previously enumerated
all joint assignments whose coordinate parities were even, requiring
`2^(3*q)` clauses per four-row trade.  The equivalent encoding now defines
each four-row XOR with 16 clauses and adds one disjunction, requiring only
`16*q+1`.  At 2-by-5/q=5 this reduces the 536-trade prefilter from about 17.6
million clauses to 43,416 while preserving exact semantics.

The broader recurrence hypothesis is therefore a bounded-state *moment
coloring* across a multi-column window, not a fixed list of local carry bits.
If the number of inequivalent adverse circuits crossing a width-`m` boundary
can be separated by `O(log m)` label bits after amortizing over a window, it
gives the desired `O(M log m)` construction.  The active searches test the
smallest instances where this claim can either produce a new certificate or
yield reusable exact circuit cores for deriving a lower bound.

## Redundant-radix 3-by-3 frontier

### Exact-width odd-band and canonical-output result

The factoring-specific, target-uniform relation now removes irrelevant zero,
even, and leading-zero operands without learning a fixed target's factors.
An exact-width odd factor is

```
2**(bits-1) + 1 + sum(weight[i] * u[i])
```

where the even weights are twice a complete residual subset-sum basis.  At
four bits the minimum input bases `(2,4)/(2,4)` are zero-auxiliary UNSAT.  A
single input split closes the complete 16-fiber relation:

```
left   = 9 + (2,2,2) . u
right  = 9 + (2,4)   . v
output = (1,1,2,4,8,16,32,64,127) . z
```

The output word is the minimum-Hamming representation of the product and is
shared by every pair with that product.  It can therefore be fixed from `N`
without knowing either factor.  Exact fixed-codebook integer recovery proves
max-absolute coefficient 9 feasible and 8 infeasible for this codebook.
After fixing `N=143`, exhaustive verification gives five variables, ten
couplers, `max|J|=6`, and `max|h|=14`; the Wallace baseline has 44 variables,
137 couplers, `max|J|=4`, and `max|h|=9`.

The width-five one-extra input root frontier did not produce a construction:
two bases were infeasible at normalized margin `1e-4`, while `(1,1,2,3)`
timed out.  These are not unrestricted width-five lower bounds.  The exact
certificates and bounded-coefficient threshold live under
`bounded_output_radix_20260808` and
`bounded_output_radix_polish_20260808`.

The candidates now follow a reusable split/fold recurrence.  Split the
`m`-bit MSB into two positive weights and, for `q=2^m-1`, use product weights
for `z=p+(q-1)t` with two `m`-bit subwords.  The one-sided family has `4m+1`
visible variables and no auxiliary.  Exact core probes cover `m=3,4,5`; this
is currently a radix recurrence and not yet a complete QUBO recurrence.

`radix_mul3x3_core_summary.json` records nine exact zero-auxiliary semantic
cores that separate factor-radix redundancy from product-radix redundancy.
The strongest positive seed uses `(1,1,2,3)` on both factors and the tight
six-bit product radix `(1,2,4,6,12,24)`: 16 diagonal/complement-diagonal
fibers close 27 of 64 with maximum coefficient 48.  With only one redundant
factor the analogous 13-variable seed closes 22 fibers and its adaptive chain
has reached 41 fibers.  These remain partial certificates.

The symmetric chain has reached a separate 36-fiber core.  Its complete
14-variable truth-table contains only 40 zero raw words, and its factor
representatives for values 3 through 6 change with the other operand.  This
confirms that the redundant coordinate is acting as contextual carry/product
state, not as a fixed binary recoding.

The radix shortlist is no longer chosen only by visual resemblance to the
binary basis.  Maximizing the sum of log witness-domain sizes over all
semantic products selects `(1,1,2,3)` and `(1,2,4,6,12,24)` as the top
3-by-3 factor and output bases in the exhaustively searched tight-width
classes—the same pair found by the exact closure campaign.  The extrapolated
4-by-4 leader is `(1,1,2,4,7)` / `(1,1,2,4,7)` /
`(1,2,4,8,15,30,60,105)`.  Results from its bounded exact core campaign live
under `radix_mul4x4_entropy_diagonal_20260801`; only terminal `core_sat` records
are evidence for exposed faces, and only `sat` records are full multipliers.
The smaller 16-diagonal experiment resolved in one iteration for both the
17-variable one-sided and 18-variable symmetric forms, but closure remained
exactly 16.  This is a useful negative heuristic result: maximum
representation entropy does not automatically maximize quadratic closure.

As an exact control, requiring both operand-swap symmetry and coefficient
symmetry between the duplicate weight-one coordinates makes the full
zero-auxiliary 3-by-3 problem UNSAT.  This is not an unrestricted lower bound;
it establishes that equal-weight radix bits must remain labelled because the
codebook uses them for distinct contextual roles.

The width-four lift is also positive: the one-sided split-MSB/folded-product
family has reached a verified 31-of-256 semantic core using 17 visible
variables and zero auxiliaries.  Its recovered checkpoints are
`radix_mul4x4_diagonal_core18.json`, `radix_mul4x4_core27.json`, and
`radix_mul4x4_core31.json`.  Factor
value 10 and product value 210 already use counterpart-dependent aliases.
The initial width-five dense probe remained unresolved at zero iterations;
it is an engine-scaling limit, not evidence against the radix family.

The binary-factor candidate with seven-bit output radix
`(1,1,3,3,6,11,24)` is conclusively eliminated at zero auxiliaries: its
16-fiber low quadrant is core-UNSAT, and every full multiplication graph would
have to expose that core.  This distinction is deliberate: no partial
`core_sat` record is reported as a multiplication construction, while a
`core_unsat` subset is already a valid lower bound for its complete radix.
