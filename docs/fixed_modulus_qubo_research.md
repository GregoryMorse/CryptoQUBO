# Fixed-modulus QUBO research

## The semantic distinction

The linear relation

```text
A mod n = k
```

has a direct ideal QUBO.  For nonnegative input weights, introduce a bounded
integer quotient `q` and square

```text
(A - k - n*q)^2.
```

The quotient is represented by a minimum-length limited subset-sum basis.  No
SAT, LP, or MILP is required.

The CRT factoring primitive is harder:

```text
X*Y mod n = k.
```

Its arithmetic residual is already quadratic, so squaring it is quartic.  The
compact problem is instead an existential residue-codebook problem.  Each
operand's bits have positive subset-sum weights covering all residues modulo
`n`.  A residue may have several bit representations.  Every valid semantic
pair must have at least one zero-energy representative, while every invalid
semantic pair must have positive energy.  Duplicate valid representations do
not all need to be zeros.

This existential freedom is essential; treating the relation as a strict
Boolean truth table can report false auxiliary lower bounds.

## Proved reusable reductions

- Targets are classified by `gcd(n, k)`.  If `d = gcd(n,k)`, there is a unit
  `u` with `d*u == k (mod n)`.  Scaling one operand's residue basis by `u`
  retargets a target-`d` certificate without changing any QUBO coefficient or
  witness bit pattern.  Thus an all-`(n,k)` table needs only one fundamental
  construction per divisor/gcd class of `n`; for prime `n`, only target one
  and target zero are fundamental.
- For prime `n` and target zero, the direct QUBO
  `sum(left_bits)*sum(right_bits)` is ideal under existential semantics.
- A universal fixed-target multiplication construction exists with one-hot
  residue variables and no auxiliaries.  It uses `2*n` variables and is a
  correctness baseline, not a compact construction.

## Zero-auxiliary calibration

The following target-one instances were completely verified.  “Bits” is the
number of residue representation bits per operand; every listed QUBO has zero
additional auxiliary functions.

| Modulus | Bits | Left basis | Right basis |
|---:|---:|---|---|
| 3 | 2 | `(1,1)` | `(1,1)` |
| 5 | 3 | `(1,2,1)` | `(1,2,1)` |
| 7 | 3 | `(1,2,3)` | `(1,2,3)` |
| 9 | 4 | `(1,1,2,4)` | `(1,1,2,4)` |
| 11 | 4 | `(1,2,4,3)` | `(1,2,4,3)` |
| 13 | 4 | `(1,2,3,6)` | `(1,2,3,7)` |
| 15 | 4 | `(1,2,4,7)` | `(1,2,7,11)` |
| 17 | 5 | `(1,1,2,4,8)` | `(1,1,2,4,8)` |
| 19 | 5 | `(1,2,3,4,8)` | `(1,2,3,4,8)` |
| 23 | 5 | `(1,1,3,6,12)` | `(1,1,3,6,12)` |
| 43 | 7 | `(1,1,2,3,5,10,21)` | `(1,1,2,3,5,10,21)` |
| 47 | 7 | `(1,1,1,3,6,12,23)` | `(1,1,1,3,6,12,23)` |
| 53 | 8 | `(1,1,1,2,4,8,16,20)` | `(1,1,1,2,4,8,16,20)` |

Two negative controls show why paired-basis search matters:

- For modulus 13, the symmetric bounded basis `(1,2,4,5)` is infeasible with
  zero auxiliaries, but asymmetric bases `(1,2,3,6)` and `(1,2,3,7)` work.
- For modulus 15, all bounded no-wrap basis pairs are infeasible with zero
  auxiliaries, while many independently wrapped basis pairs work.

Thus the auxiliary count is not an invariant of the modular relation alone.
It is a property of the relation together with both residue codebooks.

## Solver-free coefficients from an exposed codebook

The coefficient LP is not intrinsic once one representative of every valid
semantic residue pair has been identified.  Let `Z` be those selected Boolean
rows and let `phi` be the complete degree-at-most-two feature map.  Every
coefficient vector that makes the selected witnesses zero lies in the exact
integer nullspace of

```text
[phi(z) for z in Z].
```

Project every other Boolean row into that nullspace.  A mistake-driven integer
separator then adds a violated projected row until invalid rows have energy at
least one and valid rows are nonnegative.  All arithmetic is exact: rational
RREF builds a primitive integer nullspace and every correction is integral.
There is no SAT, LP, MILP, Gurobi, SciPy, or floating-point reconstruction.

`direct_codebook_modular_multiplication_qubo` implements this construction.
It regenerates all ten checked-in zero-auxiliary certificates for moduli
`3,5,7,9,11,13,15,17,19,23` in at most 1,005 integer corrections.  The same
routine accepts explicit one- or two-bit labels, so an arithmetic lift rule
for 29/31 can be compiled to coefficients without a coefficient solver.

This moves the open problem.  Coefficient generation is easy; choosing an
*exposed codebook* is the real combinatorial object.  A radix by itself is not
enough.  For example, the successful 13, 19, and 23 certificates cannot all be
recovered by globally taking the lexicographically first, last, minimum-weight,
or maximum-weight representation of every residue.  Their duplicate choices
depend on the residue.  At 29/31 the additional unknown is a small lift/color
rule.  A universal direct theorem therefore needs a formula for those choices,
not another coefficient optimizer.

## Efficient basis enumeration

For sorted positive no-wrap bases, interval coverage is characterized without
enumerating subsets.  If the current weights cover `0..S`, the next weight may
be at most `S+1` until `S >= n-1`.  A depth-first recurrence with the upper
bound `(S+1)*2**remaining-1` therefore enumerates only viable prefixes.

Wrapped bases use an `n`-bit residue mask.  Adding weight `w` replaces mask
`M` by `M | rotate(M,w)`.  Unit scaling and bit permutation are quotiented by
the lexicographically minimum sorted unit multiple.  At width five this gives:

| Modulus | Wrapped bases | Unit-scaling orbits |
|---:|---:|---:|
| 29 | 448 | 16 |
| 31 | 96 | 4 |

The target-preserving symmetry scales the left basis by `u` and the right by
`u^-1`.  Consequently one may canonicalize the left basis while retaining all
right bases; this is a complete paired-basis search, not a heuristic sample.

## Quadratic trades: the zero-auxiliary obstruction

Write `phi(v)` for the complete degree-at-most-two Boolean feature vector of a
row.  If selected valid rows `Z` and invalid rows `I` satisfy

```text
sum(phi(z) for z in Z) = sum(phi(i) for i in I),
```

then no ideal QUBO can be zero on `Z`: the two energy sums must be equal, while
the invalid sum must be strictly positive.  This is an exact integer
certificate and needs no coefficient LP.

Two tiny trade templates explain the complete modulus-31 boundary:

1. Re-pairing cycles preserve the left and right codeword multisets.  Linear
   and within-operand quadratic moments cancel automatically.  Two disjoint
   invalid cycles are a trade when their cross-moment deltas are opposites.
2. The even and odd parity halves of a three-dimensional Boolean subcube have
   equal degree-two moments when its three direction masks have disjoint
   supports.

For target one modulo 31 and five representation bits per operand, exhaustive
wrapped-basis classification gives 96 bases, four left unit orbits, 384
inequivalent ordered basis pairs, and 1,302 possible existential codebooks.
Exactly 1,300 codebooks contain a cycle trade and the remaining two contain a
subcube trade.  Therefore **no five-bit covering basis pair admits a
zero-auxiliary ideal QUBO for `X*Y == 1 (mod 31)`**.  This refutes any universal
minimal-width, zero-auxiliary basis formula.

For modulus 29, all 608 codebooks over the six bounded five-bit basis pairs are
also infeasible as unbounded coefficient LPs.  Exact trade templates explain
607; the remaining codebook has an exact rational Farkas certificate.  The
full 448-base wrapped space has not yet been exhausted, so the corresponding
all-bases impossibility claim is still open.

## Auxiliary bits as a lift

An auxiliary assignment lifts each chosen original representative into a
higher-dimensional Boolean row.  The minimum auxiliary count can therefore be
viewed as the minimum lift dimension in which the valid codebook becomes
quadratically separable.  This is more informative than treating auxiliaries
as anonymous ILP slack functions: trade certificates become forbidden partial
colorings of the codebook.

The continuous-coefficient CEGAR search stores these forbidden partial
codebooks and leaves only the representative/auxiliary choices integral.
Current resumable calibrations are still open:

- six-bit zero-auxiliary bases: 260 conflicts for modulus 29 and 268 for 31;
- bounded five-bit one-auxiliary bases: 100 conflicts for each modulus;
- bounded five-bit two-auxiliary bases: 50 conflicts for each modulus.

These are searches, not lower bounds.  They do show that one or two auxiliary
bits do not become automatic merely because the coefficient variables are
continuous.

### A one-auxiliary lower bound by Gaussian elimination

For the five-bit pure-binary modulus-29 target-one radix, the dominant
four-row trades give an especially simple lifted law.  Assign one auxiliary
color `c_r` to the selected witness for each valid residue pair `r`.  Exact
enumeration of the invalid auxiliary assignments shows that each trade
survives if and only if its four zero colors have even parity.  Breaking it
therefore requires XOR equal to one.

Three of the resulting equations are already contradictory:

```text
c_(5,6)  + c_(6,5)  + c_(8,11) + c_(11,8) = 1
c_(2,15) + c_(5,6)  + c_(8,11) + c_(15,2) = 1
c_(2,15) + c_(6,5)  + c_(11,8) + c_(15,2) = 1
```

XORing their left sides cancels every color twice, while the three right
sides XOR to one.  The binary radix has 16 possible representative codebooks,
and Gaussian elimination produces a contradiction for every one.  Hence
**one auxiliary bit is impossible for the complete five-bit binary
modulus-29 radix**.  This is an exact trade proof, not a timed-out search.
`exact_one_auxiliary_parity_trade_certificate` enumerates the trade equations,
verifies their lifted moment behavior, and returns the explicit GF(2)
contradiction.  It uses no coefficient LP or SAT solver.

This identifies a simpler auxiliary domain: witness functions are colorings
of the valid codebook, four-row moment trades are parity checks, and the first
lower-bound layer is a binary linear system.  Two auxiliary bits assign a
two-bit syndrome; every four-row trade must have a nonzero syndrome in at
least one coordinate.  Larger Farkas obstructions remain after satisfying
these small checks, so the parity layer is necessary but not yet a complete
construction for 29/31.

## Expanded radices as coordinate lifts

The recovered modular-certificate database changes the 29/31 boundary. Its
target-one
entries verify exhaustively and use no conventional auxiliary variables:

| modulus | left radix | right radix | zero rows |
|---:|---|---|---:|
| 29 | `(1,1,1,4,7,14)` | `(1,1,1,4,7,14)` | 31 |
| 31 | `(1,1,1,4,8,15)` | `(1,2,2,4,6,15)` | 30 |

Both modulus-29 and modulus-31 radices have one more bit per operand than the
minimal binary width.  Their weights sum to `modulus-1`, so they are bounded
subset-sum covers rather than wrapped encodings.  The extra coordinates have
absorbed the lift that is impossible with one ordinary auxiliary on the fixed
five-bit binary modulus-29 radix.

This suggests a more useful enumeration object: search Boolean coordinate
lifts and solve the radix weights by modular Gaussian elimination.  Given a
candidate code matrix `C`, the requirements

```text
C * left_weights  = residues          (mod n)
C * right_weights = inverse_residues  (mod n)
```

are linear.  A coordinate map made from fixed bits, copies, complements, and
small Boolean gates has a direct nonnegative quadratic penalty.  Coefficient
LP is then replaced by exact modular linear algebra plus exhaustive Boolean
verification.  Arbitrary expanded bases still require a rule for choosing
the coordinate lift; Gaussian elimination solves the weights once that lift
is specified, but does not by itself prove positivity for an unrestricted
dense QUBO.

For a prime target-one relation there is an exact auxiliary-absorption
criterion.  Every selected witness bit is a function of the left residue
`a`, because its only valid partner is `a**-1`; equivalently it is a function
of the right residue.  Append witness columns `H` to an existing residue code
matrix `C` and solve

```text
[C H] * weights = residues (mod p).
```

Zero weights on `H` always reproduce the old radix.  A witness column is a
*genuine* expanded-radix coordinate exactly when its weight is not forced to
zero by every solution of this system.  The particular solution and complete
nullspace returned by Gaussian elimination decide this exactly.
`analyze_prime_radix_lift` implements the test.

If `C` already represents the residue vector, this criterion simplifies
further: an appended column can carry nonzero weight exactly when it lies in
the column span of `C` over `GF(p)`.  A genuinely independent witness column
is forced to weight zero.  Therefore the useful 29/31 phenomenon cannot be
obtained by merely appending a discovered auxiliary to a fixed radix; the
operand representatives and weights must be recoded together.

This also states the limitation precisely.  Relabelling an auxiliary as a
zero-weight operand bit changes no variable count and proves nothing.  The
29/31 constructions are substantive because all of their checked-in expanded
radix weights are nonzero.  For unrestricted integer multiplication an
auxiliary need not be a function of either operand or of the product: the same
operand value and product occur in many valid rows.  Only left-only,
right-only, or product-only witness columns can be absorbed into the
corresponding representation by this argument; genuinely joint carry columns
remain interface state.

### Direct powers of two through 4096

This coordinate view gives a solver-free family.  For `2**r`, `2 <= r <= 6`,
the inverse of an odd binary word is affine in its free Boolean digits modulo
`2**r`.  Finite differences recover the affine coefficients, and at most
`2**(r-1)` sign choices produce a covering right radix.  The QUBO is a sum of
fixed-one and copy/complement penalties.  It regenerates the recovered
modulus-32 and modulus-64 radix sets.

Modulo 128 the first nonlinear inverse term is

```text
64 * (a*b xor a*c xor b*c).
```

The Boolean expression is `majority(a,b,c)`.  Duplicating the weight-64 left
radix coordinate absorbs it, while the majority graph has the direct penalty

```text
a*b + a*c + b*c - 2*z*(a+b+c) + 3*z.
```

Therefore `direct_power_of_two_unit_product_qubo(7)` constructs a new
target-unit modulus-128 QUBO with left radix
`(1,2,4,8,16,32,64,64)`, right radix
`(42,52,56,16,32,64,29)`, and zero conventional auxiliaries.  Exhaustive
verification covers all 32,768 assignments.  Scaling the right radix by any
odd target reuses the same coefficients.

Modulo 256 the nonlinear correction has one additional bit:

```text
z1 = (a xor b) * (c xor d).
```

The graph of `z1` alone is not quadratically exposable; an exact coefficient
LP is infeasible.  It does, however, have a direct two-gate quadratization.
Set `p=a*b`, `q=c*d`, `u=a+b-2*p`, and `v=c+d-2*q`.  Then `u` and `v` are the
two XORs on the AND-gate zero set, and a final Rosenberg penalty enforces
`z1=u*v`.  Twice the two input AND penalties dominates every off-gate value
of the substituted final penalty.

This gives the solver-free construction

```text
modulus = 256
left radix  = (1,2,4,8,16,32,64,128,64,128)
right radix = (86,52,56,16,32,64,128,7)  # target one
original bits = 18
auxiliary bits = 2
maximum absolute coefficient = 7
```

All 1,048,576 lifted assignments have been exhaustively verified.  The direct
generator uses a finite algebraic gate proof and constructs all 128 semantic
witnesses in milliseconds.  As before, scaling the right radix by any odd
target changes only the residue decoder and reuses the QUBO coefficients.

For exponents 9 through 12, directly expanding correction digits is no longer
the cleanest description.  Instead, apply the Boolean-lattice Möbius transform
to the integer-valued function

```text
f(x_1,...,x_(r-1)) = (1 + sum(2**i * x_i))**-1 mod 2**r.
```

This is ordinary finite-difference/Gaussian coefficient recovery.  Before
materializing the monomials, exact substitutions replace every useful cluster

```text
w*(a*b + a*c + b*c - 2*a*b*c)
```

by one weight-`w` majority radix coordinate.  At 12 bits the input directions
are also optimized inside the exact 2-adic family `d_i = 2**i * odd`; their
distinct valuations preserve a bijection on all odd residues.  Each remaining
nonzero multilinear coefficient becomes a left radix weight and its monomial
becomes the corresponding expanded-radix coordinate.  Through 12 bits:

- every nonzero monomial has degree at most three;
- every cubic coordinate has a nonzero quadratic subcoordinate already in
  the radix;
- the nonzero coefficient multiset covers every residue modulo `2**r`.

Consequently every quadratic monomial uses one Rosenberg AND penalty, each
cubic monomial reuses an existing quadratic coordinate in one more AND
penalty, and every substituted cluster uses the direct three-input majority
penalty.  All penalties are nonnegative and the common zero set is exactly the
modular inverse graph.  No SAT, LP, MILP, or conventional auxiliary is used.

The generated sizes are:

| Modulus | Left bits | Right bits | Auxiliaries | Total variables | Max coefficient |
|---:|---:|---:|---:|---:|---:|
| 512 | 13 | 9 | 0 | 22 | 3 |
| 1024 | 16 | 10 | 0 | 26 | 4 |
| 2048 | 27 | 11 | 0 | 38 | 3 |
| 4096 | 31 | 12 | 0 | 43 | 5 |

Generation through modulus 4096 takes less than a second in the reference
implementation.  It verifies every odd semantic residue pair and the exact
gate decomposition algebraically.  Multiplying the binary right radix by any
odd target reuses the identical QUBO coefficients, making this directly
applicable to CRT factoring of odd integers.

The construction is not claimed minimal, and beyond 12 bits higher-degree
inverse monomials eventually appear.  The same monomial-DAG idea can continue
when suitable lower-degree coordinates are present, but the checked-in direct
API deliberately stops at the fully verified 12-bit boundary.

## Reproducible tools

- `sat_qubo.modular_qubo` contains the direct constructions, semantic model,
  complete verifier, basis enumeration, and reference Gurobi synthesizer.
- `scripts/search_fixed_modular_qubo.py` solves and verifies one controlled
  basis pair.
- `scripts/scan_fixed_modular_bases.py` scans independently chosen basis pairs
  and records SAT/UNSAT/timeout status without the old polishing crash.
- `scripts/exhaust_minimal_modular_codebooks.py` exhausts bases modulo the
  target-preserving unit symmetry and applies exact trade separators before an
  LP fallback.
- `scripts/search_modular_codebook_cegar.py` performs resumable codebook/lift
  CEGAR with continuous coefficients and partial Farkas or trade conflicts.
- `scripts/scan_expanded_prime_radices.py` enumerates bounded expanded radices
  and screens symmetric or independently chosen pairs.  For zero-auxiliary
  searches it compiles all cancelling two-cycle pairs and disjoint-direction
  three-cube trades before asking for any coefficient separation.
- `scripts/rank_complement_radices.py` deterministically ranks bounded radices
  by either their weakest/total inverse-pair representative-domain sizes or
  the geometric mean of those sizes.  The latter `geometric` ordering was
  motivated by ordinary multiplication, where it retrospectively selects the
  exact radix with the strongest zero-closure cascade.  Both are cheap
  prefilters for the alternating LP, not feasibility oracles.
- `scripts/rank_quadratic_radices.py` retains a broad representation-ranked
  pool and reranks it by the number and covariance trace of nonconstant
  degree-two spin features in every semantic residue fiber.  It supplies a
  geometrically different shortlist rather than claiming a feasibility proof.
- `scripts/search_complement_modular_qubo.py --alternating-lp` performs the
  continuous representative descent with dual-guided restarts and optional
  lazy global-row separation.

## Alternating continuous codebook exposure

The joint representative-selector MILP was the practical bottleneck at the
first larger primes.  A much smaller alternating formulation avoids every
integer variable.  For a current representative choice it solves a continuous
zero-field Ising LP that minimizes the largest selected-row energy while
rewarding a positive invalid-row margin.  Each inverse-pair group is then
reassigned to its minimum-energy representative.  At a zero-margin fixed
point, LP dual multipliers identify the few representative groups to perturb.

For eight-bit radices the global positivity constraints are generated lazily:
the LP begins with a sparse deterministic sample, adds the most violated rows,
and tests all 32,768 simultaneous-complement orbits before accepting a floating
candidate.  Acceptance then requires ordinary exact coefficient recovery and
an exhaustive verifier over all original-bit assignments.  Thus this is a
heuristic codebook search, but every reported success is an exact certificate.

This method produced two new zero-auxiliary constructions:

| Prime | Variables | Auxiliaries | Coefficients | Max magnitude |
|---:|---:|---:|---:|---:|
| 47 | 14 | 0 | 106 | 366 |
| 53 | 16 | 0 | 137 | 1,906 |

The modulus-47 radix uses seven bits per operand, one more than the six-bit
information-theoretic covering minimum.  At modulus 53, tested seven-bit
radices did not yield a certificate, while an eighth bit supplied enough
duplicate-representation freedom to expose the relation with no conventional
auxiliary.  This is direct evidence
that expanded radix coordinates can absorb auxiliary/codebook freedom, but it
is not yet a general prime construction theorem.

`search_complement_modular_qubo.py --alternating-lp` implements the search.
Its failure or timeout is always reported as unknown; only the subsequently
exactified and exhaustively verified certificates are reported as SAT.
`--lp-backend auto` prefers a persistent Gurobi dual-simplex model when
`gurobipy` and a license are available, and otherwise uses SciPy/HiGHS.  The
Gurobi path retains the LP basis while global counterexample rows are added;
the two solvers can reach different degenerate vertices, so both remain
selectable.  Backend choice affects discovery performance, never the exact
acceptance test.

The complete normalized representative-selector model also has a native
Gurobi sparse-matrix backend.  At modulus 59 with radix
`(1,1,1,3,6,9,15,23)` it contains 605 binary selectors, 120 pair couplings,
and 32,768 complement-quotiented global rows.  A five-minute calibration
returned no incumbent and no proof, so this instance remains unknown.  This
confirms that a stronger generic MILP backend is valuable infrastructure but
does not replace the missing structured-codebook theorem.

The degree-two radix score is deliberately used after, rather than instead
of, the representation-count prefilter.  On the recovered unit-target
certificates it ranks the modulus-59 radix second and the modulus-61 radix
first within a 1,000-candidate pool.  Conversely, the modulus-67 certificate
is still only 1,068th within a 2,000-candidate pool, and the modulus-81
unit-target radix is 223rd within a 1,000-candidate pool.  Thus degree-two
variance is useful for constructing a diverse experimental wave, but it is
not an oracle for whether a common exposed quadratic face exists.  Exact
coefficient recovery and exhaustive verification remain the acceptance
criteria.

A bounded server wave applied this ranking to the missing classes 3 and 9
modulo 81.  It tested twelve new symmetric/asymmetric width-nine pairs with
Gurobi for 900 seconds each.  Every job terminated normally as `timeout`;
every saved diagnostic had soft-zero bound exactly zero and normalized margin
zero up to approximately `4e-13` floating noise.  Consequently no
coefficients were admitted to the catalog.  The checkpoints are retained in
`research_results/fixed_modular_qubo/campaigns/n81_geometry_20260725`.
Repeating longer alternating runs on the same objective is not justified by
this result: the next useful method must exclude the trivial zero-margin face
or construct a discrete exposed codebook directly.

## The seven-bit-prime search history and current frontier

For a bounded width-`w` radix whose weights sum to `p-1`, sorted positive
coverage is equivalent to the gap-free prefix rule.  This makes the radix
space unexpectedly small at the first primes studied in detail:

| prime | width | bounded radices | unordered pairs |
|---:|---:|---:|---:|
| 43 | 7 | 701 | 246,051 |
| 47 | 7 | 819 | 335,790 |

The earlier CEGAR master precompiled 8,070 cancelling two-cycle clauses and
46,402 additional three-cube clauses for the balanced modulus-43 radix
`(1,1,2,3,5,10,20)`.  After those exact Gaussian-moment obstructions, 224
more complete codebooks reached the coefficient oracle; all were infeasible.
This is a much stronger screen than repeatedly rediscovering one four-row
trade, but it is not an impossibility proof for the radix or prime.

Early breadth screens found no target-one construction among:

- ten balanced symmetric and twenty random asymmetric width-seven pairs for
  modulus 43;
- ten balanced symmetric width-seven pairs for modulus 47;
- ten symmetric and twenty random asymmetric six-bit pairs with a two-bit
  lift for modulus 43.

Those screens did not contradict the later modulus-43 and modulus-47 results:
the successful codebooks are residue-dependent choices that the canonical and
short random policies missed.  The current exact zero-auxiliary frontier is
modulus 67: higher-redundancy width-nine searches subsequently solved 59, 61,
and 67.  The remaining larger primes are unknown, not infeasible.  These runs
show that representative multiplicity alone is not a sufficient exposability
criterion; skipping primes remains legitimate for CRT, but no monotone
prime-size construction has yet emerged.

The deterministic symmetric width-seven space for modulus 43 has now been
exhausted.  For every one of the 701 bounded radices, the lexicographically
first, lexicographically last, minimum-Hamming, and maximum-Hamming
representative policies were tested: 2,804 complete codebooks in total.
Exact quadratic trades reject 2,800 of them (2,496 cycle and 304 subcube
obstructions).  The remaining four codebooks have Farkas supports of sizes
25, 26, 26, and 27 and are coefficient-infeasible.  Thus no canonical-policy
symmetric radix works.  This is not an impossibility theorem for arbitrary
residue-dependent codebooks or asymmetric radix pairs.

The four numerical supports were reconstructed as exact rational moment
identities and verified with strictly positive contradictions.  The complete
certificates are stored in
`n43-k1-width7-canonical-policy-farkas-exact.json`; the numerical LP is needed
only to discover their supports, not to trust the exclusion.

The six-bit lift experiment is a direct test of auxiliary absorption.  Adding
one representation coordinate to each operand and removing two shared
auxiliary bits has the same total size at modulus 43 (`7+7` versus `6+6+2`).
The sampled failures show that this conversion is not automatic: a shared
auxiliary may depend jointly on both operands and therefore need not split
into one left-only and one right-only radix coordinate.

The exact bulk trade layer uses no coefficient optimizer.  It is still a
combinatorial codebook search, however.  Gaussian elimination proves moment
equalities and recovers weights after coordinates are selected; it does not
turn the disjunction over representative choices or strict positivity into a
linear system.  Calling the complete construction polynomial-time therefore
still requires the missing structured-codebook lemma stated below.

The CRT payoff is nevertheless correctly scaled.  The product of all primes
through a bound `B` has the following exact binary logarithm:

| prime bound | number of primes | `log2(primorial(B))` | modulus bit length |
|---:|---:|---:|---:|
| 47 | 15 | 59.09 | 60 |
| 100 | 25 | 120.79 | 121 |
| 1,000 | 168 | 1,379.57 | 1,380 |
| 3,000 | 430 | 4,230.50 | 4,231 |

Thus constructions through 1,000 cover a product value of roughly 1,380
bits (or multiplication of two roughly 690-bit factors); through 3,000 they
cover a roughly 4,230-bit product.  Prime powers can increase this coverage
further, provided compact encodings are also available for their additional
gcd target classes.

A twelve-bit radix pair has `2**24 = 16,777,216` lifted assignments.  The
quadratic coefficient vector is still small (301 entries for 24 variables),
but the current dense positivity oracle must not materialize all rows for each
basis.  Reaching that scale therefore requires row generation: solve on the
active exact trades and counterexamples, then use an arithmetic separation
oracle to find a negative or zero invalid row.  Basis enumeration alone is
not the dominant asymptotic issue at that point.

The reference synthesizer is deliberately separate from
`do_get_qubo_ilp_mul_mod_n_eq_k`; integration into CRT factoring should happen
only after the paired-basis contract and certificate format stabilize.

## The exact Gaussian boundary for odd primes

For a proposed Boolean coordinate codebook `C`, radix recovery really is a
prime-field linear problem:

```text
C * weights = semantic_residues  (mod p).
```

`solve_prime_modular_linear_system` performs exact reduced-row Gaussian
elimination and returns both a particular solution and the complete modular
nullspace.  `recover_prime_radix_weights` applies it directly to a residue
codebook.  No numerical optimizer is involved.

Applied to the recovered target-one witnesses, it reconstructs both stored
radices exactly:

| prime | coordinate widths | left rank | right rank | radix nullity |
|---:|---:|---:|---:|---:|
| 29 | 6+6 | 6 | 6 | 0+0 |
| 31 | 6+6 | 6 | 6 | 0+0 |
| 37 | 6+6 | 6 | 6 | 0+0 |
| 41 | 6+6 | 6 | 6 | 0+0 |

The zero nullities are revealing.  Once these particular Boolean codewords
are supplied, their radix weights are unique modulo the prime.  Gaussian
elimination is not silently choosing among many possible expanded radices.
The difficult information is already in the codeword rows.

A successful radix alone does not provide those rows.  The number of ways to
choose one left and one right representation of every nonzero residue is:

| prime | fixed-radix codebooks | log2(codebooks) |
|---:|---:|---:|
| 29 | 118,593,292,086,517,824 | 56.719 |
| 31 | 74,037,208,411,275,264 | 56.039 |
| 37 | 4,503,599,627,370,496 | 52.000 |
| 41 | 9,895,604,649,984 | 43.170 |

This is a disjunction of quadratic cones: one cone for every selected
codebook.  Within one cone, zero-moment equations are Gaussian and coefficient
separation is a system of linear inequalities.  Choosing the cone is discrete.
Strict positivity is also an inequality property and cannot be inferred from
row reduction alone.

Several candidate ways of removing this discrete layer were falsified on the
checked-in certificates:

- the odd-prime zero sets are not common zeros of affine forms after using
  `x_i**2 = x_i` (the hidden affine sum-of-squares explanation fails);
- the selected duplicates at 29/31 are not generated by one linear ranking of
  the representations;
- affine multiplicative-log coordinates and bounded-degree inverse features
  do not reproduce the frontier codebooks;
- deterministic modular-hash representative rules fail even for the known
  modulus-29 radix;
- simply inheriting the modulus-41 coordinate policy into a seven-bit
  modulus-43 cover gives an infeasible fixed codebook.

These failures do not prove that a uniform arithmetic codebook is impossible.
They do show that the table by itself does **not** imply a polynomial-time
pure-Gaussian construction.  Such a result now has a precise missing lemma:

> Give, for every prime `p`, a polynomial-time formula for a compact Boolean
> coordinate map whose selected inverse pairs are exposed by a nonnegative
> quadratic function.

Once that lemma exists, radix recovery is already solved by Gaussian
elimination and QUBO coefficient recovery from the exposed codebook is already
solver-free.  Until then, claims of a general minimal construction would be
premature.

## Joint affine inverse cubes

The structured joint-codebook generator no longer chooses one representative
of each residue pair independently.  It searches affine Boolean cubes

```text
L(x) = a + sum(d_i x_i) mod p
R(y) = b + sum(e_i y_i) mod p
```

whose complete residue multisets satisfy

```text
multiset(R) = multiset(inverse(L)).
```

Equal multiplicities give a word permutation pairing every cube vertex with
its inverse.  For prime 43 the generator finds, without SAT or LP,

```text
L(x) = 1  + subset_sum(1, 2, 4, 4, 11, 19)
R(y) = 10 + subset_sum(10, 20, 40, 40, 24, 18) mod 43.
```

Both cubes have 64 vertices, cover all 42 nonzero residues, and have matching
inverse multiplicities.  This crosses the previous modulus-43 codebook
frontier in milliseconds.

The right-cube search can be made much stronger than basis enumeration.  A
cyclic histogram of an affine cube factors as

```text
delta_offset * product(delta_0 + delta_direction_i).
```

For odd prime `p`, removing a proposed direction `d` solves the unique cyclic
linear recurrence

```text
H[r] = G[r] + G[r-d],
2 G[r] = sum((-1)^j H[r-j*d], j=0..p-1).
```

Only nonnegative integral quotients can be further factors.  The exact
group-ring factorizer therefore covers every right affine cube for a proposed
left cube, with no numerical optimizer.  `factor_affine_cube_histogram` and
`find_factored_affine_inverse_codebook` implement this construction.

The scan through prime 127 finds affine inverse cubes at

```text
3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 43, 53, 61, 67, 127.
```

It exhausts the bounded-left/arbitrary-right affine family without a match at

```text
41, 47, 59, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113.
```

Those negative results are family-specific, not general QUBO lower bounds.
For prime 43, increasing the bounded affine cube from six through twelve free
coordinates also gives no affine inverse partner.

Finding an inverse cube is only the codebook stage.  The CRT-compatible radix
keeps the affine offset as a genuine leading coordinate: fixing it to one
selects the nonzero affine face, while allowing zero makes the full subset-sum
radix cover residue zero as required by `mod_n_qubo`.  It cannot simply be
substituted away without losing the full residue interface.

Exact quadratic-exposure checks now give the following sharper boundary:

- the generated modulus-29 family is UNSAT after 56 precompiled trade clauses
  and four exact rational Farkas clauses;
- the generated modulus-31 family is UNSAT after eight precompiled trade
  clauses and two exact rational Farkas clauses;
- the modulus-67 family survives 8,784 precompiled exact trades but remains
  open after 20 exact rational Farkas clauses.

These are statements about the particular factored affine radices, not all
expanded radices.  In particular they do not contradict the separate known
29/31 zero-auxiliary constructions in the recovered table.

`search_factored_affine_qubo.py` performs this exposure search resumably.  Its
master is a dependency-free finite-domain nogood solver: each inverse residue
pair is one small-domain variable, exact trades and Farkas supports are
forbidden partial assignments, and unit propagation replaces the much slower
generic MILP representative master.  Every dynamic clause is stored together
with an exact rational moment certificate.

The minimal prime-43 cube has 20 residues represented once and 22 represented
twice.  Its `2**22` word permutations can be exhausted directly by Gray-code
updates of packed algebraic normal forms.  The exact optimum has maximum ANF
degree 4, 50 distinct nonlinear monomials, and 160 total ANF terms; no affine,
quadratic, or cubic permutation exists inside that pairing family.

More importantly, inverse-multiset matching is not itself quadratic exposure.
The 20 singleton fibers force an exact four-row two-cycle trade.  Therefore
all `2**44` ways of choosing the left and right representatives inside this
minimal affine family are zero-auxiliary impossible.  The explicit moment
certificate is checked in as
`n43-affine-inverse-cube-zero-aux-obstruction.json`.  This converts the old
timeout into a small algebraic boundary: the next construction must expose a
nonlinear permutation, leave the affine-cube family, or use a genuine lift.

## Multiplicative-exponent coordinate theorem

If arbitrary semantic residue codewords are permitted, every odd prime and
every nonzero target have an immediate minimum-width zero-auxiliary QUBO.
Choose a primitive root `g`, write `target = g**t`, and encode every exponent
`E in 0..p-2` with a bounded binary basis.  Decode

```text
left(E)  = g**E mod p
right(E) = g**(t-E) mod p.
```

Then the complete fixed-product relation is exactly

```text
Q = (E_left - E_right)**2.
```

This uses `ceil(log2(p-1))` bits per operand, no auxiliaries, and direct
integer coefficients.  The QUBO coefficients are the same for every nonzero
target; only the right decoder changes.
`direct_prime_exponent_modular_multiplication_qubo` implements and verifies
the theorem.  It scales immediately past 12-bit primes.

This is not yet a drop-in replacement for `get_crt_factoring_qubo`.  That code
ties each local residue word to shared global integer bits through an *affine
subset-sum residue radix*.  Discrete-log coordinates decode the residue
nonlinearly.  Converting the shared binary integer residue to its discrete log
would require a new exact interface and can reintroduce the complexity that
the exponent QUBO removes.  Thus the theorem completely solves the modular
relation in the arbitrary-codebook model while isolating the remaining CRT
integration problem: a compact QUBO map between additive residue bits and
multiplicative exponent bits.

There is a closely related power-of-two observation, but it has the same
interface boundary.  For `x >= 3`, the odd unit group is not cyclic:

```text
(Z / 2**x Z)^* = C2 x C_(2**(x-2)).
```

Every odd unit has a unique representation `(-1)**s * 5**E`.  Fixed-target
unit multiplication therefore reduces to one sign XOR and one cyclic exponent
sum, which has a direct quadratic residual with one carry bit.  This does not
by itself factor an integer: even when `2**x > N`, modular pairs may satisfy
`a*b = N + t*2**x`, and the decoded residues range almost to `2**x`.  Enforcing
the ordinary integer bounds on `a` and `b` is nonlinear in `(s,E)`.  Thus the
power-of-two exponent coordinate also needs a compact range/additive interface
before it can replace CRT factoring.

## Complement-normalized expanded radices

The recovered target-one table contains a second, CRT-compatible structure
that is absent from the multiplicative-exponent construction.  At moduli 23,
25, 27, 37, and 41, both positive subset-sum radices add to the modulus and
the chosen witnesses are closed under simultaneous bit complement.  More
generally, if ``sum(basis)`` is any multiple of ``n``, complementing a radix
word negates its residue modulo ``n``.  Hence

```text
(a, a^-1) -> (-a, -a^-1)
```

preserves the target-one relation.  The corresponding QUBOs are invariant
under simultaneous complement.  In spin coordinates they have no fields:

```text
Q(s) = C + sum(J[i,j] * s[i] * s[j]).
```

This symmetry gives a lossless normalization, not a coefficient heuristic.
Because ``Q`` is nonnegative on the Boolean cube, ``C`` is its hypercube
average and every ``J[i,j]`` is a degree-two Fourier coefficient.  Therefore

```text
C > 0 and abs(J[i,j]) <= C.
```

Dividing by ``C`` fixes the constant to one and every coupling to ``[-1,1]``.
The only continuous objective left is to maximize the common positive margin
on invalid rows.  Simultaneous complement also halves the truth-table rows.
Thus coefficient-bound tuning is eliminated completely.

`scripts/search_complement_modular_qubo.py --normalized-joint-milp` implements
this formulation.  It jointly chooses one representative in each inverse
residue orbit and the normalized spin couplings.  Once the representatives
are fixed, an ordinary unbounded coefficient LP is rationally reconstructed
and exhaustively verified.  Gaussian elimination determines the coefficient
nullspace for a fixed codebook, but the joint representative choice remains
discrete; the current result is not yet a polynomial-time construction.

The scalable scan path is
`scripts/scan_fixed_modular_bases.py --discovery-first`.  It deliberately
separates three priorities:

1. stream and rank gap-free complement radices while retaining only a bounded
   candidate set in memory;
2. optionally reject a radix pair only when the continuous selector
   relaxation proves zero normalized margin;
3. run the exact normalized MILP, recover any integer coefficients, and
   exhaustively verify them.

The LP prefilter is one-sided: passing it proves nothing, while failing it
rigorously excludes that radix pair.  No coefficient bound appears in either
the relaxation or exact discovery model.  Coefficient polishing is a later
operation and cannot displace a certificate with fewer auxiliaries in cache
regeneration.

With `--maximum-auxiliary-bits 1`, the scan first runs the stronger
complement-quotiented zero-auxiliary decision model.  Only after that fails
does it run the general full-spin normalized MILP with one auxiliary.  The
same hypercube-average/Fourier bound applies with fields and auxiliary
couplings included, so this second stage is also coefficient-bound-free.
Trying auxiliary widths in increasing order is the exact lexicographic
variable objective; coefficient magnitude is not optimized during discovery.
The general model starts with a bounded row set and exhaustively separates all
Boolean rows after each solve.  Violations are added in batches until none
remain.  This constraint-generation form is exact at termination and avoids
materializing every global Gurobi constraint at once.

This complement family applies to unit and nonunit targets alike, including
the missing target 3 and 9 classes modulo 81.  It is not an exhaustive model
for every useful radix.  In particular, the known asymmetric modulus-128
certificate does not have zero radix sums modulo 128 and therefore requires a
different symmetry or a general witness-selection search.

The modular-square CRT path now derives its usable pairwise-coprime
prime-power moduli from verified square-cache entries instead of maintaining a
separate hard-coded list.  Therefore a newly verified square relation at a
larger prime power is picked up automatically.  This is infrastructure rather
than a square-pattern theorem: discovering compact square codebooks remains a
separate search problem.

## Versioned modular certificate database

The live cache is packaged as
`sat_qubo/data/qubo_mod_n_eq_k.json`. It is data rather than executable Python:
records explicitly name the modulus, relation (`fixed_product` or `square`),
target, input/output radices, complete zero minterms, QUBO coefficients, and
auxiliary-one sets. The loader validates a format name and schema version and
rejects duplicate keys.

The active database is an **atomic leaf catalog**: it stores primes and prime
powers only.  A modulus with at least two distinct prime factors is not a new
leaf-search problem.  `compose_crt_cache_entry` factors it into pairwise-
coprime prime powers, CRT-lifts the operand/output radices, and adds the
disjoint component QUBOs.  This is exact, solver-free, and preserves each
physical component coefficient (only constants add).  It supports unit and
nonunit fixed targets as well as the square relation.  The reversible
migration archive and its exhaustive 93/93 reconstruction audit are in
`research_results/composite_modular_qubo_archive`.

This composite ``superleaf`` is a storage and compilation theorem, not a new
modular-reduction bound.  If `m_i` are the prime-power factors, `E_i` their
CRT idempotents, and `L_ij` an atomic radix, the composed radix has weights
`E_i*L_ij (mod M)`.  Consequently its adapter

```text
x - sum(i,j) E_i*L_ij*z_ij + M*q = 0
```

is exactly the existing flat CRT reconstruction equality after substituting
`r_i=sum_j L_ij*z_ij`; multiples of `M` are absorbed into `q`.  The composed
QUBO is block-diagonal and has the sum of the atomic variable counts.  It
therefore preserves physical leaf coefficients and removes redundant
catalog/search work, but it neither compresses the residue interface nor
improves the established `O(n log n)` bounded-coefficient construction.

`scripts/generate_qubo_mod_cache.py` deterministically rebuilds the JSON from
the recovered baseline and every self-identifying successful complement
certificate in `research_results/fixed_modular_qubo`. There is no second
filename allow-list to update when a new exact result is added. It also adds
the solver-free target-zero formula for every prime with a cached radix pair,
while retaining a strict lexicographic replacement order:

```text
total variables, maximum coefficient magnitude, nonzero coefficients,
coefficient L1 norm, auxiliary count, operand imbalance
```

Any exhaustively verified result whose total-variable count is at most three
times the modulus bit width is admitted immediately.  A later result replaces
it exactly when this tuple improves.  Counting auxiliaries in both the score
and density gate prevents a construction from hiding size outside its radix.

Every cache save also regenerates
`sat_qubo/data/qubo_mod_n_eq_k.txt`. This is a deterministic one-line-per-entry
inventory containing `n`, `k` (or `square`), both radices, original-variable
count, auxiliary count, and maximum coefficient magnitude. The JSON remains
the source of truth; the text file is deliberately compact enough to audit by
eye and is tested byte-for-byte against a fresh regeneration.

`scripts/audit_modular_qubo_cache.py --limit 128` reports the current search
frontier. At this revision the database contains 102 entries: 85 fixed-product
classes and 17 square relations. The immediate high-value gaps are:

- unit-product primes 71 through 127;
- square relations at primes 29 and above;
- normalized classes 3 and 9 modulo 81;
- intermediate power-of-two classes 2, 4, 8, and 16 modulo 128.  Classes 32
  and 64 are now cached; cheap wide on-demand formulae stay out of the static
  database unless their complete raw witness tables are genuinely useful.

The machine-readable frontier is stored in
`research_results/fixed_modular_qubo/cache_gap_report_128.json`.

The normalized formulation independently rediscovers the known width-six
prime-37 family.  More importantly, it crosses the previous target-one table
frontier:

```text
p = 43, k = 1
left basis  = right basis = (1, 1, 2, 3, 5, 10, 21)
radix bits per operand = 7
QUBO auxiliaries = 0
```

The exact integer certificate has 106 coefficients, maximum absolute
coefficient 835, and is verified over all ``2**14`` original-bit rows.  It is
stored in `n43-k1-width7-complement-normalized.json`.  This is the first
verified unit-target prime beyond 41 in the recovered table and directly
confirms that one expanded radix coordinate can absorb freedom that was not
available at minimum width.

## Modular-square radix discovery

Variable-output squaring is now represented by
`ExistentialModularSquareProblem`.  Its input radix must cover every residue,
whereas its output radix only has to cover the quadratic residues.  The same
coefficient-bound-free normalized Gurobi model and exhaustive verifier used
for fixed products operate on this relation.  Successful square scan records
are independently verified and imported into the versioned JSON cache by
`scripts/generate_qubo_mod_cache.py`.

`scripts/scan_modular_square_bases.py` separates radix enumeration from the
harder existential codebook choice.  It:

1. enumerates input and output covers with `find_valid_bases`;
2. prioritizes the empirically and arithmetically important complete input
   family whose weights sum to `n-1`;
3. quotients the exact square symmetry
   `(input, output) -> (u*input, u**2*output)`;
4. tries alternating continuous witness selection, deterministic fixed
   codebooks, a bounded integer discovery model, and finally the
   coefficient-bound-free selector MILP;
5. integerizes and exhaustively verifies every reported certificate.

The known square entries at moduli 23, 25, 27, and 32 all have input-radix
sum `n-1`; this is why a generic ranking that maximizes wrapped duplicate
representations is inappropriate for squares.  The recovered modulus-29
fixed-product radix `(1,1,1,4,7,14)` is consequently retained near the front
of the six-bit square scan.

The current bounded modulus-29 calibration produced the following negative
and unresolved evidence, not a claimed global impossibility result:

- 697 symmetry-distinct pairs from the 32 highest-ranked five-input,
  five-output radices were each proved infeasible at zero auxiliaries;
- the six-input/five-output normalized selector models reached their per-pair
  time limits;
- the explicit six-input/six-output pair using
  `(1,1,1,4,7,14)` reached a 60-second normalized-MILP limit after a
  30-second alternating-LP phase;
- with that same six-bit input fixed, a focused pass over the 16 strongest
  five-bit output covers proved 14 infeasible and left two unresolved at
  their five-second exact-MILP limits.

These runs are stored as `square-n29-*.json`.  They show that basis
enumeration itself is now inexpensive; representative selection is the
remaining combinatorial frontier.

The integrated carry/output Gurobi model subsequently closed both formerly
timed-out pairs with output radices `(5,11,22,24,25)` and
`(4,5,7,18,24)`: unrestricted zero-auxiliary controls proved them infeasible
in about 49 and 33 seconds respectively. The third radix
`(10,12,13,24,28)` is proved infeasible in the carry-cost-62,
six-output-exception family, but its unrestricted status remains open. These
are pair-specific exact results, not evidence that modulus 29 itself requires
an auxiliary or a wider radix.

For that frontier,
`scripts/search_modular_square_codebook_cegar.py` provides a resumable exact
CEGAR search.  Its Boolean master selects one raw representative per square
semantic, while an unbounded coefficient LP either returns a QUBO or an exact
Farkas support that becomes a learned nogood.  A 60-second calibration on the
known modulus-23 square learned 100 verified nogoods (some involving only
three or four choices) and checkpointed them, demonstrating useful progress
without relying on a coefficient bound.

The fixed-product modulus-59 width-nine complement radix was also retried
with a fresh seed for 180 seconds.  It reached zero soft witness energy but
zero invalid-row margin and timed out; no cache entry was added.  This result
is preserved in
`n59-k1-width9-complement-alternating-seed17.json` so future multistarts do
not silently repeat the same trajectory.

A subsequent high-volume multistart crossed that frontier at three primes.
The independently exhaustive-verified zero-auxiliary certificates are:

```text
n=59, k=1, L=R=(1,1,1,1,1,4,7,15,28), vars=18, max|Q|=758
n=61, k=1, L=R=(1,1,1,1,1,4,8,15,29), vars=18, max|Q|=4180
n=67, k=1, L=R=(1,1,1,3,3,8,11,17,22), vars=18, max|Q|=173
```

All three use at most three total variables per modulus bit and therefore
pass the catalog density gate.  Their solver-free target-zero companions are
also generated, bringing the cache to the counts reported above.

### SAT/LP hybrid and the proper role of Gurobi

A small-auxiliary normalized campaign subsequently closed the first missing
intermediate class at modulus 128:

```text
n=128, k=32
L=R=(1,2,4,8,16,32,64)
original variables=14, auxiliaries=3, total variables=17
max|Q|=15, nonzero coefficients=85
```

The three auxiliary bits encode the six possible left 2-adic valuation
layers. Constraint generation found a positive-margin codebook in two
iterations, integerized its coefficients, and exhaustively verified all
`2**17` lifted rows. The certificate is stored in
`n128-k32-width7-aux3-valuation.json` and is automatically imported into both
the JSON catalog and its generated text inventory.

This campaign also fixed two synthesis/integration defects:

- standalone `search_fixed_modular_qubo.py` results are now independently
  verified and imported by the cache generator;
- normalized exactification preserves the selected auxiliary color for every
  semantic witness, then falls back to a fixed-codebook integer model if
  rational reconstruction is numerically inadequate.

Safe auxiliary hypercube symmetry breaking, an early positive-margin stop,
and optional p-adic color sharing reduce the selector MILP substantially.
The structured searches are explicit discovery families, so their negative
results are scoped: zero auxiliaries are impossible for the ordinary 14-bit
binary radix at all missing modulus-128 classes; valuation-only colorings are
infeasible with one auxiliary for class 2 and two auxiliaries for classes 4
and 8; a two-auxiliary affine valuation/unit family is infeasible for class
32. These statements do not exclude other radices or richer auxiliary
colorings.

The complete bounded campaign is archived under
`campaigns/small_aux_20260725/`: 23 checkpoints comprising 15 exact
restricted-family infeasibility results, four numerical failures rejected by
the exhaustive verifier, three timeouts, and the one verified class-32
certificate. In particular, the richer 17-variable and 18-variable class-16
state-color searches timed out, while the two- and three-auxiliary
modulus-81/class-9 candidates failed exact separation and its 19-variable
fixed-state construction timed out. They remain unresolved outside the
explicitly recorded search families.

The joint normalized Gurobi MILP still presents one binary choice for nearly
every valid raw representative.  It is consequently too close to the direct
ILP formulation: normalization removes an arbitrary coefficient bound but
does not remove the discrete codebook search.

The square CEGAR path now has a genuinely different architecture:

- a persistent CaDiCaL master, accessed through PySAT, owns the exactly-one
  representative choices and retains both explicit Farkas nogoods and
  internally learned CDCL clauses across iterations;
- a persistent Gurobi dual-simplex model owns only the normalized continuous
  QUBO coefficients and invalid-row margin;
- the Gurobi model keeps all global inequalities in memory, changes only the
  selected zero-row bounds, and exposes a dual support when the best margin
  is zero;
- every numerical dual support is confirmed by the exact rational SciPy
  oracle before it can become a SAT clause.

Thus Gurobi remains valuable, but as a warm-started linear-arithmetic theory
oracle rather than as the monolithic combinatorial solver.  CP-SAT is also a
natural candidate for the finite-domain master, but its integer-only
arithmetic would require a coefficient bound if used for the QUBO theory.
An SMT solver can combine Boolean disjunctions with exact linear rational
arithmetic, but it still sees the same large representative disjunction unless
the square structure is factored first.

Two optional square-specific factorizations are now available:

- `--max-output-exceptions E` selects one preferred raw output word for each
  quadratic residue, with at most `E` roots allowed to use another word;
- `--max-non-gray-transitions G` asks consecutive input residues to follow a
  one-bit weighted Gray walk, with at most `G` exceptional transitions.
- `--max-input-carry-cost C` constructs the actual layered radix carry graph
  and bounds the sum of Hamming edge weights along residues `0,1,...,n-1`.
  Input-word variables are shared across all output aliases, so this encoding
  scales with the carry graph rather than with the complete witness rows.

These restrictions are not guesses about correctness: they are explicit
search families with adjustable budgets.  The known certificates require
output-exception budgets 2, 2, 3, and 6 at moduli 23, 25, 27, and 32.  Their
non-cyclic input carry costs are 40, 52, 58, and 60; the corresponding
carry-graph minima are 38, 42, 46, and 56. The carry bound therefore captures
graded structure that a Gray/non-Gray counter discards while retaining every
known certificate.

The carry and output-sharing constraints are implemented in both the
persistent SAT master and the normalized Gurobi MILP. The latter is no longer
the original unstructured selector model: Gurobi branches jointly over shared
input words, carry edges, output words, exception roots, and QUBO coefficients.
A bounded modulus-23 CEGAR calibration with the exact known budgets learned
365 exhaustively confirmed theory clauses in 180 seconds but did not
rediscover the certificate; its checkpoint is resumable. Numerical Gurobi
incumbents are never accepted directly: their selected fixed codebook is
re-solved as a continuous LP, integerized, and admitted only after exhaustive
verification.

### High-memory discovery wave

`scripts/run_remote_discovery_wave.py` is the reproducible large-server
campaign for the next compact frontier. It uses six concurrent workers with
four Gurobi threads and an 8 GiB soft limit per job, so even the pessimistic
aggregate remains below 25% of the 128 logical CPUs and below 20% of the
251 GiB server memory. Jobs are deliberately ordered by evidence:

1. rerun the two modulus-81/class-3 zero-auxiliary radix pairs that previously
   reached positive normalized margin;
2. retry modulus-81/class-9 with two valuation colors and three
   valuation/unit colors;
3. search one auxiliary for modulus-128/class-2 and three/four structured
   auxiliaries for class 16;
4. search compact one- and two-auxiliary modulus-29 squares;
5. run fresh-seed complement searches at primes 71, 73, 79, and 83.

The normalized result now retains `candidate_zero_witnesses` whenever the
floating incumbent cannot be exactified. The standalone fixed-product and
square drivers also expose independent solver seeds and a configurable
fixed-codebook recovery timeout. Consequently a positive-margin discrete
codebook is a reusable research artifact even if its first coefficient solve
is numerically inadequate; it is no longer discarded as happened in the
first modulus-81 campaign.

`scripts/exactify_fixed_modular_candidate.py` reloads such a codebook without
repeating representative discovery and tries successively larger integer
coefficient bounds. During a remote wave,
`scripts/watch_fixed_modular_candidates.py` polls the result directory and
starts this exactifier automatically for every coefficient-free retained
candidate.

An additional bounded modulus-37 square scan enumerates up to 100,000
gap-free radices on each side, ranks the retained 16-by-16 pair set, and tests
the leading eight pairs with one auxiliary. Immediate fresh-seed prime-71 and
prime-73 workers run alongside the main queue. All live outputs and logs are
kept under `research_results/fixed_modular_qubo/discovery_wave/`; only
independently exhaustive-verified certificates are eligible for catalog
promotion.

#### 2026-07-26 overnight expansion

`scripts/run_remote_overnight_wave.py` adds a structurally diverse second
queue: unrestricted and redundant-radix modulus-81 searches, unrestricted
small-auxiliary classes 2/4/8/16 at modulus 128, alternate modulus-29 and
modulus-37 square pairs, fresh complement walks through primes 79--113, and
direct normalized prime-71/73 models. Priority 81/128/square jobs are
submitted before the broader prime-radix ranking so enumeration cannot leave
the server idle.

The first exact completion proves that the ordinary seven-bit binary radix is
zero-auxiliary UNSAT for `n=81,k=3`. This closes only that radix family; the
redundant nine-bit radices and one-auxiliary models remain active.

With the pre-existing `unitaries.py` workload included, the expanded campaign
measured 112.3 occupied logical cores out of 128 and a load average of 114.5,
approximately the requested 90% overnight utilization. The QUBO searches
accounted for 56.6 cores. Total memory use was only 34 GiB with 216 GiB still
available, so CPU rather than memory remained the binding resource.

#### 2026-07-26 exact audit and focused round

The completed discovery wave added **no verified catalog entry**. Its 43
records comprised 24 timeouts, six restricted-family UNSAT results, five
numerical failures, and eight exhausted searches. Five retained
positive-margin incumbents were independently exactified at coefficient
bounds `2**16`, `2**20`, and `2**24`; all five fixed codebooks were
infeasible. This includes the apparent `n=81,k=3`, `n=128,k=2`, and
modulus-29-square candidates. They were numerical ghosts rather than
certificates and were not promoted.

The exact SAT/Gurobi CEGAR pilot is archived in
`campaigns/exact_cegar_pilot_20260726/`. Selected 15-minute rates were:

| lane | learned clauses | result |
|---|---:|---|
| square 29, one auxiliary | 7,926 | timeout |
| square 29, one auxiliary, carry/output factoring | 7,170 | timeout |
| square 29, two auxiliaries | 3,726 | timeout |
| square 37, one auxiliary | 3,671 | timeout |
| `n=128,k=2`, one auxiliary | 560 | timeout |
| `n=81,k=9`, two auxiliaries | 224 | timeout |
| prime 71, width eight, exact complement quotient | 72 | timeout |
| prime 71, width nine, exact complement quotient | 7 | timeout |

The pilot identified three distinct bottlenecks:

1. alternating soft-zero LP repeatedly terminates at zero-margin fixed points
   and learns nothing, so it is no longer used at the hard frontier;
2. eager compilation of all local cycle/subcube trades is counterproductive:
   width eight generated 410,336 clauses and width nine generated 990,384
   pair-cycle clauses before completing its local compilation;
3. rebuilding the complement master and recomputing a full rational Farkas
   ray on every iteration dominates Gurobi's actual LP time.

The complement search now uses a persistent PySAT master and a persistent
Gurobi theory model. Global truth-table inequalities are separated lazily:
the model begins with evenly spaced rows, scans the complete quotient
vectorially, and adds only violated rows. Every discovered SAT certificate is
still integerized and exhaustively verified. The discovery mode may learn
intermediate Gurobi-dual clauses heuristically, but periodically audits one
with the full rational Farkas reconstruction; therefore a heuristic path can
lose completeness but can never create a false catalog entry. Pure exact
operation remains the default with `--exact-certificate-every 1`.

On prime 71, the hybrid setting
`--shrink-farkas-every 10 --exact-certificate-every 10` learned 59 conflicts
in four minutes, versus 72 fully reconstructed conflicts in fifteen minutes.
Five sampled conflicts were exact-rationally certified, including a
four-literal clause. This is approximately a threefold useful-throughput
improvement without weakening admission to the catalog.

`scripts/run_remote_focused_discovery_round.py` implements the resulting
six-hour campaign. Its 32 bounded lanes cover:

- the two highest-flexibility width-nine radices at primes 71, 73, 79, and 83;
- resumed one/two-auxiliary squares at 29 and one-auxiliary squares at 37,
  including the carry-62/output-exception-6 family;
- compact missing classes at 81 and 128, giving the binary power-of-two
  classes one more auxiliary bit than the failed valuation minimum.

The initial server envelope was load 82 on 128 logical CPUs and 52 GiB used
with 199 GiB available. Two width-19 `n=81,k=3` lanes hit their 8 GiB
per-process soft limit and were replaced by two 15-variable binary-radix,
one-auxiliary lanes. Gurobi memory-limit status is now treated as a clean
timeout rather than a fatal unknown status. The persistent SAT master's phase
selection is also now a stable function of the requested seed and semantic
group; ten initially redundant cloned-checkpoint lanes were recycled from
their accumulated clauses with genuinely different phase trajectories.
Complement search runs now materialize only one row from each simultaneous
bit-complement orbit. The omitted row has exactly the same pair-spin features
and validity label, so this is an exact quotient that halves prime-search
truth-table storage and initialization work.
`scripts/watch_focused_catalog_results.py` monitors the recycled lanes; a
verified SAT checkpoint is copied into the top-level research inputs and
immediately regenerates both catalog views.

#### Mid-round breadth pivot

After 2 hours 45 minutes the focused round still had no verified SAT result.
This was enough runtime to reject further concentration on the same
geometries:

- the modulus-29 one-auxiliary square lanes had accumulated roughly
  24,000--25,500 clauses each;
- the modulus-37 one-auxiliary lanes had accumulated roughly 8,200--8,700;
- the compact 81/128 lanes were progressing more slowly but remained
  resumable;
- width-nine prime lanes had learned only 25--100 conflicts despite consuming
  a core each.

The complement solver now checks exact invalid re-pairing cycles and
disjoint-direction subcube trades before invoking its LP theory. On a
two-minute prime-71 calibration this supplied six exact trade clauses, but
the remaining Gurobi candidates still cost about 15 seconds each. Reducing
the separated LP from batches of 256 rows to batches of 16 did not improve
the completed-candidate rate. Consequently further Gurobi parameter tuning
was rejected as the primary strategy.

`scripts/run_remote_breadth_pivot.py` rotates sixteen redundant lanes into
genuinely new compact geometries:

- eight width-ten target-one prime radices, four each at 71 and 73;
- two previously unresolved modulus-29 square pairs;
- six previously scanned but not exact-CEGAR-searched modulus-37 square
  pairs.

Width ten remains inside the catalog gate: 20 original variables for a
seven-bit modulus gives density `20/7 < 3`. Its weakest inverse-fiber domain
is 36 rather than 16 for the best width-nine radices, providing substantially
more coordinate-lift freedom. The pivot initially measured load 111--113 on
128 logical CPUs and 58 GiB memory use with 193 GiB available.

#### Clause-CEGAR audit and native-indicator pivot

The completed focused and breadth lanes added **no verified entry**. The
focused modulus-29 square lanes reached 16,920--50,851 clauses, the
modulus-37 lane reached 15,200, and the compact 81/128 lanes learned only
40--558 large clauses before timeout. All eight width-ten prime lanes timed
out before completing even one exact candidate. Four manually resumed
modulus-128 lanes likewise remained at only 59--229 clauses after roughly
five and three-quarter hours. This rejects clause-at-a-time representative
CEGAR as the main frontier engine.

An exact structural screen now precedes any solver campaign.
`scripts/rank_prime_mobius_radices.py` enumerates every gap-free bounded
affine radix, computes the unique inverse Möbius support, and exactly counts
any extra monomial closure needed by chained AND gates. The complete
minimum-width results are:

| prime | bases | minimum inverse support | minimum direct variables |
|---:|---:|---:|---:|
| 59 | 6 | 61 | 68 |
| 61 | 4 | 62 | 69 |
| 67 | 943 | 116 | 124 |
| 71 | 858 | 117 | 125 |
| 73 | 812 | 119 | 127 |

Thus raw affine inverse Möbius exposure is decisively too dense for the
catalog, including at primes for which a compact QUBO is already known. It
remains a constructive upper bound, but is no longer a discovery priority.
The compact result is stored in
`research_results/fixed_modular_qubo/prime_mobius_radix_ranking.json`.

The joint complement MILP had a different, repairable defect. A selected
zero witness was imposed through the rigorous but very loose normalized
big-M `pair_count + 1`; additionally the model attempted to optimize the
margin after any positive margin was already sufficient. The Gurobi route
now uses native indicator equalities and stops at normalized margin `1e-4`.
As a calibration, it regenerated the known modulus-43 entry and its exact
fixed-codebook recovery passed exhaustive verification. Three tested
modulus-71/73 radix pairs were then proved zero-margin/infeasible in about
two minutes each, rather than yielding only a few CEGAR clauses.

`scripts/run_indicator_modular_frontier.py` turns this into a bounded,
reproducible sweep. It mixes representation-ranked, degree-two-geometry
ranked, and seeded uniform width-eight radices; tests both symmetric and
adjacent asymmetric pairs; and stores an atomic manifest, log, and
independently verifiable checkpoint for every job. The first 71/73 campaign
uses 20 workers and a 30-minute per-candidate limit, keeping the aggregate
below the authorized CPU and memory envelope. Only exact fixed-codebook
recovery followed by exhaustive verification has `status="sat"` and is
eligible for catalog promotion.

The first broad audit tightened the per-candidate limit to ten minutes after
a small number of difficult radices occupied all workers. Terminal SAT/UNSAT
checkpoints are now skipped on restart, so timeout-policy changes preserve
completed work. Across the initial width-eight prime and width-nine composite
sweeps, 204 radix pairs were proved zero-margin/infeasible and nine timed out;
none produced a certificate. In detail, all 24 ranked pairs were excluded for
each of `n=81,k=3`, `n=81,k=9`, `n=128,k=2`, `n=128,k=4`, and
`n=128,k=8`, and `n=128,k=16`.

This is useful negative evidence but not a catalog advance. The campaign
therefore broadens in two directions:

- compact width-eight target-one radices at primes 79 through 127, looking
  for any new CRT modulus and for features absent from the 71/73 ranking;
- width-ten radices for the missing 81 and 128 classes. Twenty original
  variables still satisfy the catalog density gate for a seven-bit modulus,
  while supplying four times as many raw words as width eight.

The full normalized model was also converted from big-M selectors to native
indicators. It did not regenerate the known modulus-43 certificate within a
five-minute calibration, whereas the zero-field complement model did, so the
larger formulation is not being scaled without a better incumbent strategy.
`scripts/search_prime_power_canonical_codebook.py` separately tests the
canonical Hensel digit representation with fixed canonical witnesses. HiGHS
proved both target 3 and target 9 modulo 81 infeasible for zero auxiliaries,
binary valuation labels, and one-hot valuation labels. These exclusions are
specific to that canonical codebook, not to all p-adic constructions.

`scripts/watch_indicator_catalog_results.py` monitors every indicator result
directory. A SAT checkpoint is copied into the catalog input directory,
exhaustively reverified by the ordinary generator, compared under the strict
variables/coefficient/sparsity ordering, and only then written to both JSON
and compact text catalog views.

#### Zero-field limitation and catalog-geometry transfer

A later certificate audit corrected an important interpretation error in the
indicator results. The native-indicator campaign had reported the known
width-nine modulus-67 radix as infeasible, but the cached certificate satisfies
the zero-field identities exactly:

```text
2*q_i + sum(q_ij, j != i) = 0
```

for all 18 variables, its 66 zero witnesses are closed under simultaneous
complement, and both radix sums equal 67. The saved alternating-soft-zero
record also regenerates exactly the cached coefficient vector. Consequently
the modulus-67 indicator result was a formulation/run regression, not a
mathematical exclusion. Width-nine indicator UNSAT records from that campaign
must not be used as impossibility evidence until this discrepancy is resolved.

The unrestricted normalized indicator model now supports both native
indicators and loading the complete global truth table up front. Neither the
sparse nor full-row formulation rediscovered modulus 43 in five minutes,
despite a small modulus-3 smoke test producing an exhaustively verified
certificate. This indicates a discrete-codebook incumbent bottleneck, not an
incorrect formulation.

`scripts/transfer_modular_codebook.py` attacks that bottleneck directly. It
uses an existing verified width-nine catalog QUBO (59, 61, or 67) to rank the
raw representatives in every target semantic fiber, fixes the resulting
codebook, and solves only a continuous coefficient LP. Its first SciPy
implementation materialized several GiB and re-solved from scratch.
The replacement keeps an `int8` feature table, separates violated truth-table
rows, and reoptimizes one persistent warm-started Gurobi LP; a previously
five-minute timeout is now proved infeasible in roughly 20 seconds.

Every lowest-energy transfer from modulus 67 into the eight leading
modulus-71 width-nine radices was infeasible. The leading two radices were
also infeasible under independent modulus-59 and modulus-61 geometries, and
four seeded top-four representative variants were infeasible. These are
codebook-specific exclusions. The transfer backend is nevertheless useful:
it converts future learned or predicted codebooks into fast exact tests
without the representative-selection MIP.

#### Full-field alternating and compact auxiliary-layer search

`scripts/search_alternating_full_modular_qubo.py` removes the zero-field
restriction while retaining bounded-memory row separation. It was calibrated
against the catalog modulus-67 codebook and recovered an exhaustively verified
certificate in one LP iteration. A first soft-slack objective exposed the
trivial constant-energy solution and was rejected. The corrected minimax
formulation forces selected witnesses to zero and minimizes the worst global
violation. Exact subcube-trade repair and Farkas-dual-directed witness changes
were then added.

For the leading modulus-71 width-nine radix, the transferred codebook
contained a four-row subcube trade; four discrete witness changes removed all
detected subcube trades, and no 2/3-cycle trade remained. Nevertheless 240
dual-guided codebook updates all retained the exact minimax lower bound one.
Thus the desired modulus-71 codebook is not a local perturbation of the
modulus-67 ground-state geometry on that radix.

The next reduction fixes the transferred original representatives and searches
only genuinely small auxiliary color layers. With one auxiliary,
`Q(x,a)=Q0(x)+a*L(x)`; with two auxiliaries, four coupled layers share one
quadratic `Q0`, two affine corrections, and one auxiliary-pair coefficient.
The specialized drivers avoid tens of thousands of raw-witness selectors:

- `scripts/search_fixed_codebook_one_aux.py`;
- `scripts/search_fixed_codebook_two_aux.py`;
- `scripts/run_fixed_codebook_two_aux_frontier.py`.

The two-auxiliary pipeline now performs discrete color discovery, bounded
integer-coefficient recovery, and exhaustive verification. A coefficient
export ordering bug found during calibration was fixed: CryptoQUBO stores
original linear/pair terms first, followed by original--auxiliary blocks,
auxiliary linear/pair terms, and the constant. The complete pipeline now
regenerates modulus 67 with 18 original plus two auxiliary variables and 211
coefficients. That calibration is not a catalog improvement; it proves the
new admission path is sound.

A bounded five-radix modulus-71 campaign is running with exactly two
auxiliaries, five workers, six Gurobi threads per worker, four-hour discovery
limits, and 15-minute integer-recovery limits. Total width is 20, still below
the catalog density gate for a seven-bit modulus. The generalized watcher now
examines every campaign subdirectory, not only `indicator_*`, and regenerates
both catalog JSON and compact TXT immediately after an exhaustively verified
SAT record is promoted. No new catalog entry had been produced at campaign
launch.

That two-auxiliary campaign was stopped after five jobs each consumed roughly
6--7 GiB for 42 minutes without producing even an intermediate checkpoint.
Auxiliary-color MIPs are therefore no longer the primary frontier search.

The restored primary engine is again the zero-auxiliary
`--alternating-lp` path that originally found the 59/61/67 family. A new
`--initial-source-modulus` option initializes its first restart from the
minimum-energy representatives of an equal-width verified catalog QUBO while
still allowing every representative to change. With source 67, the known
modulus-67 radix regenerates the identical certificate in the first LP step.
A first source-initialized modulus-71 test completed three update steps in
about 80 seconds and ended at zero margin.

`scripts/run_indicator_modular_frontier.py --model alternating-source` uses
that exact aux-zero path when representative changes are required. Its first
campaign contained 310 distinct width-nine modulus-71 radices drawn from
representation, degree-two geometry, and seeded-uniform pools, with symmetric
and adjacent-asymmetric pairs for 620 total jobs. The first wave completed 31
jobs (10 zero-margin `unknown`, 21 timeouts) without a SAT result. Each job
still occupied up to three minutes, so the campaign was stopped: the powerful
alternating optimizer belongs after a cheaper fixed-codebook screen, not
before it.

The frontier runner now also has `--model fixed-transfer`. This is strictly
zero-auxiliary and solves only the continuous coefficient LP for
representatives ranked jointly by the verified modulus-59, 61, and 67
catalog geometries. The replacement modulus-71 sweep covers 401 distinct
width-nine radices and their adjacent asymmetric pairs (802 jobs), with 30
workers and 35-second caps. Its first 30 jobs completed in 24--37 seconds:
seven transferred codebooks were proved infeasible, 23 reached the short cap,
and none was SAT. This restores breadth throughput while reserving alternating
representative search for the unresolved candidates.

#### Direct zero-auxiliary selector ILP

The auxiliary-color campaign and the alternating source campaign exposed two
different bottlenecks. The former spent most of its time and memory choosing
auxiliary color layers. The latter cheaply rejected transferred codebooks but
did not search the complete representative space. The unrestricted
zero-auxiliary reference ILP has therefore been restored as a separate,
vectorized Gurobi backend. It loads the complete Boolean feature table once,
uses native indicator constraints for selected zero representatives, accepts
catalog coefficients and representatives as a MIP start, and exhaustively
verifies every returned certificate.

Calibration is important here. With a matching catalog start, the direct
model regenerates the known modulus-43 entry in about four seconds and the
known modulus-67 entry in about 30 seconds. In contrast, the earlier grouped
integer shortcut reports the known modulus-67 radix infeasible because its
aggregate group-energy inequality is sufficient but not necessary. It is not
used as an exact radix rejection test.

`scripts/search_direct_zero_aux_modular_qubo.py` runs one product radix, and
`scripts/run_direct_zero_aux_frontier.py` distributes a ranked radix list. A
256-radix modulus-71 campaign uses eight four-thread workers with 60-second
per-radix limits. The first 96 completed radices timed out without a feasible
incumbent. Those timeouts do not reject the radices; they show that complete
representative selection, rather than radix enumeration, is now the dominant
cost.

The same backend supports `ExistentialModularSquareProblem`.
`scripts/search_direct_zero_aux_square_qubo.py` regenerates the known
modulus-27 square certificate in about three seconds. For modulus 29, input
radix `(1,1,1,4,7,14)` and output radix `(10,12,13,24,28)` are now proved
zero-auxiliary infeasible in about 33 seconds. A continuous-coefficient
version did not finish that same decision in 120 seconds, so integer
coefficients remain the breadth-search default.

`scripts/run_direct_zero_aux_square_frontier.py` ranks input and output bases
independently, quotients the exact unit-scaling symmetry, and runs the direct
integer model over the resulting pairs. The initial modulus-29 campaign uses
six input bits, five output bits, 256 ranked pairs, eight two-thread workers,
and 45-second per-pair limits.

#### Exact Möbius-energy formulation

The historical direct ILP was fast for a reason not captured by the first
coefficient-selector reconstruction: it used one integer energy for every
Boolean assignment and sparse finite-difference constraints to force that
energy table to have degree at most two. The native Gurobi implementation is
available as `--selector-formulation mobius-energy`.

For every subset `S` of at least three Boolean coordinates, the model chooses
three coordinates in `S` and imposes the corresponding eight-term third
difference at `S` minus those coordinates. Induction on `|S|` makes these
constraints equivalent to vanishing of every Möbius coefficient of degree
three or greater. Invalid assignments have energy at least one, all other
assignments have nonnegative integer energy, and native indicators select one
zero per semantic residue fiber. This is an exact extended formulation of the
same zero-auxiliary QUBO feasibility problem, not a heuristic relaxation.
Every returned coefficient vector is reconstructed from the energy table and
exhaustively verified.

The grouped sum shortcut was also retested as a possible reconstruction of
the old fast path. It failed to find the known 43, 59, 61, and 67 catalog
certificates, so it is retained only as an explicitly labelled
discovery-only heuristic. In contrast, the Möbius-energy formulation
regenerated the known product-43, product-67, and square-27 certificates in
one parallel calibration taking under about 15 seconds wall time.

The first open controls—one leading product-71 radix and one leading
square-29 pair—timed out without incumbents, so the new formulation does not
make every candidate easy. The active breadth campaigns use 256 ranked
product-71 radices and 256 symmetry-distinct square-29 pairs with exact
Möbius-energy models, coefficient bound 1024, 60-second limits, and a combined
44 solver threads. The older indicator campaigns were stopped after their
Gurobi WLS session concurrency began causing process failures.

Both breadth campaigns completed without a new certificate. All 256
product-71 jobs timed out. The square-29 jobs split between timeouts and
infeasibility within the coefficient bound; bounded infeasibility is now
labelled `unsat_within_bound` rather than `unsat`. It is not a global
zero-auxiliary impossibility proof.

`scripts/run_mobius_zero_aux_schedule.py` prevents the server from becoming
idle between completed queues. Its resumable phases are:

1. deeper modulus 71, prime 73, and missing modulus-81 classes 3 and 9;
2. primes 79/83 and missing modulus-128 classes 2/4/8/16;
3. primes 89/97/101/103;
4. longer, wider-coefficient runs on the strongest 71 and 81 candidates.

The phases use 12--14 concurrent Gurobi sessions, at most 48 requested solver
threads, and aggregate per-process soft memory limits no greater than 120 GiB.
Together with the pre-existing server workload this remains below the
authorized 90% CPU and 50% RAM ceilings. The catalog watcher remains active
through the schedule and promotes only exhaustively verified SAT records.

#### Ensemble restriction and exact constraint generation

The first restricted-ensemble implementation contained a warm-start mismatch:
it paired the first source QUBO's coefficients with the ensemble-average
representative instead of that source QUBO's actual minimum-energy
representative. The corrected model retains every individual source minimum,
uses the first source minimum as its coherent start, and regenerates the known
modulus-67 construction in about 14 seconds. The initial open wave nevertheless
produced 108 consecutive three-minute timeouts (27 each for modulus 71,
modulus 73, and the missing modulus-81 classes 3 and 9), with no incumbent.

The persistent SAT/LP CEGAR path exposed two additional issues during a known
modulus-67 control. SAT phase preferences did not force the intended first
codebook, and its spin LP removed the constant while pinning zero energy to
`-1`. The first codebook is now tested explicitly, and the theory model retains
the energy translation. A native bounded Boolean-QUBO feasibility oracle
correctly recovered the known construction, but took about 159 seconds and
4.5 GiB, so it is not the breadth backend.

The normalized exact solver now accepts an ensemble-restricted candidate
codebook plus coherent coefficient and representative starts. It initially
loads every semantically valid row and a sampled set of invalid rows, then
exhaustively adds the worst missing violations. Thus restriction affects only
which rows may be selected as zeros; global nonnegativity and invalid-row
separation remain exact. A candidate is returned only after no violating truth
table row remains and its integer reconstruction passes exhaustive
verification.

On the known modulus-67 radix this joined backend recovered 172 verified
coefficients in 19.5 seconds with roughly 0.7 GiB peak resident memory.
Leading open modulus-71/target-1 and modulus-81/target-3 pilots with 4,096
initial invalid rows both reached 180 seconds without an incumbent. Smaller
256-row pilots are retained as the next exact constraint-generation
experiment; they do not weaken catalog admission.

Neither 256-row indicator nor vectorized big-M pilots found an incumbent for
those two leading open radices in five minutes. Fixing the representative
codebook to one catalog source is much faster: the same path regenerated
modulus 67, proved the leading modulus-71 radix infeasible for the source-67
and source-59 codebooks, and timed out for the source-61 codebook. This is an
exact rejection of those fixed representative choices, not of the radix.
`scripts/run_fixed_source_frontier_schedule.py` screens source-67 and
source-59 codebooks across ranked 71, 73, 81/3, and 81/9 radices while the
mixed-codebook searches continue. Separate source-61 screens cover the two
missing modulus-81 classes.

#### Complement-orbit regression calibration

The absence of new entries in the restricted-ensemble campaign prompted a
direct replay of the searches that discovered 59, 61, and 67. This exposed a
strategy regression: the newer selector model chose one representative for
each of roughly `p - 1` semantic groups, whereas the successful
simultaneous-complement formulation couples inverse pairs into only
`(p - 1) / 2` orbits.

A second regression was operational. The alternating solver documented lazy
global separation, but its command-line default of
`--separation-batch 0` selected the dense formulation and loaded all 131,072
width-nine quotient rows. Three controls timed out in their first descent
step. The default is now 512; zero remains available when an explicitly dense
control is wanted.

With a 512-row batch, the original modulus-59/SciPy seed regenerated a new
exhaustively verified zero-auxiliary certificate at restart zero, step five,
and the modulus-61/SciPy seed did so with normalized margin
`0.002191780821915533`. A source-initialized modulus-67/Gurobi control
regenerated the catalog certificate with normalized margin
`0.003954522985663303`. Thus the catalog entries were genuine discoveries;
the stalled campaign had moved away from the formulation that found them.

The restricted-ensemble scheduler was stopped. Its replacement uses the
validated complement-orbit alternating solver on ranked width-nine radices,
with independent SciPy and Gurobi walks and both random and catalog-source
initialization. The first active cases are primes 71, 73, 79, and 83 plus the
missing modulus-81 targets 3 and 9. Catalog admission remains conditional on
exact coefficient reconstruction and exhaustive truth-table verification.

The first breadth relaunch completed 334 jobs without a certificate. Every
saved margin was numerical zero (the largest was about `4e-12`), so high CPU
utilization was not mistaken for progress. One SciPy worker also remained
inside `linprog` for more than fourteen minutes despite a six-minute solver
deadline. The parallel runner now imposes a parent-enforced wall timeout; the
stalled breadth coordinators and their orphaned workers were retired.

The replacement is a deep, focused Gurobi campaign. Prime 71 and 73 radices
receive random, source-59, and source-61 initializations with 30-minute limits
and many restarts. A separate lane tests the five-repeated-one pattern that
produced 59 and 61, adding source-67 initialization. The modulus-81 campaign
explicitly includes both asymmetric orders of the formerly positive-margin
radix pair and tries random and source-59/61/67 starts before fresh
degree-two-ranked pairs.

The first repeated-one wave produced no certificate. Twenty valid jobs
remained at numerical zero margin, and four modulus-73 jobs failed before
solving because one handwritten radix summed to 74 rather than 73. The radix
is corrected to `(1,1,1,1,1,5,9,18,36)`, campaign construction now rejects
any nonzero complement sum, and only the four missed corrected trials were
relaunched. Handwritten candidates must not bypass this validation again.

Catalog promotion also received two preservation fixes. The watcher now scans
both nested research results and top-level `checkpoints/`, batches all new
certificates into one regeneration, and survives a failed regeneration.
Regeneration now accepts separate current-catalog and research-directory
inputs, so promotion preserves every existing entry while importing and
lexicographically comparing new certificates. A calibration batch preserved
all 102 entries and regenerated the 106-line compact summary.

#### Structural aux=0 exhaustion

The completed deep wave showed that long restarts on a single radix were not
making partial progress: all 44 modulus-81 trials and the corrected
modulus-73 trials ended at numerical-zero margin. The server was therefore
returned to short, breadth-oriented aux=0 probes.

The two verified width-nine modulus-67 radices reveal a family that the
repeated-one campaign did not cover:

```
(1,1,1,3,3,8,11,17,22)
(1,1,1,3,3,8,16,17,17)
```

Both are reproduced by one-restart Gurobi probes; the second is rediscovered
at step two in about 84 seconds. The new
`scripts/run_structural_aux0_exhaustion.py` exhausts every sorted gap-free
three-weight completion of `(1,1,1,3,3,8)` and
`(1,1,1,1,1,4)`. It then adds the closest radices found by exhaustively
enumerating all gap-free width-nine bases and scaling every same-width aux=0
catalog radix to the requested modulus. Candidates are ordered by exact
integer scaled distance from the successful 59, 61, and 67 geometries.

Each radix receives the two random seeds that produced the modulus-67
certificates. Probes use one restart, at most twelve alternating steps, and a
150-second hard solver limit. A negative probe remains explicitly
nonterminal; it is not an UNSAT proof for the radix. Positive probes still
undergo exact coefficient reconstruction and exhaustive truth-table
verification before the watcher may admit them to the catalog.

The live server wave covers `(71,1)`, `(73,1)`, `(81,3)`, `(81,9)`,
`(79,1)`, and `(83,1)`. It runs thirteen four-thread workers while the
pre-existing roughly 58-core workload remains active, keeping combined CPU
demand below the authorized 90% ceiling. The scheduler reads
`/proc/meminfo` before every launch and refuses to exceed 48% total RAM.

A complementary rank uses the certificates themselves. For every candidate
radix it reinterprets each exact raw zero row from the same-width aux=0
catalog and counts how many already satisfy the new modular relation. For
modulus 71 this screens all 46,051 gap-free width-nine radices in well under a
second and exposes candidates missed by both count and scaled-distance
rankings. A seven-worker wave tests the best such geometries with a fresh
random seed and a source-67 minimum-energy initialization. Together the two
waves run twenty search processes; observed memory use is about 24 GiB and
server load remains well below the CPU ceiling.

#### Asymmetric compact frontier and 2-adic CRT crossover

The width-ten structural relaunch found verified zero-auxiliary unit
relations for 73 and 79.  The best catalog representatives at this point are

```
n=73 L=R=(1,1,1,1,3,3,9,12,19,23), 20 variables
n=79 L=R=(1,1,1,1,1,3,6,11,22,32), 20 variables
```

The active relaunch had nevertheless retained a symmetric-only pairing in
its high-throughput runner.  That is not justified by the catalog: several
small prime and prime-power successes are asymmetric, and the modulus-128
unit construction even uses unequal operand widths.  The structural runner
now supports nearby unequal radix pairs, canonicalizes operand swap, and can
run an asymmetric-only frontier.  A width-nine campaign targets 73, 79, 83,
the missing 81 classes 3 and 9, and the missing 128 classes 2, 4, 8, and 16.
Any success would use 18 original variables rather than the current
width-ten 20.

The server Gurobi academic license expired at the 2026-07-28 date boundary.
The Gurobi runners were stopped before their remaining queues were consumed
as process failures.  All checkpoints are resumable.  The same asymmetric
frontier now runs through the bounded-memory SciPy/HiGHS alternating backend
until the license is renewed.

The direct power-of-two inverse-polynomial construction is more useful to
flat CRT than the earlier selector allowed.  A complete modulus-1024 block,
including its interface to two arbitrarily wide binary factors, has 47
auxiliaries, 346 quadratic terms, and maximum coefficient 34.  At 64 input
bits per operand the comparable modulus-1021 fallback already needs 177
auxiliaries, 12,019 quadratic terms, and maximum coefficient 76,246.  At
1,024 bits per operand the latter grows to 213 auxiliaries, 1,123,821
quadratic terms, and maximum coefficient 15,401,184, while the power-of-two
block is unchanged.  The CRT covering selector therefore now admits generated
moduli 256, 512, and 1024.  It still excludes 2048 and 4096 because the
generic witness adapter, rather than the inverse polynomial, reaches a sharp
materialization cliff there.

This gain does not mean that modulus 1024 covers a 1024-bit product: it
contributes ten CRT bits.  All checked-in target-one moduli together provide
about 117.23 independent LCM bits, or 120.23 after replacing the power-of-two
component by generated modulus 1024.  The current flat planner needs 40,
71, 127, 227, and 410 blocks for 256, 512, 1024, 2048, and 4096 product bits,
respectively.  `get_crt_factoring_qubo` is already the flat one-shot
construction; the apparent recursive branch is only an unimplemented stub,
so there is not yet an empirical flat/recursive crossover.

Raw standard-binary inverse Möbius support remains cubic through exponent 17:
it grows from 19 terms at exponent 9 to 98 at exponent 16 and 118 at exponent
17.  Degree four first appears at exponent 18; exponent 20 has 211 terms and
maximum degree five.

The dense transform was replaced by an exact sparse finite-difference
enumerator.  A monomial can only survive modulo `2**r` if the sum of the
2-adic valuations of its bit directions is below `r`.  Enumerating only those
distinct-part partitions exactly reproduces every dense result through
exponent 30.  It reaches exponent 50 in 0.20 seconds (17,848 supported
monomials, 17,898 total variables) and exponent 80 in 19.71 seconds (466,821
supported monomials, 466,901 total variables).  Every exact support through
80 is downward-connected, hence admits the same zero-conventional-auxiliary
shared AND DAG with QUBO coefficients bounded by three.

The library constructor is deliberately capped at exponent 40, where the
encoding has 4,903 variables.  Its legacy coefficient API stores a dense
upper-triangular vector even though the QUBO is sparse; beyond that point the
coefficient container, not Möbius discovery, becomes the immediate memory
limit.  A sparse coefficient representation would allow the structural
construction to reach exponent 80, but this curve is already too superlinear
to justify extrapolating a single exponent-2048 block.

Guarded flat-CRT builds independently verified random semiprime witnesses at
256, 512, and 1,024 product bits.  They used 4,678, 10,151, and 22,091
variables respectively; the 2,048-bit planning/build attempt reached its
one-hour timeout.  Thus the current implementation is not yet the desired
10k/20k/40k sequence: reducing repeated wide-factor-to-residue conversion is
the next scaling target.

Reproducible measurements are in
`scripts/analyze_crt_mobius_crossover.py`,
`scripts/profile_power_two_mobius.py`,
`scripts/profile_power_two_mobius_symbolic.py`,
`research_results/crt_mobius_crossover_20260728.json`,
`research_results/crt_flat_current_20260728/results.json`, and the
`research_results/power_two_mobius_*scaling*.json` files.

#### CRT planning cost and multiplicative 2-adic coordinates

The one-hour 2,048-bit timeout was not caused by a dense QUBO matrix.  The
factoring builder and benchmark retain the QUBO as a sparse Python dictionary
of nonzero `(u,v) -> coefficient` edges.  The covering planner is the earlier
bottleneck: it calls `get_crt_modulus_cost` for every candidate, and that
function constructs a complete wide-input residue block merely to measure its
auxiliary count.  There are 222, 428, 841, and 1,675 candidates at product
widths 256, 512, 1,024, and 2,048 respectively.  Those temporary BQMs are
discarded, then the selected blocks are built again.  The 2,048-bit run's low
287 MB peak is consistent with spending its hour in this planning phase.

The final construction does necessarily compute `p mod m` and `q mod m`
separately for every selected modulus.  These are different functions, not
literal duplicate QUBOs, but their wide-input grouping/carry work is not
shared.  A count-only candidate model should remove the accidental planning
rebuilds first.  A product-tree or RNS conversion network can then test
whether any of the final cross-modulus work is profitably shareable.

There is an exact linear answer if the affine-radix interface requirement is
relaxed.  The odd units modulo `2**r` satisfy

```
(Z/(2**r))^* = C2 x C(2**(r-2))
x = (-1)**s * 5**e.
```

The right decoder can map the same coordinate word to `target/x`.  The fixed
product relation is then bitwise equality of one sign bit and `r-2` exponent
bits.  `direct_power_of_two_exponent_product_qubo` consequently uses exactly
`2*r-2` variables, `3*r-3` sparse terms, no auxiliaries, and coefficient
magnitude at most two.  At exponent 4,096 this is an 8,190-variable,
12,285-term QUBO and builds in about half a second.

This does not yet solve binary factoring: the multiplicative-log decoder is
nonlinear, whereas the current CRT interface needs an affine subset sum of
the ordinary binary factor bits.  The result sharply localizes the remaining
problem.  The modular product relation already has the desired linear
low-coefficient form; research should now target a compact binary-to-unit-log
interface, an RNS-native range proof that avoids that conversion, or an
additive redundant radix whose inverse codebook factors to comparable size.

#### Binary-to-unit-log lifting

For an odd binary word `x modulo 2**r`, the coordinates can be recovered
exactly without a discrete-log search. First set

```
s = bit_1(x)
y = (-1)**s * x mod 2**r
```

so that `y == 1 (mod 4)`. Starting with `u = 5**-1 mod 2**r`, inspect
successive bits of the residual. If residual bit `j+2` is one, set exponent
bit `j` and multiply the residual by `u`; then square `u`. After `r-2`
steps the residual is one and the collected word is the unique `e` in
`y = 5**e`. This Hensel-style bit lift is implemented by `unit_log` in
`scripts/analyze_power_two_unit_log_interface.py` and has been round-trip
checked exhaustively for small exponents and randomly through 64.

The algorithm alone does not give a linear QUBO: retaining an `r`-bit
residual at every sequential lift step gives quadratic state size. Nor can
the complete conversion graph simply be made the zeros of one quadratic
function without auxiliaries. Exact LP proves that impossible from exponent
three through nine.

A more promising direct existential interface appears after branching on
`x mod 4`. The sign is then fixed, negation becomes a complement of the
upper ordinary-binary bits, and only the normalized graph

```
1 + 4*z = 5**e mod 2**r
```

remains. Exact joint auxiliary-label MILPs give:

```
r=5: zero auxiliaries UNSAT, one auxiliary SAT
r=6: one auxiliary UNSAT, two auxiliaries SAT
r=7: three auxiliaries SAT
r=8: four auxiliaries SAT
```

All SAT certificates were integer-exactified and exhaustively verified.
The exponent-seven and exponent-eight certificates were obtained by fixing
the preceding exponent's auxiliary-label prefix, selecting one new label,
and then solving a selector-free integer coefficient model. The exponent-eight
selector search used exact lazy counterexample separation and closed in about
149 seconds with Gurobi. This is now four consecutive cases consistent with,
but does not yet prove, an `r-4`
auxiliary family. If that family extends and can be constructed directly,
one shared exponent word can serve two binary factor interfaces: the right
interface decodes `N/x`. An `n`-bit factoring instance would then use about

```
n binary factor bits + (n-2) shared exponent bits + 2*(n-4) auxiliaries
  = 4*n - 10 variables
```

per fixed-mod-4 branch: approximately 4,086, 8,182, and 16,374 variables at
1,024, 2,048, and 4,096 bits. These counts are a conditional projection,
not yet a construction. The exponent-eight certificate has also been
exactified to maximum coefficient 16. Proving the auxiliary lift
pattern and deriving a direct coefficient recurrence remain the immediate
targets.

`scripts/search_power_two_unit_log_qubo.py` performs the exact normalized
search. It fixes the all-zero row's auxiliary witness to all zero, a
lossless complement-symmetry break, and accepts a result only after exact
integer exhaustive verification. Certificates for exponents five and six
are stored in `research_results/power_two_unit_log_qubo_r5.json` and
`research_results/power_two_unit_log_qubo_r6.json`, and
`research_results/power_two_unit_log_qubo_r7.json` through
`research_results/power_two_unit_log_qubo_r8.json`.

For the fixed exponent-seven codebook, integer coefficient feasibility is
UNSAT at maximum magnitude 16 and SAT at 17. The stored certificate therefore
uses maximum coefficient 17 and 90 nonzero coefficients; the million-sized
coefficients in the first feasibility exactification were merely a
zero-objective boundary solution.

For the fixed exponent-eight codebook, maximum coefficient 16 is SAT. Its
16-variable normalized interface was exhaustively checked over all 65,536
lifted assignments.

The selected auxiliary labels are much simpler on the valid graph than their
ordinary input-bit ANFs suggest. For example, with variables ordered as six
`z` bits, six `e` bits, and the three prefix auxiliaries, the new exponent-eight
label is the XOR of only seven quadratic features:

```
e5 ^ z4*e2 ^ z5*e5 ^ e0*a1 ^ e2*e3 ^ e2*e4 ^ e3*a2
```

This is useful evidence for a recursive lift rule, but is not by itself an
inductive proof that one new auxiliary always suffices.

The first direct exponent-nine test rules out the simplest version of that
recurrence. An unbounded-coefficient Gurobi model restricted to the complete
64-state zero manifold of the exponent-eight QUBO proves that its four-bit
auxiliary codebook cannot remain unchanged while adding only one auxiliary.
Thus the prefix nesting observed through exponent eight is not the universal
state update. This does not rule out a five-auxiliary exponent-nine encoding;
it says that at least part of the old auxiliary state must be relabelled.

The next triangular carry itself is nevertheless compact. On the selected
exponent-eight zero codebook,

```
c6 = e6 ^ z6
   = z5 ^ e2 ^ a3 ^ z2*e0 ^ z4*e0 ^ e1*e3
```

where `c6` is independent of the new `z6` bit as required by triangularity.
All 256 codebooks obtained by independently choosing one of the four literal
products of `z_j` and `c_j` at each prior level are infeasible at exponent
eight. Replacing `a3` by `c6` and using any of those four products as the new
fifth state bit is also infeasible at exponent nine. The remaining problem is
therefore to find an invertible, richer update of the complete auxiliary state,
not to compute the next carry.

A second structured exponent-nine campaign used the semantic carry product
`t` to conditionally shear any nonempty subset of the four old labels,
`a_i' = a_i XOR t`. Of the 60 combinations, 52 were proved infeasible at
coefficient bound 1,024 and eight reached the five-minute LP limit; none was
feasible. Thus a single carry-controlled elementary shear is not the missing
state transformation.

There is now a sharper arithmetic explanation for why exponent nine is the
first failed prefix lift.  Put `w = r-2`.  The inverse normalized interface
has the exact truncated Mahler expansion

```
z = (5**e - 1)/4
  = e + 4*C(e,2) + 16*C(e,3) + 64*C(e,4) + ...
    mod 2**w.
```

Only orders `k <= floor((w+1)/2)` can contribute.  A genuinely new term
therefore enters at every odd width, equivalently at `r=5,7,9,...`.  At
`r=9`, `w=7`, the new contribution is

```
64*C(e,4) = 64*e2 mod 128,
```

because Lucas' theorem gives `C(e,4) mod 2 = e2`.  Thus the `r=8 -> r=9`
transition is not just another identical carry step: it is the first point
where the fourth Mahler coordinate becomes visible.  This explains the
observed need to recode the old state, while also showing that the newly
visible contribution is only a linear high-bit correction.  It is strong
evidence for a two-step or parity-dependent recurrence rather than the
previous one-step prefix conjecture.

More generally, at an odd-`r` boundary let `k=(r-1)/2`.  The new top-bit
correction is

```
2**(r-3) * (C(e,k) mod 2).
```

Lucas' theorem turns `C(e,k) mod 2` into the product of exactly those exponent
bits whose positions are set in the binary expansion of `k`.  The successive
new corrections are therefore predictable:

```
r=5:  e1
r=7:  e0*e1
r=9:  e2
r=11: e0*e2
r=13: e1*e2
r=15: e0*e1*e2
r=17: e3
```

This is the concrete parity-dependent recurrence that the earlier prefix
experiments were missing.

The complete one-bit lift has now been separated exactly.  If `w` exponent
bits are already visible and `b=e_w` is the next exponent bit, then

```
z_w = b XOR old_carry_w XOR lucas_w.
```

Here `lucas_w` is the newly visible Lucas monomial above (zero at the
intervening even boundary), while `old_carry_w` is the bit-`w` overflow of
all previously visible Mahler terms.  This distinction is essential:
the Lucas monomial predicts the parity change but does not by itself contain
the state required for an inductive QUBO.

`mahler_lift_components` implements and exhaustively tests one such lift.
`mahler_lift_trace` computes the complete semantic state for an arbitrary
exponent using one modular power followed by linear work.  A 4,096-bit trace
therefore takes a fraction of a second and negligible memory; this removes
semantic trace generation as a scaling bottleneck.  The remaining question
is whether `old_carry_w` admits the observed one-new-auxiliary ideal-QUBO
state recurrence.

The most literal answer is no.  The new
`--fix-mahler-carries` mode of
`scripts/search_power_two_unit_log_qubo.py` fixes the `r-4` auxiliaries to
the successive `old_carry_w` bits and performs the complete coefficient LP.
That codebook is exactly infeasible at every tested `r=5,6,7,8`, including
widths for which other `r-4`-auxiliary codebooks are known.  The four compact
negative certificates are stored as
`research_results/power_two_unit_log_qubo_r*_mahler_carries.json`.
Consequently Mahler supplies the correct arithmetic recurrence and a cheap
semantic oracle, but the ideal QUBO requires an invertible recoding of that
state rather than the raw carries.

`scripts/benchmark_unit_log_mahler_trace.py` records reproducible 128 through
4,096-bit timings in
`research_results/unit_log_mahler_trace_scaling.json`.  On the development
machine the complete 4,095-step trace took about 0.12 seconds and 0.22 MB of
traced Python memory.

`scripts/search_unit_log_mahler_shears.py` tests that question directly at
odd boundaries.  It uses the Lucas bit to invertibly shear any subset of the
old learned state and appends one simple Lucas/top-bit coordinate.  Each
candidate has a completely fixed valid codebook, reducing feasibility to an
LP instead of another unrestricted auxiliary-label MILP.

The complete `r=8 -> r=9` bounded campaigns are negative.  All 160
Lucas-controlled candidates and all 80 old-overflow-controlled candidates
were proved LP-infeasible.  Historical rows emitted before the resumable
driver renamed its status use the text `unsat_or_timeout`, but every one has
HiGHS `solver_status=2`; none is a timeout.  The exact records are
`research_results/r9-mahler-lucas-shears.json` and
`research_results/r9-mahler-oldcarry-shears.json`.  The missing update is
therefore richer than conditionally complementing a subset of the four old
state bits and appending one literal/product coordinate.

The subsequent rank-one campaign broadened this to conditional GF(2)
transvections of the learned four-bit state.  Its long Lucas-controlled retry
closed 477 distinct transformations as exact LP-infeasible, with no timeout
or numerical admission; the recovered record is
`research_results/r9-mahler-rank1-lucas-long-retry.json`.  Together with the
old-carry and raw-carry rank-one records, this rules out a substantial
one-transvection neighborhood but does not rule out relearning two or more
state coordinates at the parity boundary.

`scripts/analyze_power_two_unit_log_mahler.py` exhaustively verifies this
identity through a requested width and records the ranges of the true integer
addition carries.  Its width-12 report is stored in
`research_results/power_two_unit_log_mahler.json`.

The learned codebook also has reproducible quadratic structure.  Every
selected auxiliary at `r=5` through `r=8` is representable as an XOR of
quadratic features in the visible `z,e` bits even when its ANF in `z` alone
has high degree.  `scripts/analyze_unit_log_codebooks.py` computes
minimum-weight quadratic GF(2) descriptions and compares them with both
triangular and Mahler carry coordinates.

`scripts/search_power_two_unit_log_lift.py` reproduces the unbounded
compositional lift test. `scripts/search_unit_log_carry_codebooks.py`
enumerates the semantic literal-product family. Their result summaries are
stored in `research_results/r8-to-r9-unbounded-lift.json` and
`research_results/r8-semantic-carry-codebooks.json`.
`scripts/search_unit_log_state_shears.py` and
`research_results/r9-carry-state-shears.json` record the conditional-shear
campaign.

`scripts/search_power_two_unit_log_alternating.py` is the unrestricted
continuous-codebook search.  It minimizes one soft-zero slack per valid input,
reassigns only a bounded number of improving witness groups per iteration,
and performs exact lazy separation against every lifted row.  Known `r=5`
and `r=8` codebooks are recovered and exhaustively verified; multiple
coordinate-descent widths are being used for the parity-changing `r=9`
transition.

Two lossless details are essential in that relaxation.  Complementing the
auxiliary coordinates puts the all-zero graph row at the all-zero auxiliary
word, which forces the QUBO constant coefficient to zero.  Without that
constraint, the soft LP has a useless fixed point at the constant energy
`E=1`.  Second, witness slacks must be optimized lexicographically: maximum
per-input deficit first, total deficit second.  A sum-only objective can
improve most inputs while sacrificing a few.

The first normalized `r=9` descent reached a highly structured plateau:
100 of 128 inputs already had zero-energy auxiliary witnesses.  The remaining
28 were exactly four repetitions of seven low residues,

```
z mod 32 in {7, 9, 15, 16, 18, 22, 25}.
```

The saved floating diagnostic is
`research_results/r9-a5-deficit54-diagnostic.json`.  Current targeted searches
initially preserved the 100 solved labels and varied only those seven residue
classes.  A subsequent audit showed that this plateau is not a learned Mahler
state: its five-bit auxiliary label is exactly `z mod 32` on all 128 valid
inputs.  The repeated seven-residue deficit is therefore a copied-input
artifact.  It remains a legitimate local-repair seed, but it is not evidence
for an inductive auxiliary formula and is no longer the primary campaign.

The first Gurobi repair attempt also exposed a constraint-generation bug.
Suppressing a lazy row after its first callback insertion allowed Gurobi's
MIP-start processing to revisit and finally accept a candidate that still
violated that row.  Exhaustive evaluation found a minimum floating residual
below `-1258`, so that candidate was rejected.  Lazy cuts are now re-added
whenever the current candidate violates them.  More importantly,
`--outer-separation-batch` implements an auditable loop: solve, exhaustively
scan all 524,288 lifted assignments, add the worst rows as ordinary model
constraints, and re-solve.  A floating checkpoint is written only after a
full scan has no violation.

The known certificates reveal a more useful inductive pattern.  The three
`r=7` auxiliary functions appear unchanged as the first three coordinates of
the `r=8` codebook, which appends one new coordinate.  The current focused
`r=9` search therefore fixes those four proven `r=8` coordinates (periodically
in the old six input bits) and learns only the fifth coordinate.  This reduces
the free selector count from 896 in the unrestricted five-auxiliary repair to
128.  Independent bound-64 and bound-256 outer-separation runs test whether
the one-coordinate lift survives the first Lucas/Mahler parity boundary.

`scripts/exactify_power_two_unit_log_qubo.py` now has a
`rational_projection` backend for the second proof stage.  It exhaustively
checks the floating inequalities, includes every tight valid zero face,
projects onto their exact rational nullspace, clears denominators, and
exhaustively verifies the resulting integer energies.  On the known `r=8`
certificate it reconstructs the original maximum coefficient 16 exactly.

#### Choice of principal-unit generator

The use of `5` is canonical but not unique.  For `r >= 3`,

```
(Z / 2**r Z)^* = <-1> x <5>,
```

and `<5>` is exactly the cyclic subgroup of residues congruent to one modulo
four.  Any residue congruent to five modulo eight generates the same subgroup.
Raw `3` has the correct order but alternates between one and three modulo
four, coupling exponent parity to the sign coordinate.  After the sign is
separated, the equivalent principal generator is `-3 = 1-4`:

```
3**e = (-1)**e * (-3)**e.
```

Thus the meaningful binary-interface comparison is `5 = 1+4` versus
`-3 = 1-4`.  Both retain the sparse four-adic Mahler spacing, but their
alternating signs induce different binary exponent coordinates and therefore
need not have equally difficult QUBO interfaces.

`scripts/search_power_two_unit_log_qubo.py --generator -3` now performs this
comparison.  Exact exhaustive certificates have been obtained with the same
one-coordinate-per-lift counts through `r=7`: one auxiliary at `r=5`, two at
`r=6`, and three at `r=7`.  The `r=7` solve preserved the two-coordinate
`r=6` prefix, completed 23 permanent separation rounds in about 42 seconds,
and verified every lifted assignment.  The recovered certificates are
`research_results/power_two_unit_log_qubo_base_minus3_r5.json` through
`power_two_unit_log_qubo_base_minus3_r7.json`.  The inductive `r=8` search is
the next active comparison; coefficient minimization is deferred until the
width frontier is known.

An unrestricted five-auxiliary exact Gurobi run at coefficient bound 64
subsequently explored 59,838 branch-and-bound nodes for six solver-hours
without finding an incumbent or proving infeasibility.  This is a timeout,
not an UNSAT result; its record is
`research_results/r9-a5-unrestricted-gurobi-lazy-exact.json`.  In particular,
it does not justify either discarding the `r-4` conjecture or extrapolating it.

#### Sparse quadratic state search

The auxiliary codebooks found through `r=8` are not arbitrary truth tables:
every coordinate is a low-weight quadratic GF(2) function of the visible
`(z,e)` bits.  The search now exploits that fact directly.  Each new state
coordinate is represented by a binary mask over the constant, linear, and
quadratic visible monomials.  Integer parity constraints connect that one
global mask to all graph-row selectors, and a configurable cardinality bound
keeps the formula sparse.  Inherited formulas can be fixed while only the
newest state coordinate remains searchable.

As an exact regression test, the structured model regenerated the known
`r=8` interface with the inherited first three auxiliaries and the eight-term
fourth formula

```
z5 + z3*e2 + z4*e4 + z5*e3 + z5*e5
   + e0*e2 + e2*e3 + e3*e5.
```

Gurobi needed no branch-and-bound nodes; 21 counterexample-separation rounds
and exact exhaustive verification completed in 18.94 seconds.  The result is
`research_results/power_two_unit_log_qubo_r8_quadratic_suffix_validation_fixed.json`.

For `r=9`, the first new Lucas/Mahler phase exposes the next carry.  Combining
the measured `r=8` next-carry expression with the formula above gives the
11-term start

```
e2 + z3*e2 + z4*e4 + z5*e3 + z5*e5
   + e0*e2 + e2*e3 + e3*e5
   + z2*e0 + z4*e0 + e1*e3.
```

The direct test of this particular 11-term candidate is UNSAT at normalized
coefficient bound 512: eight separation rounds exposed 30,962 distinct rows
and Gurobi proved the resulting bounded model infeasible in 90.38 seconds.
Thus the semantic next carry is not itself a sufficient low-coefficient fifth
codebook coordinate, just as at earlier widths.  The negative record is
`research_results/unit_log/r9-a5-quadratic-fixed.json`.

The broader sparse-suffix campaign was subsequently stopped as dominated.
Fixing the first three prefix labels plus the inherited eight-term fourth
formula fixes the complete periodic `r=8` codebook, a family already ruled
out by the earlier unbounded compositional-lift proof.  Its 45-minute branch
search had no incumbent and could only have rediscovered that known negative
result.  The direct bounded negative experiment remains reproducible as
`scripts/run_unitlog_r9_quadratic_fixed.sh`; a viable `r=9` search must permit
at least two old state coordinates to be relearned together.

The transition synthesizer now permits exactly that joint relearning.  At
width `r`, every target state coordinate may be a sparse quadratic GF(2)
formula over the new visible bits, every coordinate of the learned `r-1`
state, and the semantic `lucas`, `old_carry`, and `carry` phase signals.
Consequently the solver is no longer committed to a literal nested codebook:
it may change the gauge of the complete state while appending the new phase.

`scripts/analyze_unit_log_transitions.py` fits this same transition algebra
between already certified widths.  It confirms that literal prefix nesting
was never a universal invariant: the `r=6 -> r=7` transition complements
`a0`, preserves `a1`, and adds a sparse `a2`, whereas `r=7 -> r=8` preserves
all three old coordinates and adds a sparse `a3`.  This is direct empirical
support for an alternating, phase-boundary state recurrence rather than a
single stationary suffix rule.

An exact full-domain regression fixed these transition masks to the known
`r=7 -> r=8` recurrence.  All 65,536 lifted assignments were imposed at
once; presolve removed every integer variable, and exhaustive verification
accepted the resulting four-state, 16-variable QUBO in 33.41 seconds.  The
certificate is
`research_results/power_two_unit_log_qubo_r8_transition_validation_full.json`.
The first non-dominated `r=8 -> r=9` campaigns are reproducible as
`scripts/run_unitlog_r9_joint_transition.sh` (counterexample separation) and
`scripts/run_unitlog_r9_joint_transition_full.sh` (full domain).  They leave
all five target coordinates free, limit each to eight transition monomials,
and merely use the four identity state coordinates plus `old_carry` as a MIP
start.  The full-domain form is preferred on the large-memory server because
the `r=8` regression showed that repeated model reconstruction can dominate
the separated formulation.

The first full-domain run had not found an incumbent after 35 minutes and
remained in root processing with roughly 1,200 fractional integer variables.
This is not a negative structural result: the job had not explored a single
branch-and-bound node.  Auditing the transition dictionary exposed substantial
avoidable degeneracy.  At `r=9`, its 232 quadratic monomials induce only 169
distinct nonzero truth columns on the 128 valid graph rows, and their complete
GF(2) span has rank 71.  Five raw masks therefore used 1,160 binaries to
describe only 355 independent Boolean choices.

The search now optionally replaces that dictionary with an exact GF(2) column
basis.  This does not restrict the quadratic transition family: every raw
monomial is translated to its coordinates over the retained basis.  It also
removes the premature eight-term restriction.  Formula density affects only
the offline description of a codebook, not the final QUBO variable count, so
sparsity should be optimized after finding a certificate.  A full-domain
`r=7 -> r=8` regression reduced 172 raw features to rank 43 and reproduced the
known certificate exactly in 32.24 seconds; its record is
`research_results/power_two_unit_log_qubo_r8_transition_basis_validation.json`.
The reduced `r=9` outer-separation and full-domain campaigns are launched by
`scripts/run_unitlog_r9_transition_basis_outer.sh` and
`scripts/run_unitlog_r9_transition_basis_full.sh`, respectively.

The reduced jobs did not resolve the conjecture.  The five-auxiliary outer
model timed out after 12 hours and 25,927 branch-and-bound nodes with no
incumbent in its third strengthened round.  It had added 47,779 distinct
counterexample rows.  The exact timeout record is
`research_results/unit_log/r9-a5-transition-basis-outer.json`.  A
six-auxiliary phase-boundary variant likewise found two easy partial
candidates, rejected both by exhaustive separation, and then entered a long
branch search without an incumbent.  These are computational failures, not
UNSAT certificates.

To calibrate that evidence,
`scripts/run_unitlog_r8_transition_basis_control.sh` asks the same free-state
formulation to rediscover the already-known `r=8` solution without fixing its
four formulas.  It timed out after one hour, 2,682 nodes, four separation
rounds, and 19,423 counterexample rows, despite the known certificate lying
inside its exact rank-43 transition space.  Its record is
`research_results/unit_log/r8-a4-transition-basis-control.json`.  Therefore
lack of an `r=9` incumbent cannot be interpreted as a lower bound: the
indicator MILP itself demonstrably has a discovery barrier on a
known-satisfiable instance.  Further long runs of this formulation are not a
sound way to adjudicate the recurrence; a decomposition, SAT-style, or
constructive state search is required.

#### Semantic-core closure for modular squaring

The exact square-codebook CEGAR solver can now activate only a selected set of
semantic input fibers while retaining global nonnegativity and invalid-row
separation on the complete lifted Boolean domain.  After a core is solved, it
enumerates every omitted valid fiber and promotes those that already contain a
zero-energy witness.  Compatible Farkas clauses and lifted witnesses can then
seed the next extension without treating omitted fibers as invalid.

For square 29 with input radix `(1,1,1,4,7,14)`, output radix
`(5,7,13,15,18)`, and one auxiliary, a 20-fiber core closed 22 of the 29
semantic fibers.  Energy-gap growth then reached 24 verified fibers; the next
25-fiber extension remains a search problem.  These are partial certificates,
not catalog entries, but they replace the earlier monolithic 7,926-conflict
timeout with a monotone, inspectable frontier.  The runner and exact records
are `scripts/grow_modular_square_semantic_core.py` and
`research_results/fixed_modular_qubo/square29_core_growth_20260801`.

The same lesson informs fixed-product catalog searches: unequal left/right
radices and successful ground-state geometry are now ranked explicitly.  The
renewed Gurobi width-ten campaign covers prime 83, the missing 81 classes 3
and 9, and the missing 128 classes 2, 4, 8, and 16.  Its results remain subject
to exactification, exhaustive verification, and the catalog variable-ratio
policy.

The same partial-semantic machinery now applies to fixed modular products,
not only squares.  For modulus 83, target 1, three predicted width-nine
radices are being tested with 24 inverse fibers at a time.  The first four
cores were exact `core_sat` results.  They initially closed only their required
24 fibers, but witness-preserving growth on
`(1,1,1,1,1,6,11,21,40)` reached 27 fibers after requiring 26: its second
extension closed one additional inverse pair automatically.  A second radix
reached 26/82.  These are not catalog entries, but they demonstrate a
strictly more compact width-nine route than waiting only on the width-ten
global campaign.  A `core_unsat` subset would eliminate its complete radix;
only a verified 82-fiber result may be promoted.

The general-multiplication radix controls add an important search rule for
this catalog: repeated radix weights are not interchangeable coordinates.
Forcing coefficient symmetry between duplicate weights makes a related full
3-by-3 multiplication instance exactly UNSAT even though unrestricted
partial cores continue to grow.  Duplicate weights provide labelled
contextual state, so modular basis ranking may canonicalize weight *lists*
but must not quotient the corresponding Boolean coordinates inside the QUBO.

An intended multiway continuation was initially ineffective because
`branch_modular_product_semantic_core.py` appended the gap score outside its
loop and consequently launched only the final missing residue.  The corrected
and regression-tested ranker now returns every missing left fiber.  Even that
single accidental branch increased the first radix to a 29/82 closure; the
fixed campaigns branch six lowest-gap and two highest-gap residues from
29/82 and 26/82 respectively.  The broad width-ten campaign has completed
188 of 3,584 trials (90 timeouts and 98 unresolved) without a full SAT result
at this snapshot.

A second correction matters specifically for the composite/nonunit gaps.
Earlier growth marked a left residue covered when *any* compatible right
residue had zero energy and ranked it by the cheapest such partner.  That is
valid for prime unit targets, where the right residue is unique, but not for
`81,k=3/9` or even targets modulo 128.  Growth now marks a left residue
covered only when every semantic partner is closed and ranks it by the
largest of their individual minimum energies.  A regression at modulus 9,
target 3 checks the three-right-partner case.

The geometric-domain radix ordering gives the first immediate payoff.  A
12-fiber exact core for `81,k=9` with radix
`(1,2,3,3,3,3,9,18,39)` automatically closed 28 fibers; its first corrected
growth step closed 36.  For `128,k=4`, radix
`(1,2,3,7,9,17,32,57)` closed 21 from 12 and then advanced through 24, 26,
28, and 30 fibers in four one-iteration steps.  These are still partial
faces, not catalog entries, but they validate both the new ranking and the
nonunit growth semantics on the two highest-priority missing families.

The implementation and reproducible runners are
`scripts/search_modular_codebook_cegar.py`,
`scripts/run_remote_mod83_semantic_cores.sh`, and
`scripts/grow_modular_product_semantic_core.py`.  Multiway continuation uses
`scripts/branch_modular_product_semantic_core.py`.

Nonunit continuation can also operate at exact `(left,right)` granularity via
`--semantic-pairs` and `--granularity pair`.  This avoids forcing every right
partner of a newly added left residue in one step.  Starting from the
39-fiber `128,k=4` face, the pair-level chain reached 41 fibers in two
one-iteration extensions.  Left-level and pair-level growth are both retained
because their different closure cascades are useful branch heuristics.
The strongest recovered snapshots are summarized under
`research_results/fixed_modular_qubo/geometric_frontier_20260801`.  The
`81,k=9` pair-level chain has reached 47 fibers; its preceding 46-fiber face
had maximum coefficient 31, showing that coefficient polishing should remain
secondary to semantic completion.

#### Exact unit-log factoring reference compiler

`get_power_two_unit_log_factoring_qubo` is now a complete factoring
constructor rather than a coordinate-only modular relation. It fixes one
`p mod 4` branch; the target determines the corresponding `q mod 4` branch.
Running both branches covers every odd factorization.

The reference interface uses shrinking Hensel states

```
R_j = 1 + 2**(j+2) * t_j
```

and takes exponent bit `j` from the low bit of `t_j`. For
`c_j = 5**(-2**j)`, multiplication by `c_j` when that bit is set gives an
exact linear congruence after witnessing the products of the selector with
the remaining state bits. Each product uses the standard nonnegative AND
penalty and each congruence is squared. Consequently every component is
nonnegative and energy zero proves the complete binary-to-unit-log trace.

Two factor traces produce exponents `e_p` and `e_q`. The final square enforces

```
e_p + e_q = log_5(abs(N)) mod 2**(r-2).
```

The sign classes enforce the `C2` component. With `r >= pbits + qbits`, both
products are below `2**r`, so modular equality is ordinary integer equality.
This closes the earlier decoder/range loophole.

The object retains the sum-of-squares QUBO in a factored representation.
Small cases can be expanded to the project's ordinary sparse `(u,v) -> Q`
mapping with `to_bqm`; cryptographic cases are evaluated without allocating
their cubic number of repeated term occurrences. Exhaustive small tests
compare factored and expanded energies. Fixed random-prime witnesses have
also been generated and checked at every requested scale:

| target bits | variables | auxiliaries | expanded occurrence bound |
|---:|---:|---:|---:|
| 128 | 44,105 | 43,977 | 10,180,685 |
| 256 | 178,351 | 178,095 | 83,025,737 |
| 1,024 | 2,875,941 | 2,874,917 | 5,387,899,157 |
| 2,048 | 11,518,945 | 11,516,897 | 43,204,678,885 |
| 4,096 | 46,106,645 | 46,102,549 | 346,049,925,293 |

Thus the reference compiler proves the architecture but is not the desired
construction: sequential Hensel state makes its variable count quadratic
and its raw coefficients extremely large. It is now the correctness oracle
for a drop-in compact trace backend.

The compact MILP search has also gained a triangular prefix constraint.
Every exponent-seven row contains the exact exponent-six relation on its low
four input/output bits. Fixing the first two auxiliary colors to the verified
exponent-six certificate left only one new color bit per valid row, cutting
the exponent-seven selector choices from eight to two. That search closed
exponent seven with three auxiliaries. Its exact codebook is now the prefix
for exponent eight, again leaving only one new color bit per valid row.
A result is still admitted only after integer exactification and exact
exhaustive verification.

The implementation, tests, and reproducible measurements are in
`sat_qubo/unit_log_factoring.py`, `tests/test_factoring_qubo.py`,
`scripts/benchmark_unit_log_factoring.py`, and
`research_results/unit_log_factoring_scaling.json`.

### p=83 residual-census correction and auxiliary control

The exact iteration-390 census found 166, 2,078, and 21,454 fresh balanced
coordinate-flip trades at half-sizes three, four, and five.  Those raw counts
are not a width-growth law.  On the same master model, the corresponding
one-sided subset enumerations total 603,600, 8,396,758, and 99,380,970.  Their
13.9x and 11.8x growth exceeds the obstruction-count growth of 12.5x and
10.3x.  The census therefore shows a large obstruction family at one model,
but not increasing obstruction density with half-size or prime width.

The uncapped batch-4,096 continuation supplies the more relevant temporal
measurement.  Mean exact fresh trades per fully scanned candidate over eleven
complete 16-candidate windows fell from 1,473.8 through 835.0, 742.3, 644.4,
563.9, 525.9, 511.2, and 471.8 to 482.9, 478.8, and 457.1; the following
partial window averaged 457.2.  The roughly 69% decline falsifies a flat-at-
1,200 reading, while the last four complete windows supply the first credible
evidence of a positive h3--h5 plateau.  This remains neither a p=83
certificate nor a lower bound.

The plateau changes the useful next family.  Coordinates are now tried in
increasing exact subset-enumeration cost within each half-size.  The first
late-checkpoint h3--h6 iteration then learned the full 4,096-clause batch in
49.2 seconds: 12 h3, 185 h4, 1,569 h5, and 2,330 h6 trades.  Thus h6 supplied
56.9% of the batch and restored cap saturation.  The old h6 control had never
reached h4--h6 because a priority family fired on every candidate, so it was
not a test at this late plateau.  Six of the first eleven new events reached
the 4,096 cap and five were cycle short-circuits; h6 supplied 16,298 of the
24,576 clauses learned by the full scans (66.3%), at 50.7 seconds per full
iteration.
The new bounded pilot and artifacts are
`scripts/run_remote_p83_h6_cheapest_coordinate_pilot.sh` and
`research_results/fixed_modular_qubo/p83_h6_cheapest_coordinate_20260804/`.

The first longer snapshot does not yet define an h6 floor.  Through iteration
645, 35 of 55 events reached the cap.  Over the latest three complete windows,
28 of 34 full scans were capped and only six were exact below-cap counts,
averaging 3,835.7.  The plateau curve therefore records h5 as an uncensored
candidate at weighted mean 473.4 and h6 as `right_censored`.  The comparison
is generated by `scripts/summarize_recognizer_plateau_curve.py` into
`research_results/fixed_modular_qubo/p83_recognizer_plateau_curve_20260804.json`.
Two further two-hour h6 rounds are queued by
`scripts/run_remote_p83_h6_cheapest_followon.sh`.
Continuation logs now append rather than overwrite, and the follow-on
regenerates both trajectories plus the censoring-aware plateau curve after
each round.

The h6 continuations subsequently reached iteration 871 and 1,004,329 total
clauses without closure.  They learned 835,491 exact clauses; 148 of 210
multi-clause scans were still capped, and the last four complete windows had
an uncensored weighted mean of 3,736.4.  There is no low h6 plateau in this
run.  The h5-only ranked runs behaved differently: neither hit its cap and
their latest partial windows fell to about 318 and 316 clauses.  The former
430--480 h5 estimate was therefore a temporary level, not a terminal floor.

An affine-checksum construction now bypasses this enumeration.  If all
selected rows obey `a.x = c (mod q)`, all `a_j` are nonzero, and `q` does not
divide `h`, a balanced coordinate-flip trade of half-size `h` is impossible:
equality outside the flipped coordinate would force `h*a_j = 0 (mod q)`.
The vectorized search in `scripts/search_affine_checksum_codebook.py` found
q=11 certificates on the p=71, 73, 79, and 83 radices after 15, 0, 0, and
10,073 trials.  It protects every half-size not divisible by 11, including
the searched sizes one through ten.  Half-size is a row count, not a
coordinate count; possible size-11 multiples remain.  The
`search_modular_codebook_cegar.py` search now validates and consumes
these certificates, restricts every semantic group to the hyperplane, and
skips the proven-impossible recognizer families.  For p=83 the q=11
restriction reduced precomputed pair/subcube clauses from 9,232 in the q=7
codebook to 1,860.  Exact separator searches are running under
`research_results/fixed_modular_qubo/p83_affine_checksum_20260804/` and
`p83_affine_checksum_q11_20260804/`.

The checksum is a sound codebook restriction, not yet a completed leaf: its
hyperplane contains valid witnesses but may also contain invalid rows.  The
current Gurobi theory solves test whether the restricted witness set has a
quadratic separator.  Its scaling value is already exact, however: one
O(d)-size invariant replaces a balanced-trade library whose direct size-h
enumeration is combinatorial.

The exact theory oracle now also supports `--theory-cut-batch`.  It starts
without the `2^d` global inequalities, adds only the most violated Boolean
rows, and persists them across master assignments.  A numerical Gurobi
Farkas support is checked as an unbounded SciPy LP on that explicit subsystem
before it is learned, so coefficient bounds cannot make a clause unsound.
For p=83, four batches of 512 rows sufficed to refute the first codebook.  The
first ten conflicts then took 3.52 seconds total (0.21--0.84 seconds per
theory call), compared with about 22 seconds for the former full SciPy
confirmation plus 18 seconds in the redundant dynamic cycle scan.  The active
runner is `scripts/run_remote_p83_affine_checksum_q11_cut_fast2.sh`, with
artifacts under `p83_affine_checksum_q11_cut_fast2_20260804/`.

The constructor now has a factorized search path.
`search_checksum_factorized_dp` propagates only reachable
`(residue mod p, checksum mod q)` states for the left and right operands and
joins them on valid product fibers.  It uses polynomial state space rather
than enumerating `2^(m_L+m_R)` combined rows.  The original p=83 q=11 result
is reproduced at the identical trial 10,073 in about one second.

Two width controls succeeded after explicitly optimizing radix entropy.  At
p=521, a 13-digit radix with 12--19 representations per residue produced a
26-variable, q=13 checksum codebook covering all 520 inverse fibers on the
first coefficient vector.  At p=4093, a 17-digit radix with 23--42
representations per residue produced a 34-variable, q=17 codebook covering
all 4,092 inverse fibers on the first vector in 10.8 seconds.  Artifacts are
`affine_checksum_dp_p521_uniform_q13_20260804.json` and
`affine_checksum_dp_p4093_q17_20260804.json`.  They are not QUBO leaves: the
remaining task is an exposed quadratic separator without a `2^34` scan.  The
checksum excludes all half-sizes not divisible by q, not every possible row
count.

For the known p=31 six-upper/six-lower quotient circuit, exact syndrome DP
returns `exact_unsat`: no all-nonzero q=11 checksum hyperplane contains all
six upper rows.  This kills that specific higher circuit in its quotient
coordinates, but is not a theorem about the full higher-circuit alphabet.

Coefficient quality is now part of the same oracle rather than a later
polish.  The persistent cut LP can minimize either the L-infinity or L1 norm,
then attempts bounded-denominator integer reconstruction and exhaustive
Boolean verification.  The generic seven-bit runners are
`run_remote_affine_checksum_q11_fast.sh` and
`run_remote_affine_checksum_q11_csp.sh`.  Active q=11 campaigns cover p=71,
73, 79, and 83; initial exact theory conflicts take roughly 0.4--4.4 seconds
even for the 1,048,576 global rows at 20 variables.  No leaf is promoted
until reconstructed integer coefficients pass full verification.

The recognizer ladder is a catalog-discovery mechanism, not yet the desired
generator.  Direct half-size-h enumeration scales as roughly `binomial(p,h)`,
which is exponential in the bit-width of p even when h is bounded.  A p=83
closure would justify applying the ladder selectively to nearby primes; it
would not prove that the same offline search reaches every 12-bit prime or
that the final CRT construction is uniformly `O(n)`.

The suggested p=13 "relaxed" experiment is not discriminating because p=13
already has a zero-auxiliary exact leaf.  More auxiliary bits also do not
relax the required semantic ground-state separation; they replace one
quadratic by a lower envelope of quadratics.  A bounded p=83 control tested
one auxiliary over two fixed p=67-ranked codebooks on the leading radix.  Both
arms reached 900 seconds without verified coefficients, with 41,041 and
32,847 active rows.  These are timeouts, not UNSAT results and not statements
about a free codebook.  They do show that the claimed seconds-scale auxiliary
escape does not occur on these two natural transferred codebooks.  The runner
and records are `scripts/run_remote_p83_fixed_codebook_one_aux_control.sh` and
`research_results/fixed_modular_qubo/p83_fixed_codebook_one_aux_control_20260804/`.

Both leading zero-auxiliary radices also have independent exact batch-4,096
continuations.  Their runner now seeds checkpoints only when absent, preventing
a repeated invocation from silently replacing progress with the older ranked
snapshot.  Two further non-overlapping four-hour rounds are queued by
`scripts/run_remote_p83_ranked_smallside4096_followon.sh`.
