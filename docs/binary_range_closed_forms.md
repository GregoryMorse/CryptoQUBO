# Closed-form QUBOs for binary ranges

This note separates two questions that are easy to conflate:

1. construct a QUBO for every binary interval without a solver;
2. characterize the globally minimum number of auxiliary variables.

The nested endpoint construction below answers the first question.  The
sparse cutoff theorems answer the second question for an infinite one-sided
subfamily and produce many globally minimal two-sided instances.  They do not
yet give a closed-form global minimum for every pair of endpoints.

## One-sided ranges and cutoff bits

Let `X` be an unsigned `n`-bit integer and consider

```text
0 <= X < c.
```

Index input bits from the least-significant position.  If

```text
c = 2^r + 2^s,  r > s,
```

then the following QUBO has no auxiliaries:

```text
Q = sum(x_i for i > r) + x_r * sum(x_i for s <= i < r).
```

Every summand is nonnegative.  It is zero precisely below `c`.

This generalizes the one-set-bit case and proves the forward half of the
following classification.

**Theorem.** The relation `0 <= X < c` has a zero-auxiliary ideal QUBO if and
only if `popcount(c) <= 2`.

For the reverse half, choose any three set positions of `c`, fix every other
input coordinate so that the selected three-dimensional subcube contains
seven values below `c` and only its all-one corner at or above `c`.  The
alternating sum of a degree-two polynomial on a three-cube is zero.  Thus a
quadratic that vanishes on those seven vertices must also vanish on the
eighth.  It cannot expose the range.

### Three set bits

Write the selected positions as `r > s > t` and introduce one auxiliary
`z = x_r*x_s`.  With

```text
P_and(u,v,z) = u*v - 2*u*z - 2*v*z + 3*z,
```

an exact formula is

```text
Q = sum(x_i for i > r)
  + x_r * sum(x_i for s < i < r)
  + z   * sum(x_i for t <= i < s)
  + P_and(x_r, x_s, z).
```

All terms are nonnegative.  The zero-auxiliary theorem makes this one
auxiliary globally optimal.

### A consecutive lower run

Suppose all selected positions below the leading position form one
consecutive run.  The only high-degree comparison branch is then the positive
monomial in the selected bits.  If `S` is their match count, choose
two-complete weights with total `d-2`, where `d = popcount(c)`, and put

```text
A(z) = sum(weight_j*z_j)
M_d  = (S-A(z))*(S-A(z)-1)/2.
```

The adjacent root pairs cover match counts `0..d-1`, but never the rejected
all-one count `d`.  This uses

```text
floor(log2(d-1))
```

auxiliaries, the minimum possible within a consecutive-pair monomial
construction.

For `d=4`, the explicit monomial gadget is

```text
M_4(y,z) = sum(y_i*y_j for i<j) - 2*z*sum(y_i) + 3*z.
```

The four-set-bit case has a complete all-width classification: one auxiliary
is possible exactly when the three least-significant selected positions are
consecutive.  The formula above proves the constructive direction.  Otherwise
`binary_prefix_four_set_bit_trade_core` returns an explicit coefficient-free
impossibility certificate.  A gap between the lowest two selected positions
gives seven trades; when only the next gap is present, three trades suffice.
Every trade is a four-versus-four exact quadratic moment identity with its
chosen side below the cutoff and its opposite side reaching the rejected
tail.  Across the odd-size core every chosen row occurs evenly.  The required
one-bit XOR syndromes therefore sum to `0 = 1`.

Consequently the exact classification through four set bits is

```text
mu([0,c-1]) = 0,  popcount(c) <= 2
              1,  popcount(c) = 3
              1,  popcount(c) = 4 and the lowest three positions are consecutive
              2,  popcount(c) = 4 otherwise.
```

The finite GF(2) audit through seven input bits gives success/failure counts
`3/2`, `6/9`, and `10/25` at widths five, six, and seven, with no exceptions;
it is now a regression check for the symbolic theorem rather than its proof.

## Arbitrary cutoffs and intervals

`binary_prefix_nested_qubo(bits, cutoff)` handles every cutoff.  When the
sparse theorem does not apply, it stores successive selected-bit prefix
conjunctions and penalizes each lexicographic comparison gap.  It uses `t-2`
auxiliaries for a cutoff with `t` set bits and has small integer coefficients.

For a two-sided interval, complementing all input bits gives

```text
X >= lower  <=>  complement(X) < 2^n-lower.
```

`binary_range_nested_endpoint_qubo(bits, lower, upper)` sums the lower and
upper closed-form comparisons.  Before doing so, it identifies as many
endpoint auxiliary coordinates as possible.  It tries coordinate
permutations and complements and keeps an identification only if every value
inside the interval has compatible zero labels.  Coefficients are then
obtained by exact quadratic interpolation.  This step is finite Boolean
compatibility, not SAT, LP, MILP, binary addition, or slack arithmetic.

`binary_range_sparse_endpoint_qubo` restricts both endpoints to the compact
sparse/run formulas.  For the complete six-bit range census it:

- constructs and exhaustively verifies 1,036 of the 2,080 intervals;
- exactly matches the coefficient-free trade lower bound on 290 intervals;
- improves 46 older checked-in constructions by one auxiliary, with every
  improvement also matching the trade lower bound;
- automatically reduces `[1,62]` from two independent 2-auxiliary corner
  gadgets to a verified 3-auxiliary QUBO by sharing one coordinate.

The exact audit is in
`research_results/atom_qubo/binary-ranges-6bit-closed-form-audit.json`.

## What the formulas do not yet explain

The globally optimal six-bit slices can have zero sets containing 15--27
scattered input values.  They are not merely dyadic prefixes.  Two natural
closed-form hypotheses were checked exhaustively and falsified:

- assigning canonical dyadic blocks to affine auxiliary labels fails for all
  hard exact three-auxiliary examples, even after all `8!` label orderings;
- covering endpoint-prefix mismatch vectors by affinely labelled unit boxes
  is insufficient: some exact 3-auxiliary intervals need at least nine such
  boxes although a general QUBO has only eight labels.

The obstruction is the shared-Hessian condition.  Every fixed auxiliary label
may change only the affine part in the input bits; every label shares the same
input--input quadratic coefficients.  Optimal encodings merge comparator
branches through that common quadratic face.  Endpoint block counts or
popcounts alone therefore cannot determine the global minimum.

The remaining theorem target is a recursive description of those shared
quadratic faces.  The cutoff-bit formulas provide the first nontrivial base
cases and a solver-free universal fallback, while the trade machinery remains
the exact lower-bound check.
