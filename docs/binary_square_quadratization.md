# Direct binary-square quadratization

This experiment studies the non-modular relation

\[
  x^2=y,\qquad 0\le x<2^w,\quad 0\le y<2^{2w}.
\]

It is a useful diagnostic for scalable quadratization because squaring has an
exact least-significant-first column recurrence:

\[
 c_k + [2\mid k]x_{k/2}
     + \sum_{\substack{i<j\\i+j+1=k}}x_i x_j
   = y_k + 2c_{k+1}.
\]

The diagonal terms are linear and every off-diagonal product is doubled.
Unlike an arbitrary truth table, candidate auxiliaries can therefore be
compared with partial products, column totals, and carry thresholds.

## Exact small-width results

All rows below were checked on the complete lifted Boolean cube.  Coefficient
metrics use an L1-minimized exact integer QUBO, except that the width-five
representative is the sparser member of the same optimal-L1 face.

| input width | semantic variables | auxiliaries | total variables | max \(|q|\) | nonzero coefficients |
|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 0 | 3 | 2 | 4 |
| 2 | 6 | 0 | 6 | 2 | 12 |
| 3 | 9 | 0 | 9 | 6 | 24 |
| 4 | 12 | 1 | 13 | 11 | 65 |
| 5 | 15 | 2 | 17 | 307 | 116 |

The counts through width five are consistent with \(w-3\) auxiliaries, but
five cases are not an induction.

## A genuinely nested 4-to-5 lift

The historical width-five solver output used two unrelated truth columns.
Fixing the width-four coordinate and searching only for one new coordinate
instead produced an exact width-five QUBO in 19 seconds.

The retained coordinate is

\[
 a_0=1\iff x\bmod 8=5.
\]

On the valid square graph it has the much more revealing quadratic form

\[
 a_0=x_2y_3.
\]

Because low square bits do not depend on higher input bits, this is a
width-independent visible product, not an arbitrary label copied from the
smaller solve.

The newly discovered coordinate also has a quadratic expression on the valid
graph (all bit indices are LSB-first):

\[
\begin{aligned}
a_1={}&x_4y_8\oplus x_4y_7\oplus x_4y_0
       \oplus x_3y_6\oplus x_3y_5\oplus x_3y_0\\
    &{}\oplus x_2y_4\oplus x_2y_3
       \oplus x_0y_0\oplus y_7y_5.
\end{aligned}
\]

This identity describes the witness coordinate only on valid squares.  Values
away from the graph are gauge choices because the QUBO quantifies over every
auxiliary assignment there.

The nested solution improves the recovered historical width-five codebook:

| codebook | auxiliaries | max \(|q|\) | nonzeros |
|---|---:|---:|---:|
| historical free labels | 2 | 1589 | 135 |
| nested structural lift | 2 | 307 | 116 |

The exact certificate is in
`research_results/binary_square/structural_lift_4_to_5.json`.

## What transferred and what did not

The important family property is not that a solver's auxiliary number keeps
the same label.  It is that, after permissible coordinate changes, the
smaller codebook is expressible using a bounded set of low visible bits and
can be retained when the width grows.

That property holds for the first 4-to-5 coordinate.  The original historical
width-five pair did not contain the width-four partition under any affine
two-bit recoding, which explains why naïvely comparing its labels suggested no
pattern.

A first width-six experiment retained both structural width-five coordinates
and searched for one new bit.  After reusing 1,965 exact Farkas conflicts, a
20-minute unrestricted continuation reached 2,064 conflicts, 106 coefficient
checks, and 26,282 active lower rows.  Its status remains **unknown**, not
infeasible.

Two literal translations of the ten-term \(a_1\) formula were then tested.
Shifting input indices by one and output indices by either one or two was
exactly excluded, in 40 and 44 seconds respectively.  A search within Hamming
distance four of the two-output-bit shift remained **unknown** at its
180-second bound.  Thus there is evidence for a nested codebook, but not for a
simple stationary translation of its newest coordinate.

The larger structural bank now contains 194 distinct visible quadratic,
column-total, carry-bit, carry-threshold, and carry-equality coordinates.
Every coordinate was exactly excluded as the fixed third bit of the nested
width-five scaffold.  The first 54 centers were also exactly excluded
throughout their complete Hamming-radius-one neighborhoods (65 codebooks per
center).  These are useful exact negative results: neither a single structural
atom nor one exceptional input label repairs the stationary-lift hypothesis.

The learned conflicts are universal for this fixed scaffold.  They can be
merged across shards with
`scripts/merge_binary_square_conflicts.py` and reused by both focused and
unrestricted searches.  This made many later radius-one neighborhoods fall
from several minutes to seconds.

The refinement solver also installs coefficient-free moment-trade conditions.
At width six the square graph has 31 obstructing four-row quadratic trades.
The nested width-five scaffold already distinguishes 24 of them; the remaining
seven become 56 exact parity clauses on the new coordinate.  On the known
4-to-5 lift, the same pruning reduced regeneration from 19 seconds to about
six seconds.

## Joint replacement of the upper coordinates

Fixing all width-five coordinates may be too restrictive even when three
auxiliaries suffice at width six.  The next solver therefore retains only the
width-independent coordinate \(a_0=x_2y_3\), while jointly choosing two new
Boolean coordinates.  It represents

\[
 Q(u,b,c)=Q_0(u)+bL_b(u)+cL_c(u)+q_{bc}bc,
\]

where \(u\) contains the semantic bits and fixed scaffold.  This is the full
quadratic family, not a coefficient ansatz.  A four-color MILP chooses the
witness state on each valid square while row generation enforces global
nonnegativity on all four layers.

As a validation, the method regenerated an exact width-five encoding in
91 seconds.  Exhaustive verification covered the complete lifted Boolean
cube.  That validation used one more auxiliary than the known optimum because
it deliberately exercised both free coordinates; its purpose was to verify
the joint-search machinery before the width-six run.

The joint MILP now uses exact lazy row separation.  Every integer color
incumbent is checked against the complete lifted Boolean cube and violated
lower rows are added without discarding the branch-and-bound tree.  Fixing the
known width-five colors validates this path in 11 seconds, including final
integer reconstruction and exhaustive verification.

For the width-six lift, retaining only \(a_0\) leaves 19 unresolved moment
trades.  A periodic lift of the two width-five joint coordinates was tested
with an increasing number of permitted color-label changes.  Radii zero
through seven are globally infeasible even with unbounded coefficients; each
proof already follows from the initial 4,152 exact lower rows.  Thus this
particular recurrence requires at least eight changed valid-\(x\) labels.
This is a statement about the periodic seed, not an impossibility proof for
three auxiliaries at width six.

A weighted-MaxSAT reformulation now proves the same lower bound more directly.
It minimizes the number of changed valid-\(x\) labels subject only to the exact
moment-trade clauses, and proves that the minimum is eight in 0.09 seconds.
The first minimum-distance codebook was then excluded by an exact Farkas
certificate, showing that the moment conditions are necessary but not
sufficient.

The current search separates the two difficult layers. SAT/MaxSAT chooses the
two complete auxiliary truth columns, while a persistent continuous LP checks
whether some quadratic polynomial exposes that codebook. An infeasible LP
yields an exactly reconstructed Farkas support and hence a learned clause over
codebook labels. A fixed-codebook width-five validation passed exact global
verification; at width six the optimized radius-eight campaign now moves from
one certified conflict to the next instead of making the coefficient solver
rediscover the Boolean search.

## Reproduction

Analyze the checked-in codebook:

```text
python scripts/analyze_binary_square_auxiliaries.py --width 5
```

Regenerate the nested lift and exact QUBO:

```text
python scripts/search_binary_square_structural_lift.py 5 \
  --output research_results/binary_square/structural_lift_4_to_5.json
```

Focused seeded searches use `--seed-support` and
`--maximum-seed-distance`; the latter counts changed labels among the
\(2^w\) valid squares.

Run the less restrictive joint lift:

```text
python scripts/search_binary_square_two_bit_lift.py 6 \
  --scaffold-width 4 \
  --output research_results/binary_square/width6_joint_two_bit.json
```

Run the structurally seeded lazy radius frontier:

```text
python scripts/search_binary_square_two_bit_lift.py 6 \
  --scaffold-width 4 \
  --seed-supports-json \
    research_results/binary_square/two_bit_lift_width5_validation.json \
  --maximum-seed-distance 8 \
  --coefficient-bound 4096 \
  --lazy-separation \
  --output research_results/binary_square/width6_joint_two_bit_radius8.json
```

Run the exact minimum-distance SAT/Farkas search:

```text
python scripts/search_binary_square_multibit_refinement.py 6 \
  --scaffold-width 4 \
  --free-bits 2 \
  --seed-supports-json \
    research_results/binary_square/two_bit_lift_width5_validation.json \
  --optimize-seed-distance \
  --maximum-seed-distance 8 \
  --output \
    research_results/binary_square/multibit_cegar_width6_r8_rc2.json
```

The fixed-witness oracle now also supports `eager_constraints=True`.  For
these small square relations it installs the complete lifted cube in one
matrix constraint, avoiding a long sequence of rediscovered CEGAR cuts.
