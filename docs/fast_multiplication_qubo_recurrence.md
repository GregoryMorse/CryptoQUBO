# Fast multiplication QUBO recurrence

## Scope

This document records a rigorous fallback upper bound. It is **not** the
small-constant QUBO recurrence sought by the multiplication-codebook research,
and it must not be presented as though the learned 3x3 certificate implies the
Harvey--van der Hoeven or NTT construction. Those algorithms do not reproduce
the practical small-width frontier.

The primary target is a direct exact transition family whose instantiated
counts agree with the learned QUBOs: currently `q(3,3) <= 4` and
`q(3,4) <= 7`. The 3x3 lower bound is only three, and the six-auxiliary 3x4
frontier is open, so neither number is presently a proved global optimum. A
claimed recurrence must supply a solver-free nonnegative QUBO tile, reproduce
these base cases, and survive exhaustive projection before it is used for
large-width estimates.

## Conditional upper-bound result

For an `m`-bit word multiplied by an `M`-bit word, with `M >= m`, a
solver-free rectangular construction satisfies

\[
 Q(M,m) \le
 \left\lceil\frac{M}{m}\right\rceil Q(m,m)+O(M).
\]

Split the long operand into `t = ceil(M/m)` little-endian `m`-bit limbs.
Each square subproduct has two `m`-bit limbs.  At output limb `j`, only

\[
 \operatorname{high}(P_{j-1})+
 \operatorname{low}(P_j)+c_j
\]

must be added.  The carry `c_j` is one bit.  Thus the products are stitched
with `O(m)` bounded-fanin gates per block, or `O(M)` in total; they are not
added by `t` separate full-width additions.

If the square multiplier has `Q(m,m)=O(m log m)` physical QUBO variables,
then

\[
 Q(M,m)=O(M\log m).
\]

`compiler/rectangular_multiplication_circuit.py` implements this recurrence.
It inlines renamed square-multiplier DAGs, pads the final long limb with zero,
uses a variable-minimal explicit copy chain for the shared short operand, and
emits the overlapping-limb carry stitch.  It accepts any solver-free square
multiplier expressed as a `GeneralizedGateCircuit`; no SAT, ILP, or coefficient
search occurs during composition. `rectangular_factoring_qubo` compiles that
circuit and fixes all product wires to a supplied target `N`; its exhaustive
two-bit test proves that the projected zero set is exactly `a*b=N`.

The tests exhaust every `2 x M` product for `2 <= M <= 7`, compile the
composed circuits to QUBO, and check the linear stitching and bounded
coefficient behavior.

## Two square engines

### Bounded-fanin circuit engine

Harvey and van der Hoeven prove `O(n log n)` integer multiplication and state
that their main results also hold in the Boolean-circuit model.  A
bounded-fanin multiplication circuit with `S(n)` gates compiles to an exact
QUBO with `O(S(n))` variables:

- every gate relation has a constant-size nonnegative QUBO penalty;
- internal gate outputs are physical QUBO variables;
- fixing the product wires to a target integer turns multiplication into
  factoring without changing the asymptotic count;
- a copy chain/tree bounds fanout, so summed biases and graph degree do not
  silently grow with the rectangular block count.

Consequently their circuit upper bound plus the rectangular recurrence gives
a rigorous solver-free `O(M log m)` logical-variable upper bound.  With a
constant-degree circuit family it also gives `O(M log m)` nonzero couplers and
bounded unscaled coefficients.

This is an existence/construction theorem, but it is not yet the practical
engine in this repository.  The Harvey--van der Hoeven algorithm is explicitly
aimed at the asymptotic bound rather than small constants.  Implementing it
would not be a sensible first D-Wave experiment.

### QUBO-specific NTT equality engine

QUBO offers a simpler alternative because multiplication by a *constant* is
linear arithmetic.  For canonical residues modulo `p`, a fixed NTT twiddle
can be enforced by

\[
 c x-y-pq=0,
 \qquad
 (c x-y-pq)^2.
\]

This is already quadratic and introduces only the quotient/output bits; it
does not create one witness per bit product.  Modular addition and subtraction
are the analogous single-square relations.  Only the pointwise products of
two variable transform values need schoolbook partial-product witnesses.

Choose limb size `b=Theta(log n)`, transform length
`L=Theta(n/log n)`, and residue width `k=Theta(log n)`.  There is an
unconditional way to choose a sufficiently large `L`-friendly prime without
assuming a convenient infinite family.  Starting with modulus `L`, apply
Linnik's theorem a fixed number of times to the progression `1 mod q`, each
time multiplying `q` by the prime just found.  After three steps the final
prime is larger than `L^4`, is still `1 mod L`, and is polynomially bounded in
`L`.  It therefore has `Theta(log n)` bits and exceeds the
`O(L*2^(2b))` convolution bound when `b` is chosen just below `log2(L)`.
This theoretical prime selection has terrible constants; at practical widths
one simply searches for a much smaller NTT-friendly prime or uses a few CRT
primes.  The logical-variable recurrence is

\[
 Q_{NTT}(n)
 =O(L\log L\,k)+O(Lk^2)+O(Lk)
 =O(n\log n).
\]

The terms are, respectively, forward/inverse butterflies, pointwise
`k`-bit products, and CRT/carry normalization.  The exact local atoms now
implemented in `compiler/arithmetic_relation_tiles.py` are:

- `modular_constant_multiplication_tile`;
- `modular_addition_tile`;
- `modular_subtraction_tile`;
- `modular_variable_multiplication_tile`.

They use bounded redundant binary weights, so every bit pattern denotes a
value in the required residue or quotient interval.  Exhaustive tests certify
the linear atoms and projected exhaustive tests certify the variable-product
atom.

This NTT route has the desired variable asymptotic but a different hardware
tradeoff. Each squared `k`-bit equality forms a logarithmic-degree clique,
giving `O(n log^2 n)` transform couplers, and fixed-twiddle coefficients can
be polynomially large. The current `modular_variable_multiplication_tile` is
also a *dense* global-balance pointwise atom; using it throughout gives a
worse term bound. Achieving the stated sparse pointwise term count requires a
bounded-degree carry/circuit multiplier at each NTT point. Radix splitting can
reduce coefficient magnitude, but it spends extra variables and couplers.

Most importantly, NTT is not a useful base case. Optimizing the limb width and
choosing the smallest searched prime above the convolution bound gives the
following logical-variable estimates. The multiplication column fixes the
`2n` product bits, as in factoring; the square column also fixes its product.
They are estimates of the direct equality construction, not measured catalog
entries.

| operand width `n` | NTT multiply/fixed product | NTT square/fixed product |
|---:|---:|---:|
| 4 | 403 | 266 |
| 5 | 608 | 392 |
| 6 | 610 | 393 |
| 7 | 855 | 538 |
| 256 | 77,692 | 45,595 |
| 512 | 176,047 | 104,248 |
| 1,024 | 395,755 | 236,082 |
| 2,048 | 881,186 | 529,139 |
| 4,096 | 1,952,402 | 1,178,721 |

At 256-bit factors, the selected prime is about `6.9e10`; at 4096 bits it is
about `1.1e12`. A naive squared twiddle equality can consequently span a
coefficient range on the order of `p^4`, roughly `1e43`--`1e49` in this
table. That is unusable on an analog annealer even before minor embedding.
The NTT construction is therefore an asymptotic proof/fallback, not a current
practical competitor through 4096 bits.

## Direct CRT-coordinate construction

`compiler/crt_tree_multiplication_qubo.py` now supplies a substantially
smaller exact `O(n log n)` construction.  It is not an estimate and invokes no
solver.  Choose consecutive primes `p_i` until

\[
 P=\prod_i p_i > 2^n-1,
\]

where `n` is the full product width.  For each exposed integer word `x`, add a
bounded residue word `r_i` for every prime.  With CRT idempotents

\[
 E_i=(P/p_i)(P/p_i)^{-1}\pmod {p_i},
\]

one equality

\[
 x-\sum_i E_i r_i+Pq=0
\]

simultaneously proves that every `r_i` is the residue of `x`.  The quotient
`q` needs only `O(log n)` bits: its maximum is bounded by
`sum_i E_i(p_i-1)/P`.  The residue coordinates have total width
`sum log(p_i)=O(n)`.  This replaces the old flat construction's separate
full-width division for every prime.

At a leaf, expose each cross-product of residue bits with an exact AND
penalty, then put their weighted sum directly in

\[
 r_{a,i}r_{b,i}-r_{z,i}-p_iq_i=0
\]

or replace `r_z` by the fixed target residue.  No Wallace carries are needed
because the squared equality is already a QUBO in the exposed products.  A
leaf of width `k_i` costs `k_i^2+O(k_i)` variables.  The prime number theorem
gives `O(n/log n)` leaves of maximum width `O(log n)`, while
`sum k_i=O(n)`, hence

\[
 Q_{CRT}(n)=O(n)+\sum_i O(k_i^2)=O(n\log n).
\]

Soundness is deterministic.  Zero energy implies `a*b-z` (or `a*b-N`) is
divisible by every pairwise-coprime leaf modulus, hence by `P`.  Its absolute
value is smaller than `P`, so it is zero.  Conversely the constructor emits a
zero-energy witness for every valid product.

The exact planner gives these counts for an `n`-bit target and two `n/2`-bit
factors.  The general column exposes an additional `n`-bit output.

| product width `n` | fixed `a*b=N` | general `a*b=z` |
|---:|---:|---:|
| 64 | 652 | 796 |
| 128 | 1,458 | 1,743 |
| 256 | 3,014 | 3,561 |
| 512 | 6,527 | 7,609 |
| 1,024 | 13,861 | 15,996 |
| 2,048 | 29,637 | 33,880 |
| 4,096 | 63,039 | 71,477 |

These are real variable counts, but they expose the remaining hardware
tradeoff.  A global CRT equality is a clique and its coefficients contain
`P`; at large widths it must not be materialized as a dense matrix.  The
module therefore also retains a balanced product-tree mode, which spends more
variables to localize the equalities.  Neither mode yet gives simultaneously
quasi-linear couplers, bounded degree, and annealer-sized coefficients.  The
catalog's zero-auxiliary radix leaf relations can remove most leaf-product
variables as it expands, but coefficient-controlled CRT reconstruction is a
separate next step.

### Reconstruction component decomposition

The compiler now retains exact `reconstruction` and `leaf_multiplication`
component QUBOs.  Their sum is checked against the complete QUBO, and both
components separately have zero energy on every constructed witness.  This
removes the ambiguity that previously came from subtracting aggregate metric
rows after coefficients had collided.

`scripts/profile_crt_reconstruction.py` establishes that coordinate
reconstruction is **not** the additive shared-interface pattern seen in the
legacy flat adapter.  For each factor it is one global equality square: every
root, residue, and CRT-quotient coordinate couples to every other coordinate
in that equality, and the coefficients are products of CRT weights.  The two
factor squares are disjoint complete cliques.  Measured component results are:

| product bits | reduction | reconstruction variables | quadratic terms | maxQ coefficient bits | overall density |
|---:|:---|---:|---:|---:|---:|
| 32 | coordinate | 118 | 3,422 | 75 | 0.496 |
| 32 | product tree | 378 | 6,212 | 32 | 0.087 |
| 64 | coordinate | 224 | 12,432 | 143 | 0.498 |
| 64 | product tree | 876 | 24,068 | 65 | 0.063 |
| 128 | coordinate | 442 | 48,620 | 285 | 0.499 |
| 128 | product tree | 2,196 | 103,028 | 129 | 0.043 |

The coordinate density is approximately one half only because it consists of
two disconnected cliques; each individual factor equality has density one.
The product tree genuinely localizes coupling, but its positional equality
squares still generate exponentially large integer coefficients.  Thus the
grouping and unit-gauge machinery for additive block collisions does not
directly repair either reconstruction: the remaining operation is weighted
integer equality, not repeated addition of leaf biases to one input term.

The exact analytic coordinate projection scales as follows:

| product bits | primes | one-factor clique | reconstruction couplers | coefficient bits | ordinary total vars | conditional compact-leaf vars |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 16 | 112 | 12,432 | 143 | 652 | 370 |
| 128 | 27 | 221 | 48,620 | 285 | 1,458 | 738 |
| 256 | 44 | 419 | 175,142 | 534 | 3,014 | 1,398 |
| 512 | 76 | 826 | 681,450 | 1,059 | 6,527 | 2,768 |
| 1,024 | 132 | 1,623 | 2,632,506 | 2,083 | 13,861 | 5,440 |
| 2,048 | 234 | 3,219 | 10,358,742 | 4,144 | 29,637 | 10,796 |
| 4,096 | 419 | 6,390 | 40,825,710 | 8,242 | 63,039 | 21,428 |

The last column is conditional on an `O(log p)` compact leaf for every
selected prime; it is not a completed bounded-coefficient construction.  It
does show why the catalog remains decisive: the desired 4096-bit variable
range is already visible (21,428), while the precise remaining obstacle is a
pair of 6,390-variable weighted equality cliques with 8,242-bit coefficients.

The appropriate next compiler experiment is therefore a bounded-coefficient
arithmetic realization of `parent = child + M*q`, beginning with the localized
product-tree edges.  Carry/carry-save compilation can replace a weighted
equality square by small-coefficient local gates, but its complete variable
and coupler recurrence must be measured before it can be called linear or
competitive.  Applying scalar input grouping to the coordinate clique would
only rename the already-refuted replication trade-off.

That first recurrence audit is now complete, and it corrects the tempting
claim that “carries cost only linearly.”  A carry network costs linearly in
the number of **binary bit-occurrences**, not merely in the result word width.
For a controlled constant product `M*q`, every set bit of `M` shifts every
relevant bit of `q`.  The coordinate equality similarly contains `Theta(n)`
Boolean coordinates whose CRT weights each have `Theta(n)` populated bit
positions.  Conventional carry/carry-save input sizes are:

| product bits | coordinate bit-occurrences | product-tree bit-occurrences |
|---:|---:|---:|
| 64 | 5,368 | 3,952 |
| 128 | 20,612 | 14,366 |
| 256 | 75,676 | 47,044 |
| 512 | 298,672 | 164,160 |
| 1,024 | 1,140,806 | 611,308 |
| 2,048 | 4,530,906 | 2,300,956 |
| 4,096 | 17,808,064 | 8,984,522 |

These are exact incidence counts for the selected CRT plans, not finished
auxiliary counts: signed carry/borrow logic can add work, while a genuinely
fast shared constant-multiplication circuit could reduce it.  Their near-fourfold
growth under each width doubling shows that the straightforward carry-save
replacement is quadratic here.  The existing `qubo_column_addsub` machinery
can block positional weights, but binary carry words then retain coefficients
set by the column population; forcing constant coefficients requires further
population compression and pays the same incidence cost.

### Constant-multiplication synthesis: exact scope

Multiplierless multiple-constant multiplication (MCM) is relevant, but it
does not directly solve the flat CRT map. Standard MCM constructs shared
shift/add expressions for several constants multiplying the **same** input,
for example `43*x` and `59*x`. Flat CRT reconstruction instead contains

\[
  \sum_i C_i r_i,
\]

where the residue words `r_i` are independent inputs. Consequently, common
digit patterns in `C_i` cannot simply be shared as one MCM product. The
appropriate global synthesis object is a fixed constant linear form (or,
more generally, constant-matrix multiplication) with multiple independent
inputs. It may admit common-subexpression rewrites such as grouping equal
coefficient fragments, but a standard MCM bound is not a bound for this map.

MCM's single-constant special case does apply locally to every product-tree
edge

\[
  parent = child + M q.
\]

Here `M*q` can be synthesized by a signed-digit or addition-chain circuit.
Different edges have different quotient inputs, however, so the resulting
products cannot generally share an MCM adder graph across the tree.
`tree_signed_digit_projection` in `scripts/profile_crt_reconstruction.py`
now measures a reproducible first baseline: canonical non-adjacent-form
(NAF) digits, word additions, and a conservative full-width bit-adder-site
upper bound. The figures are explicitly not QUBO variables; they become such
a bound only after a particular bounded-coefficient adder/carry encoding is
selected and verified.

The first measurements are:

| product bits | tree relations | binary constant digits | NAF digits | NAF word additions | conservative bit-adder sites |
|---:|---:|---:|---:|---:|---:|
| 64 | 56 | 254 | 202 | 202 | 3,642 |
| 128 | 100 | 640 | 454 | 454 | 13,404 |
| 256 | 170 | 1,492 | 1,076 | 1,076 | 61,856 |
| 512 | 296 | 3,052 | 2,202 | 2,202 | 194,048 |
| 1,024 | 522 | 7,364 | 5,218 | 5,218 | 925,018 |
| 2,048 | 928 | 15,356 | 10,670 | 10,670 | 2,902,334 |
| 4,096 | 1,670 | 36,002 | 24,708 | 24,708 | 14,149,012 |

NAF removes roughly 29--32 percent of the populated constant digits in these
plans, so it is a legitimate finite circuit optimization. Charging every
word addition at its containing relation width still gives near-quadratic
growth, however, and the conservative estimate is already larger than the
raw bit-occurrence proxy from width 256 onward. This falsifies the idea that
ordinary signed-digit synthesis alone is the missing asymptotic step.

For asymptotics, the more faithful classical starting point is fast CRT
reconstruction itself: product/remainder trees and radix-ladder CRT merges,
combined with a fast multiplication circuit. These algorithms avoid
materializing every populated bit of every flat CRT constant and give a
quasi-linear, rather than ordinary-carry quadratic, arithmetic circuit under
the corresponding fast-multiplication bound. A bounded-fanin Boolean gate
circuit can then be compiled gate-by-gate with constant-size nonnegative
QUBO penalties. This gives a credible route to a bounded-coefficient sparse
quasi-linear QUBO, but the repository does not yet claim its exact recurrence
or practical constants: the full circuit, gate count, and QUBO compilation
still have to be implemented and verified. It also must be compared against
compiling a direct fast multiplication circuit, which has similar asymptotic
status without CRT.

### Theorem status

The strongest statement presently justified is:

1. The coordinate constructor is an exact solver-free QUBO.
2. With the current ordinary leaves it has `O(n log n)` variables.
3. **Conditioned on** an infinite family of verified `O(log p)` compact leaves,
   the same constructor has `O(n)` variables.
4. That conditional linear-size QUBO has `Theta(n^2)` reconstruction couplers
   and coefficients with `Theta(n)` bits (exponential numerical magnitude).
5. The recursive product-tree constructor localizes coupling but has an
   `O(n log n)` reconstruction-variable recurrence before bounded-coefficient
   carry expansion.  Even if every node relation admitted linear work in its
   node width, the two-child recurrence is
   `T(n)=2*T(n/2)+Theta(n)=Theta(n log n)`, not `Theta(n)`.
6. Ordinary bit-level carry expansion of the actual CRT constants is
   quadratic in the measured plans, so a bounded-coefficient `O(n)` or
   `O(n log n)` theorem has **not** yet been proved.

A finite catalog can prove concrete constructions through 2048 or 4096 bits;
it cannot by itself prove an asymptotic big-O statement.  The asymptotic
linear claim needs both a uniform compact-leaf family and a reconstruction
family whose coefficient control avoids expanding all CRT constant bits.
That remains a precise and potentially important theorem target, but it is
not a consequence of adding ordinary carries to the current recursion.

### Linear-leaf quotient/log experiment

The remaining `k_i**2` leaf term has now been isolated as an exact finite
search problem. For a unit target, attach the ordinary binary quotient

\[
 q=(xy-1)/p
\]

on valid rows and selected bits of a discrete logarithm `e=log_g(x)`. The
quotient supplies the signed quadratic identity `xy-1-p*q=0`; the logarithm
bits supply enough additional valid-row coordinates, in successful cases,
for one *globally nonnegative* quadratic exposure.
`scripts/search_modular_quotient_leaf_qubo.py` accepts a certificate only
after checking every lifted Boolean assignment.

The quotient does not by itself make `(xy-1-pq)^2` a QUBO: `xy` is already
quadratic in the operand bits, so the square contains cubic and quartic
monomials. The latent state is therefore a quadratization/exposure resource,
not merely an arithmetic label. Dense visible-visible couplers cannot replace
those forbidden higher-degree terms.

| modulus | residue bits | quotient bits | latent state bits | total leaf variables | result |
|---:|---:|---:|---:|---:|:---|
| 3 | 4 | 1 | 0 | 5 | exact SAT |
| 5 | 6 | 2 | 0 | 8 | exact SAT |
| 7 | 6 | 3 | 0 | 9 | exact SAT |
| 11 | 8 | 4 | 0 | 12 | exact SAT |
| 13 | 8 | 4 | 1 | 13 | exact SAT |
| 17 | 10 | 4 | 1 | 15 | exact SAT |
| 19 | 10 | 5 | 1 | 16 | exact SAT |
| 23 | 10 | 5 | 1 | 16 | exact SAT |
| 29 | 10 | 5 | 1 | 16 | exact SAT |
| 31 | 10 | 5 | 1 | 16 | exact SAT |

The exact state ladder is stronger than the initial logarithm-coordinate
experiment. The quotient alone works through 11 and is exactly infeasible at
13; one jointly synthesized state bit then works through 31.  The initial
two-state modulus-31 certificate was later superseded by an exact unrestricted
one-state leaf. The new state labels are arbitrary
partitions of the valid inverse pairs: no discrete-log word is exposed or
bound. This directly avoids relocating the multiplication cost into an
`x <-> log(x)` lookup constraint.

At 31, the **standalone** discrete-log codebook (no arithmetic quotient) is
infeasible for every primitive root under binary, Gray, folded-binary, and
folded-Gray codes.  The integrated quotient-plus-log model is different:
binary and Gray certificates are exact SAT for primitive roots 3 and 21,
while the tested folded models remain infeasible.  The best integrated
binary certificate has 20 variables and `max|Q|=1268`; the later unrestricted
one-state quotient certificate is both smaller (16 variables) and lower in
coefficient magnitude.  Thus the quotient is an essential exposure
coordinate in the successful full-log certificates, and the log word is not
a standalone compact adapter.  Coordinate sensitivity means that a
deterministic finite-layer selection lemma is still part of any eventual
recurrence. The evidence supports a quotient-plus-constant-state conjecture,
stronger than merely an `O(k)` state word, but it is not yet a uniform proof.

The stronger hope that the learned bit is merely a disguised function of the
arithmetic quotient is now ruled out at the first nontrivial boundary. At
modulus 13 the residual trade on

```
(8,5), (6,11), (5,8), (11,6)
```

has quotients `3,5,3,5`. Every Boolean function `f(q)` therefore has even XOR
on the four witnesses, whereas breaking the trade requires odd XOR. The same
one-trade certificate rules out every `f(q)` at 23 and 29. At 17 the trade
equations leave 32 functions after quotient-complement symmetry; exact
fixed-witness LP synthesis proves all 32 infeasible. These are statements
about *every* quotient-only coloring, not regressions against one arbitrary
learned labeling. The restartable exhaustive check is
`scripts/search_modular_quotient_state_functions.py`, with audit certificates
under `research_results/linear_leaf/quotient_functions/`.

The negative result also exposes useful positive structure: the quotient is
symmetric under exchanging the inverse operands, while a successful state
may have to break that symmetry. A particularly small breaker already works.
At modulus 13, quotient plus the single monomial state `z=x0*y1` is exact,
with the same 13 variables but `max|Q|=16` and 67 nonzeros, improving the
opaque learned state's `max|Q|=716` and 78 nonzeros. Exhausting every
trade-compatible product of two exposed operand/quotient bits gives further
exact catalog winners:

| modulus | state monomial | variables | max coefficient | nonzeros |
|---:|:---|---:|---:|---:|
| 13 | `x1*x2` | 13 | 13 | 64 |
| 17 | `x0*y2 XOR y1*y2` | 15 | 22 | 93 |
| 19 | `x1*y3` | 16 | 90 | 123 |
| 23 | `x1*y2` | 16 | 19 | 113 |
| 29 | `x0*x3 XOR x3*y3` | 16 | 1,094 | 134 |

The previous learned-state maxima at 13, 17, 19, 23, and 29 were respectively
716, 4,011, 318, 232, and 4,624. At 13, 24 of the 26 trade-compatible visible
monomials are exactly exposable; the selected `x1*x2` certificate wins the
catalog's lexicographic coefficient/sparsity tie-break at the same variable
count. At 17 all three trade-compatible single monomials
are exactly infeasible, but an XOR of two works and factors as
`y2*(x0 XOR y1)`; a second max-22 certificate similarly factors as
`x2*(x0 XOR x3)`. The best 29 formula also factors as
`x3*(x0 XOR y3)`; the otherwise successful `x0*y1` is infeasible there.
Thus the emerging family is a very small
quadratic ANF, often just a monomial or a bit-gated parity, rather than an
arbitrary lookup table. `scripts/search_modular_state_monomials.py` performs
the restartable scan. Where the trade lower bound is two, the next family is
a pair of these small quadratic state coordinates.

The modulus-19 coefficient improvement from 258 to 90 comes from minimizing
the state-boundary projection described below. It wins the stated
coefficient-before-sparsity catalog order despite using two additional
nonzero terms.

The exposed state is nevertheless a counted auxiliary variable. Knowing that
its canonical witness is, for example, `s=x1*x2` avoids a truth-table lookup
and reveals the multiplicative structure, but substituting that product for
`s` inside all `s*z_i` QUBO couplings would create cubic terms. The exact
certificate proves that one promoted coordinate suffices; it does not make
that coordinate literally free.

Also, `x1*x2` is arithmetically different from a cross-operand product but not
a new kind of coordinate in the exposure geometry: a general QUBO contains
every pairwise moment `x_i*x_j`, `y_i*y_j`, and `x_i*y_j`. The regression
therefore tested same-operand and cross-operand selector families separately;
both apparent modulus-bit rules fail the holdout trade equations.

The apparent operand-index pattern in the first few winners does not survive
an honest holdout. `scripts/analyze_modular_state_index_rules.py` censuses all
exact one-monomial certificates rather than fitting only the selected winner.
Two simple rules based on the second-lowest set bit and highest non-MSB zero
bit of the modulus fit 13, 19, 23, and 29, but both fail the coefficient-free
trade filter at 37, 41, and 43. Exact synthesis then rejects every surviving
single monomial at all three holdouts (12, 5, and 16 trade-compatible
candidates, respectively). The machine-readable regression is
`research_results/linear_leaf/state_index_regression.json`. Thus the small
table supports a useful low-degree family, but not a constructive universal
index formula.

Modulus 31 remains the exceptional five-bit case. Its residual octahedral
trade set is empty, yet exact fixed-witness synthesis rejects all 98 distinct
single visible monomials. The circuit filter now closes the larger family of
all 870 operand-only XORs of two quadratic monomials: the known sparse circuit
and its swap reject 669 candidates directly, while exact fixed-witness
synthesis rejects all 201 survivors (56 previously scanned factored forms and
145 new nonfactored forms). The later unrestricted search proves that this was
a function-class transition, not a state-count transition: modulus 31 does
have an exact one-state leaf, but no degree-two state can represent its labels
on the 30 valid inverse pairs.

One exact leaf has the following minimum-degree, minimum-term extension of
its 30 selected state labels (up to complementing the labels):

\[
s=y_0\oplus y_1y_4\oplus x_2y_2y_3\oplus x_3y_2y_4\oplus x_4y_1y_3.
\]

`scripts/analyze_modular_state_anf.py` proves degree three is necessary for
that *particular labeling* by GF(2) elimination, then proves five terms are
minimum at that degree with an exact SAT cardinality search. The recovered
leaf uses 16 total variables, one fewer than the previous two-state
modulus-31 certificate. Its first exact coefficient vector had
`max|Q|=1,054,174` and 137 nonzeros.

A second unrestricted run found a different exact one-state labeling with
the same 16 variables but `max|Q|=1,527`, 135 nonzeros, and coefficient
`L1=39,745`. Independent exhaustive integer verification passes. Its
minimum cubic extension has six terms,

\[
s=x_1x_2\oplus x_0y_2y_4\oplus x_1x_3y_0
 \oplus x_2x_4y_1\oplus x_2x_4y_3\oplus y_0y_1y_2.
\]

A normalized-margin run then found a third labeling and exact certificate
with `max|Q|=655`, 135 nonzeros, and `L1=22,273`. Minimizing the state-energy
projection for those fixed labels produced the current catalog winner with
`max|Q|=495`, 135 nonzeros, and `L1=13,463`. All of these numbers come from independently
exhaustively verified integer QUBOs; the successive improvements change the
feasible point, not the 16-variable claim.

This immediately disproves the hypothesis that the million-scale
coefficient was intrinsic to the one-state regime. It also prevents a
structural overinterpretation of the first five-term ANF. The ANF is a
post-hoc Boolean extension of the state values selected on the 30 valid
inverse pairs. The QUBO does **not** constrain its state variable to equal
that ANF on arbitrary inputs, and the cubic terms are not separately
quadratized. Consequently ANF degree does not consume hidden mediators and
cannot by itself explain coefficient growth.

On the original six-valid-row inverse-three-cycle circuit, the five-term
labeling has mask 22 (`0,1,1,0,1,0`) and the newer labeling has mask 52
(`0,0,1,0,1,1`); the current coefficient winner has mask 48. All three are
among the circuit's 42 allowed masks. Neither is a
membership indicator--all six rows belong to the circuit while both states
take both values. The first ANF's linear term vanishes on all six rows and
several cubic terms merely cancel on individual rows. The circuit therefore
constrains the labeling, but the current evidence does not derive that ANF's
support from the cycle template or establish a general degree/support rule.

The catalog now fingerprints the complete state witness before attaching an
ANF. This matters because selecting the best coefficient certificate by
`(variables,max|Q|,nonzeros)` must not accidentally attach the lower-term ANF
of a different one-state labeling.

Coefficient polishing remains worthwhile before calling the leaf
annealer-friendly.
Simply maximizing the minimum invalid-row margin is not a well-posed fix for
the free-label MIP: witness energies are fixed at zero and every feasible QUBO
can be scaled, so the margin objective is unbounded. A Chebyshev-style
objective becomes meaningful only after imposing a coefficient norm bound.
The bounded-integer fixed-witness polisher uses exactly that normalization and
retains exhaustive verification.

### The affine energy split is the constructive object

Nonuniqueness of the Boolean label interpolation does not make a one-state
leaf structureless. Write all non-state variables--operand and quotient
bits--as `z`. Every one-state QUBO has the unique decomposition

\[
Q(z,s)=A(z)+sB(z),
\]

where `A` is quadratic and `B` is affine. Eliminating the existential state
gives the two-chart hinge `A(z)+min(0,B(z))`. Thus the meaningful object is
the projection of the complete exposure cone onto the coefficients of `B`,
not an ANF interpolated through the chosen valid labels.

`scripts/analyze_modular_state_energy_split.py` extracts this boundary and
solves the tiny exact integer threshold problem induced on the valid rows.
For the current modulus-31 labels, the minimum strict label separator is

\[
B_{label}=1+x_0+x_1-x_2-2x_3+x_4-y_1+2y_2+y_3-2q_1-2q_3,
\]

with all coefficients bounded by two. This proves that the apparently cubic
operand-only ANF hides a very small threshold when the quotient scaffold is
included. However, fixing this separator as the actual QUBO energy difference
makes the complete exposure LP infeasible. Label separation is therefore
necessary but not sufficient: `B` must lie in the projected exposure cone,
which also accounts for every invalid lifted row.

`scripts/polish_modular_state_energy_split.py` optimizes inside that projected
cone while leaving both quadratic charts free. At modulus 31 it reduced the
actual state-boundary maximum coefficient from 613 to 260 and simultaneously
improved the complete QUBO from 655 to 495. The same projection is inexpensive
at all existing leaves and produces sparse boundaries, so it is a practical
new source of structural data rather than another ANF census.

The first solver-independent template now under exact test restricts the
boundary further to

\[
B=b_0+b_xx+b_yy+b_qq.
\]

This retains only four parameters regardless of modulus width. Modulus 13 has
an exact globally verified certificate in this family, with final integer
parameters `(b0,bx,by,bq)=(30937,1955,-2816,-3774)`. Modulus 23 is now a
second exact positive, with parameters
`(-125286,-7106,13832,12236)` and direct template-preserving rational
reconstruction. Thus arithmetic exposure boundaries are not a one-prime
dimension-count accident, although the two parameter tuples do not yet give
a common coefficient rule. The apparent modulus-19 positive required an
unrestricted fixed-witness recovery and is rejected as structural evidence.
Only certificates whose final exact state couplings retain the arithmetic
ratios count; the recovery mode is a hard gate, not provenance decoration.

For pattern extraction, the state labels of an exact leaf can now be fixed
with `--fix-state-source`. This removes the binary search and turns the run
into a continuous slice of the projected exposure cone. Minimizing boundary
L1 on the modulus-13 arithmetic labels takes 6.6 seconds and returns the
primitive boundary direction

\[
(b_0,b_x,b_y,b_q)=(137,15,-6,-49),
\]

represented at integer scale four. The complete verified QUBO has
`max|Q|=784` and 83 nonzeros, versus the arbitrary feasibility vertex's much
larger coefficients. This is the preferred way to compare boundary geometry
across primes: hold an already-exposing state fixed and optimize within the
claimed four-dimensional slice, rather than regress unrelated MIP vertices.
The same calculation at modulus 23 takes 108.6 seconds and returns

\[
(b_0,b_x,b_y,b_q)=(-133,-1,14,0).
\]

Here the quotient coordinate disappears completely. This second small ray is
encouraging for the four-parameter-family hypothesis but contradicts the
stronger hope that all primes share one normalized ray. The solver therefore
accepts `--state-boundary-template ray --boundary-ratio B0 BX BY BQ`, so each
candidate direction can be imposed before state discovery and subjected to
fast cross-prime exposure tests instead of being interpreted post hoc.

That distinction immediately matters. Imposing the modulus-23 primitive ray
`(-133,-1,14,0)` at modulus 13, while allowing the state labels to change,
finds an exact leaf in 29.7 seconds. Direct rational reconstruction retains
the ray, exhaustive verification passes, and the resulting QUBO has
`max|Q|=1,596` with 87 nonzeros. Thus the two fixed-label L1 optima differ,
but their free-label projected exposure sets overlap in a common arithmetic
direction. This is precisely why cross-prime cone membership is more reliable
than comparing whichever vertex an optimizer selected. Exact tests at 17 and
19 later show that this is only a two-prime overlap.
At modulus 13 the same ray also intersects the compact `c=2` chart family:
the complete joint template is exactly feasible in 36.7 seconds with direct
template-preserving reconstruction. Its first vertex is coefficient-large,
so this is structural evidence only, but it proves that the common boundary
does not require unrestricted quadratic charts at the control prime.

A fixed boundary ray also removes the binary state search. On every valid row
the sign of `B` determines which chart has lower energy, up to the single
global complement; rows exactly on the boundary are energetically
indifferent. The solver now fixes these labels analytically. On the same
modulus-13 joint control this reduces 297 branch nodes and 36.7 seconds to one
LP node and 4.35 seconds, without changing the exact recovery or exhaustive
verification gates.

The first ray exchange is informative but negative. The modulus-23 ray is
outside the unrestricted projected exposure slices at 17 and 19 (exact
infeasibility in 63 and 78 seconds), and outside the two-channel slice at 17
(31.6 seconds). Conversely, the cleaned modulus-17 ray is outside the
modulus-13 two-channel slice (2.94 seconds). Optimizer vertices therefore do
not supply a universal ray by inspection.

`scripts/search_common_modular_boundary_mip.py` now tests cone intersection
directly: several primes share one normalized four-parameter arithmetic
boundary while retaining independent charts and state labels, and the model
stops at its first positive common margin. It emits only a candidate primitive
ray. Acceptance remains independent: that ray must be rerun at every prime by
the deterministic exact solver. A one-prime positive control proposed
`(21,-5,-8,17)`, which exactified at modulus 13 in 2.53 seconds. The
multi-prime search is therefore testing the intended projected-cone object,
not merely comparing unrelated optimum vertices.

That test has now separated family invariance from point invariance. The
compact `c=2` intersection for moduli 13 and 17 is exactly infeasible after
3,450.8 seconds. Hence the triple `13 intersect 17 intersect 19` is also empty
without another solve, and no fixed normalized arithmetic boundary can be the
uniform two-channel construction. The broader 13/17 search with unrestricted
charts and the two other compact pair searches ended time-limited unknown,
not infeasible. The constructive target is consequently a `p`-dependent rule
for the four boundary parameters and the two channel sequences; constant
parameter *count*, rather than a constant point, is the surviving invariant.

The complementary chart restriction is also informative. Requiring every
quadratic coefficient of `A` between a fixed pair of variable families
(`x/x`, `x/y`, `x/q`, and so on) to depend only on the multiplication-column
index `i+j` leaves only `O(log p)` distinct chart parameters. With `B`
unrestricted, modulus 13 has an exact globally verified certificate in this
column-sum family, and its rational reconstruction preserves all of the
equalities. The displacement-only (`j-i`) chart is exactly infeasible at 13,
as is an aggregate quadratic polynomial in integer `x,y,q`. Combining the
column-sum chart with the four-parameter arithmetic boundary is also exactly
infeasible: each structural reduction works separately, but their
intersection is too rigid.

The complete column-sum template MIPs at 17 and 19 have now both closed
infeasible, even with `B` unrestricted. The modulus-13 reduction therefore
does not transfer by itself. This is stronger localization than the original
joint-template failure: above 13, the chart needs internal structure before
the boundary is restricted at all. It motivates a finite number of
coefficient channels per multiplication column, analogous to carry types,
rather than a return to arbitrary witnesses.

That nested enrichment is now explicit. For each operand-family pair and
column `i+j`, a `c`-channel chart makes the coefficient a polynomial of degree
`c-1` in displacement `j-i`. It has `O(c log p)` parameters, contains the
plain column-sum chart at `c=1`, and becomes monotonically less restrictive as
`c` grows. With the four-parameter arithmetic boundary fixed, modulus 13 is
exactly infeasible at `c=1` and exactly feasible at `c=2`. The two-channel
certificate was recovered with the state selection fixed while retaining
every template equality, then passed exhaustive integer verification; no
unrestricted fallback was used. Thus `c=2` is the exact minimum for this
nested family at modulus 13.

The first two channels are a constant and displacement slope within each
column. They are not yet proved to be literal carry/no-carry classes; calling
them carry types would overstate the evidence. A norm-bounded margin search
inside the same template reduced the first feasibility vertex's
`max|Q|=1,513,572` to `55,000` with 83 nonzeros, again by direct
template-preserving rational reconstruction. This remains a structural rather
than annealer-ready certificate.

Holding those two-channel state labels fixed and minimizing boundary L1 gives
the comparable primitive direction `(40,-3,5,-9)` in 1.58 seconds. It is
exactly infeasible in the p=17 and p=19 two-channel slices (10.2 and 22.5
seconds). Along with the reciprocal p=17 and p=19 ray rejections, this shows
that per-prime minimum vertices differ; it does not establish that the full
projected slices are disjoint.

More importantly, the normalized modulus-13 boundary was not merely a small
four-parameter fit. Dividing by its common scale gives the closed form

\[
B/\lambda=(2p-1)-2x-q
\]

with the operand-swapped companion `(2p-1)-2y-q`. For `p=13`, imposing this
formula and the two-channel chart from the outset is exactly feasible in under
one second; direct rational reconstruction preserves every equality, and the
promoted integer certificate has `max|Q|=22,000` and 88 nonzero coefficients.
This is a genuine predicted exposure boundary, not a post-hoc label
separator.

The first cross-prime controls are also decisive: the identical canonical
boundary is exactly infeasible at `p=17` with `c=2`, `c=3`, and `c=5`, and at
`p=19` with `c=2`. The deterministic p=19 test takes 41.0 seconds. At
five-bit width, `c=5` interpolates every displacement appearing inside each
family/column class; because `(family pair, i+j, j-i)` uniquely identifies a
quadratic variable pair, this is the unrestricted quadratic `A` limit. Its
one-node infeasibility proof therefore shows that the boundary itself is
outside the modulus-17 projected exposure cone--more channels cannot rescue
it. Consequently the formula is real structure at 13 but is not a universal
leaf boundary.

The larger joint family does transfer: with a free four-parameter arithmetic
boundary and `c=2`, modulus 17 is exactly feasible. The strict-numerics run
took 600.6 seconds, direct rational reconstruction retained both templates,
and exhaustive verification passed. Since even column-sum `A` with
unrestricted `B` is infeasible at 17, its global minimum is
`c_min(17)=2`. At 13 the global minimum is instead one: column-sum `A`
with bit-affine `B` is exactly feasible, while the earlier one-channel lower
bound applied only to arithmetic `B`. Thus `c_arithmetic(13)=2` but
`c_min(13)=1`; these families must not be conflated.
The raw feasibility vertex had enormous coefficients, but a fixed-state
boundary-L1 slice solved in 36.2 seconds and returned the primitive direction

\[
(b_0,b_x,b_y,b_q)=(311,-24,-139,261).
\]

The resulting exact two-channel QUBO has `max|Q|=4,631` and 120 nonzeros,
down from approximately `2.36e9` at the arbitrary first vertex. Large initial
coefficients are therefore not intrinsic to this structural family. Tests at
19 have now also closed positively: after 3,414.9 seconds, the final
certificate retained both templates by direct rational reconstruction and
passed exhaustive verification. Plain column-sum `A` is infeasible there even
with unrestricted `B`, so `c_min(19)=2`. The first p=19 vertex has
`max|Q|=381,056`. Its 39.8-second fixed-state boundary-L1 slice returns the
primitive direction `(-3000,359,641,128)`. The accompanying chart vertex is
coefficient-large, so this is a clean boundary ray rather than a total-QUBO
polish. Deterministic exchange rejects that ray in the two-channel slices at
13 and 17 in 1.0 and 16.7 seconds. Tests beyond 19 must retain both templates
through the same hard exact-recovery gate. A separate complete-L1 slice on
the same fixed state is much more useful for implementation: in 49.4 seconds
it produces an exact two-channel leaf with `max|Q|=1,366`, 135 nonzeros, and
primitive boundary `(-231,29,48,53)`. Thus the p=19 compact family is not
intrinsically a large-coefficient construction. Its boundary is also rejected
by the p=13 and p=17 two-channel slices, so coefficient minimization does not
accidentally reveal the missing common ray.

The same two-channel family now reaches modulus 23. Seeded only with the
known exact state labels, the strict model solves in 3.96 seconds, preserves
both templates by direct rational reconstruction, and returns primitive
boundary `(-66,-1,7,1)`. Therefore `c_min(23)<=2`; the matching one-channel
arithmetic-boundary search ended time-limited unknown after 1,800 seconds and
769 nodes, so equality is not yet claimed. A stronger lower-bound control,
column-sum `A` with completely unrestricted `B`, also ended time-limited
unknown after 7,200 seconds and 6,543 nodes. It found no incumbent, but this
is not an infeasibility proof, so `1 <= c_min(23) <= 2`. This
four-prime sufficiency ladder is independent of the failed universal-ray
hypothesis: the coefficients and exposing state may depend on `p`, while the
number of displacement moments remains constant.

This invariant is now executable rather than only diagnostic.  The compact
artifacts under `research_results/linear_leaf/first_jet/` store the base
linear terms, four arithmetic-boundary coefficients, and the constant/slope
pair for each variable-family column.  `expand_modular_first_jet` expands
that `O(log p)` description deterministically into the canonical full QUBO
coefficient vector; exact tests round-trip the certificates at 13, 17, 19,
and 23 coefficient-for-coefficient.  The remaining theorem is therefore
precisely a recurrence that emits these short sequences and an exposure proof
for every required modulus, not a search for another representation format.

The same fixed modulus-23 state also has a much smaller unrestricted chart:
an exact exhaustive recovery gives `max|Q|=69` with 117 nonzeros at the same
16 variables.  It is stored explicitly as a non-structural fallback leaf and
is useful for computation, but it is not evidence for the two-channel
recurrence because the recovery dropped both templates.

Two natural attempts to turn that ladder into a closed form have now been
tested rather than inferred.  A valid row satisfies `x*y-p*q=1`, so it is a
positive determinant-one matrix and is closed under operand exchange and
simultaneous complementation

```
(x,y,q) -> (y,x,q)
(x,y,q) -> (p-x,p-y,p-x-y+q).
```

The two signs `x-y` and `x+y-p` canonically label this Klein-four orbit.
Fixing those two state coordinates gives an exact unrestricted two-state leaf
at modulus 19 (`max|Q|=11,948`, 142 nonzeros), but is exactly infeasible at
13, 17, and 23.  Determinant symmetry is therefore useful structure at one
prime, not a uniform state rule.

The corresponding geometric boundary hypothesis also fails cleanly.  At a
valid point `(a,b,c)`, every tangent plane to `x*y-p*q=1` has primitive form

```
B = b*x + a*y - p*q - (a*b+1),  b = inverse(a) mod p.
```

All 12 such rays at modulus 13 are exactly infeasible in the `c=2` chart
family, each after a one-node fixed-ray LP.  The surviving first-displacement
jet is consequently digital column structure, not the ordinary tangent
geometry of the determinant surface.

There is a further warning about transporting arbitrary one-state witnesses.
The known unrestricted modulus-29 state is exactly infeasible in both the
`c=2` and `c=3` arithmetic-boundary slices; the known modulus-31 state is as
well.  Any positive free-state result at those moduli must discover a new
selection rather than merely recover the existing certificate in compressed
coordinates.  This explains why state starts do not turn the live MIPs into
easy LPs.

Nor do the earlier boundary directions provide that missing selection.  The
primitive rays from 13, 17, 19, and 23 have each been imposed at both 29 and
31 with deterministic state elimination; all eight `c=2` controls are
exactly infeasible at one LP node.  The free-state frontier is therefore
searching for a genuinely new chamber of the four-dimensional boundary
arrangement, not overlooking a transferable known ray.

That arrangement now supplies a non-MIP enumeration algorithm.  The valid
row vectors `(1,x,y,q)` define central hyperplanes in the four arithmetic
boundary parameters.  Their chambers are dual to the vertices of the
four-dimensional zonotope generated by those vectors, so every realizable
state labeling can be enumerated in `O(p^3)` output size rather than by
scanning `2^(p-1)` arbitrary labelings.  Exact strict-LP checks give:

| modulus | arbitrary labels | arithmetic chambers |
|---:|---:|---:|
| 13 | `2^12` | 378 |
| 17 | `2^16` | 998 |
| 19 | `2^18` | 1,414 |
| 23 | `2^22` | 2,786 |
| 29 | `2^28` | 5,818 |
| 31 | `2^30` | 7,164 |

After global state-complement symmetry only half remain.  Intersecting the
3,582 canonical modulus-31 chambers with the 5,295 unique exact Farkas
nogoods already learned by the unrestricted one-state CEGAR leaves only eight
possible arithmetic chambers.  Those eight fixed-state `c=2` LPs are the
complete exhaustive frontier, and all eight are exactly infeasible at one LP
node.  The same exhaustive scans at `c=3`, `c=4`, and `c=5` are also
infeasible.  At five-bit width `c=5` interpolates every displacement, so it is
the unrestricted-quadratic-`A` limit.  Consequently no one-state leaf with an
arithmetic boundary `B=b0+bx*x+by*y+bq*q` exists at modulus 31; more chart
channels cannot repair it.  The constant-two-channel conjecture is false, and
the stronger arithmetic-boundary family itself ends before 31.
This replaces blind branching over 30 state bits by a finite, independently
generated geometric list and converts a long-running unknown into a lower
bound.  The two now-redundant 7,200-second free-state `c=2/c=3` jobs were
stopped after this exhaustive proof completed.

The failure is specifically in the four-parameter arithmetic boundary, not
in the one-state leaf. The next linear-variable family keeps the
column/displacement chart for `A` but permits the state boundary `B` to be an
arbitrary affine form in the visible residue and quotient bits. Four
independent modulus-29 CEGAR seeds found exact one-state leaves in 4--9 master
iterations; their state labelings are not complements of one another. For
every one of those four fixed states, displacement degree at most two
(`c=3`) is exactly infeasible at one LP node, while degree at most three
(`c=4`) is exactly feasible and passes exhaustive global verification. The
fixed-state conclusion is not global: a subsequent free-state `c=3` MIP found
a different modulus-29 state after 1,677.4 seconds and 848 nodes. Direct
rational reconstruction retained the quadratic-displacement chart and
bit-affine boundary, and exhaustive global verification passed. This is the
exact counterexample to inferring a family minimum from several sampled
states. The known exact modulus-31 state has a `c=4` normal form; its global
free-state `c=3` run ended unknown after 7,200 seconds and 5,530 nodes.
Thus the checked five-bit sufficiency frontier is

```
A at p=29: quadratic in displacement (c=3)
A at p=31: cubic in displacement (c=4)
B: arbitrary bit-affine threshold
state auxiliaries: one
```

The family-qualified minimum table is currently:

| modulus | global channel result | exact interpretation |
|---:|---:|---|
| 13 | `c_min=1` | column-sum `A`, bit-affine `B` is exact |
| 17 | `c_min=2` | unrestricted-`B` `c=1` is exactly infeasible |
| 19 | `c_min=2` | unrestricted-`B` `c=1` is exactly infeasible |
| 23 | `1 <= c_min <= 2` | global `c=1` timed out unknown at 6,543 nodes |
| 29 | `1 <= c_min <= 3` | global `c=3` exact SAT; global `c=2` is running |
| 31 | `1 <= c_min <= 4` | global `c=3` timed out unknown at 5,530 nodes |

An unknown is not a lower bound. In particular, neither `c_min(29)=3` nor
`c_min(31)=4` is presently established.
Fixing the new modulus-29 `c=3` state makes `c=2` exactly infeasible at one
LP node, but this is only a lower bound for that state selection; the global
free-state `c=2` control is required to rule out a different selector.

There cannot be an exact minimum-degree law depending only on bit width:
moduli 13, 17, and 19 are all four-bit, yet their exact global minimum degrees
are respectively 0, 1, and 1. Only a width-dependent upper envelope remains
possible. Presently that envelope is `D(4)=1` and `D(5)<=3`; modulus 29 itself
has the stronger exact bound `degree<=2`, while the global modulus-31
degree-2 question remains unknown.

These are exact normal forms, not yet a recurrence for every prime. In
particular, a channel count that grows with width has `O(log^2 p)` coefficient
data even though the
leaf still uses only `O(log p)` logical variables. A general one-state leaf
of this kind at increasing prime widths would be sufficient for the
linear-variable CRT route because the sum of the prime bit coverages is
linear in the factored integer width; the missing theorem is uniform
existence and direct coefficient construction.

This suggested a **degree-width normal-form conjecture**. For a
`k`-bit prime, take one state bit, let `B` be bit-affine, and let every
variable-family/column sequence in `A` be a displacement polynomial of degree
at most `k-2` (`c=k-1`). The leaf then has exactly `3k+1` variables: `k` bits
for each residue, `k` bounded quotient bits, and one state bit. Its coefficient
description and quadratic term count are `O(k^2)`, but its logical-variable
count is `O(k)`.

An exact dimension audit shows that this chart condition is much weaker than
the name initially suggested. With three visible `k`-bit words, `c=k-1`
reproduces every unrestricted quadratic-`A` coefficient except one dimension
in each of the central `xy`, `xq`, and `yq` columns. It is therefore exactly
codimension three. With bit-affine `B`, the complete scalar count is

```
(9 k^2 + 9 k - 2) / 2,
```

only three below the unrestricted QUBO count
`(9 k^2 + 9 k + 4)/2`. At `k=5` this is 134 parameters instead of 137.
Consequently the degree-width chart is a useful exact diagnostic, but not yet
a compact coefficient recurrence. The deterministic expander reconstructs a
QUBO from stored prime-specific parameters; it does not generate those
parameters from `p`.

The stronger exact modulus-29 `c=3` leaf has 125 bit-affine chart scalars
instead of 137 unrestricted scalars, a codimension of 12. For comparison, at
four-bit width `c=2` has 80 versus 92. These are real coefficient relations,
but they are not remotely the `O(k)` coefficient generator that a closed-form
leaf recurrence would require.

Every consecutive prime from 13 through 31 has an exact one-state leaf inside
this codimension-three family. Uniform one-state existence for the fixed
bounded-quotient witness used here is nevertheless already false: the
coefficient-free trade core at modulus 47 proves that two state bits are
necessary in that representation. A different redundant quotient radix or
contextual valid-row representation is not covered by this lower bound. For
this fixed-witness family, the asymptotic target is therefore a uniform `O(1)`-
state leaf, or more generally `O(k)` state bits for a `k`-bit prime;
either keeps the logical variables per prime at `O(k)`. The jet observation
adds coefficient relations but proves neither bounded-state exposure nor a
direct construction. The first exact state-width lower-bound increase occurs
at six-bit modulus 47.

The selectors themselves need not have huge weights. Fixing the best of the
four modulus-29 states and minimizing only its boundary gives the primitive
threshold

```
bias = 22
x = (0,-7,-5,-3,0)
y = (2,-3,0,-1,0)
q = (0,-13,-8,0,5)
```

with ten nonzero bit weights. At modulus 31, the analogous exact boundary
minimization reduces the full leaf to `max|Q|=961`. These are useful evidence
that the bit-affine selector is not intrinsically coefficient-galactic, but
the two minimized thresholds do not yet reveal a prime-independent formula.
The compact artifacts `first_jet/p29.json` and `first_jet/p31.json` store the
quadratic and cubic charts respectively, plus their bit-affine boundaries;
the deterministic expander round-trips both coefficient vectors exactly.

The same factored family has also been closed at the next three holdouts.
Every trade-compatible operand-only `u*(v XOR w)` state is exactly infeasible:
116 candidates at modulus 37, 23 at modulus 41, and 128 at modulus 43. These
are family-specific negative results, not unrestricted one-state lower bounds.

`scripts/search_modular_quotient_four_color_qubo.py` removes the exponent
ansatz altogether and now accepts any requested number of latent state bits.
It assigns one of `2^s` latent layers to each valid quotient row, uses
mixed-integer row generation to enforce every invalid visible row, then
freezes the selected layers and invokes the independent global exactifier.
This found the one-state certificates at 13, 17, 19, 23, and 29. Six unrestricted
two-state modulus-37 runs were an earlier boundary experiment. The current
boundary campaign instead tests one state directly at 37, 41, and 43.

`scripts/analyze_modular_quotient_trades.py` treats the quotient word as an
existing syndrome and counts only four-row quadratic moment trades whose
quotient XOR vanishes. There are no such trades through 11; the residual
counts for 13, 17, 19, 23, and 29 are respectively `1, 2, 2, 2, 1`, and each
residual one-bit syndrome system is consistent. This explains why the first
extra state bit is effective, but it is not sufficient for a theorem: modulus
31 has no four-row trades while its quotient-only exposure LP is still
infeasible. Higher signed/Farkas obstructions must therefore be bounded too.

Here "coefficient-free" means *coefficient-independent*, not
bounded-coefficient: both sides of a trade have identical degree-two moments,
so no choice or magnitude of QUBO coefficients can separate them. The
one-state lower bounds at 47 and beyond therefore also apply to fully weighted
QUBOs.

The inexpensive trade scan has been extended through every prime at most 509.
Every tested residual trade hypergraph needs at most two state bits. One bit
first becomes provably inconsistent at 47; most nine-bit primes need two bits,
but a two-bit SAT coloring exists in every case. The usual one-bit
inconsistency is a six-row triangle of three trades `A union B`, `A union C`,
and `B union C`; XORing their three required odd syndromes yields `0 = 1`.
Prime 509 has the first stored five-trade core but still needs only two bits.
The complete machine-readable ladder is stored in
`research_results/linear_leaf/trade_ladder.json`.

The modulus-47 entry is already a global one-state lower bound within the
fixed bounded-quotient witness family, not merely a trade heuristic. Its
three residual four-row equations have odd cardinality
and zero symmetric-difference incidence, so XORing them gives `0=1`. Any
one-state QUBO using that witness would have to satisfy those coefficient-
independent equations; therefore no such one-state leaf exists at modulus 47
at any channel count or coefficient magnitude. A dedicated regression test
regenerates the exact residual trades and checks this six-row contradiction.
Alternative redundant quotient encodings remain outside the theorem. Two
state bits satisfy
the four-row syndrome layer, but that does not yet prove a complete exposed
two-state QUBO because higher signed circuits may add constraints.
The exact two-bit trade coloring is stored in
`research_results/linear_leaf/p47_trade_state2_start.json`; it uses all four
colors across the 46 inverse pairs and gives every residual trade a nonzero
two-bit syndrome. The full four-color exposure solver accepts this artifact as
a warm start, so the active modulus-47 campaign begins above the proven
four-row obstruction layer rather than from random colors.

The same-width redundant-radix question is now exhausted at modulus 47.
There are exactly 281 sorted positive six-weight subset-sum bases covering
every quotient from 0 through 45 (the complete-sequence conditions are
`w[0] = 1`, `w[i] <= 1 + sum(w[:i])`, and `sum(w) >= 45`). Allowing each
inverse pair to choose contextually among all raw words for its quotient,
none of the 281 bases removes the entire four-row obstruction with zero state
bits. Eight bases reduce its minimum from two state bits to one:
`(1,1,3,6,11,23)`, `(1,1,3,6,12,22)`, `(1,1,3,6,12,23)`,
`(1,1,3,6,12,24)`, and the four corresponding bases with prefix
`(1,2,4,4)`. Every one of the other 273 has exact minimum two state bits at
this layer.
Thus radix slack buys exactly one explicit bit here; it does not make the
state disappear. This is an exact result for the complete four-row trade
layer, not yet a full-QUBO sufficiency theorem. The enumerator, witnesses, and
regression certificate are respectively
`scripts/analyze_modular_trade_radices.py`,
`research_results/linear_leaf/p47_trade_radix_evasion.json`, and
`tests/test_modular_trade_radices.py`. The full exposure solver can consume a
winning basis with `--quotient-basis` and jointly select its contextual radix
word and the remaining state bit.

At width seven the first basis in complete-sequence enumeration order,
`(1,1,1,2,6,11,23)`, already has a contextual stateless assignment that
breaks all 124 trades. Its low block sums to 11 and is followed by `(11,23)`,
which first suggested a redundant-low-cover plus binary-high-scaffold rule.
The completed census shows that this shape is not a unique or necessary law:
2,568 of all 37,423 positive width-seven complete bases have a contextual
stateless trade witness. Among those winners, the sum of the first five
weights is 11, 12, 13, 14, 15, 16, 17, 18, or 19 in respectively
30, 128, 318, 376, 555, 337, 445, 195, and 184 cases. The original low-sum
basis is therefore a useful witness, not a predictive recurrence. This is not
a variable-count reduction:
seven quotient coordinates plus zero state equal six quotient coordinates
plus one state. It may nevertheless simplify higher-circuit exposure,
couplings, or coefficients. The exact trade witness is
`research_results/linear_leaf/p47_trade_radix_width7_first_witness.json`; a
full stateless exposure run is active. The exhaustive census is
`research_results/linear_leaf/p47_trade_radix_width7_state0.json` and is
checked independently by `tests/test_modular_trade_radices.py`.

The equality `6 quotient + 1 state = 7 quotient + 0 state` is therefore an
exact conservation measurement only at the complete four-row trade layer,
for 2,568 representation bases rather than just the first witness.
It must not yet be stated as a full-QUBO conservation theorem. The width-seven
stateless master remains feasible after four separation rounds and 81,979
active lifted rows, but exact recovery and exhaustive projected-zero-set
verification are still pending.

The original zero-filled two-state trade coloring has now been rejected by a
fully integer Farkas certificate with 145 support rows (32 upper and 113
lower), exact zero quadratic moments, and contradiction right-hand side
`-900273881`. All support happens to lie in state zero, exposing why this
particular completion was weak. Four deliberately diverse completions of the
same trade syndromes were also rejected under complete eager exposure. These
are five fixed-witness rejections, not a two-state lower bound: the state
labels themselves were not synthesized jointly with the QUBO. The exact
certificate is `research_results/linear_leaf/p47_state2_trade_fixed_farkas.json`,
checked by `tests/test_p47_fixed_state_farkas.py`; the diversified witness
generator is `scripts/sample_modular_trade_state_witnesses.py`.

The apparent signed-digit loophole at the same six-bit width is closed as
well. For Boolean digits, replacing `+w*b` by `-w*b` is exactly a coordinate
complement plus a constant offset, so signed bases are not a separate
quadratic representation class. After normalizing signs, the exhaustive
family is every sorted positive six-weight basis whose subset sums contain a
translated interval of 46 consecutive values. Every absolute weight is at
most 45: if one were larger than the interval span, pairing masks that differ
in that bit shows at most 32 masks could lie in the interval, fewer than the
46 required values. Exhausting all 3,533 basis/interval pairs finds no
stateless trade witness. Combined with the one-state positive-radix witnesses
above, the minimum over the entire six-coordinate Boolean affine/signed
family is therefore exactly one state at the trade layer. This does not cover ternary
digits, which require a different Boolean-variable budget. The exact census
is `research_results/linear_leaf/p47_trade_affine_radix_evasion.json`,
generated by `scripts/analyze_modular_trade_affine_radices.py`.

At modulus 31 the same-width higher-circuit comparison is also exhaustive.
Exactly four positive five-weight bases cover quotients `0..29`:
`(1,2,4,7,15)`, `(1,2,4,8,14)`, `(1,2,4,8,15)`, and
`(1,2,4,8,16)`. Their complete trade layer is empty, so all four appear
stateless under the four-row test. Full exposure rejects every one. Only
`(1,2,4,8,14)` has ambiguity on satisfying rows, producing four contextual
witness assignments; the other three each have one. Seven independently
reconstructed integer Farkas certificates cover all seven cases, with exact
zero quadratic moments and strictly negative contradiction right-hand sides.
Thus contextual same-width quotient radix does not remove the known p=31
higher-circuit obstruction, despite passing every four-row test. Certificates
are in `research_results/linear_leaf/p31_radix_farkas/`, checked by
`tests/test_p31_contextual_radix_farkas.py`.

A 512-ray circuit census for the most redundant basis `(1,2,4,7,15)` retained
seven exact projected predicates: three provably inequivalent signature
classes, with arities 8 through 10. The existing binary catalog contains 35
predicates, at least 17 inequivalent classes, and arities 6 through 12. The
radix sample is therefore narrower, but it is also smaller and was produced
by a different sampling campaign; this is suggestive evidence, not a
normalized proof that the alphabet has collapsed. In particular, the ratio
of proven classes to retained predicates is not smaller. The exact radix
census and its summary are
`research_results/linear_leaf/p31_radix_124715_state_circuits/` and
`research_results/linear_leaf/obstruction_alphabet_p31_radix_124715.json`.

Sign/offset normalization adds only four more five-coordinate cases at 31:
`(1,2,4,8,15)` at subset offset 1, `(1,2,4,8,16)` at offsets 1 and 2,
and `(2,3,4,8,16)` at offset 2. Hence the complete Boolean affine/signed
family has eight basis/interval pairs. Contextual multiplicity produces seven
additional satisfying-row assignments. All four shifted masters are
infeasible, and seven further exact integer Farkas certificates cover every
assignment. Together the two certificate sets close all 14 full-exposure
cases: no five-coordinate Boolean affine/signed quotient radix gives a
stateless modulus-31 leaf. The shifted certificates are in
`research_results/linear_leaf/p31_affine_farkas/`, checked by
`tests/test_p31_affine_radix_farkas.py`.

The exact full-exposure state ladder currently has verified one-state upper
bounds for primes 13, 17, 19, 23, 29, and 31. For 13 through 29 this matches
the fixed-bounded-quotient trade lower bound. At 31 the trade lower bound is
zero, but the exact higher-circuit Farkas certificate rules out the stateless
fixed witness and the verified one-state leaf supplies the matching upper
bound. Primes 37, 41, and 43 are the first unresolved growth cases; dedicated
one-state full-exposure runs now use exact trade-compatible starts. The
machine-readable separation between full exact upper bounds and trade-only
necessary bounds is `research_results/linear_leaf/full_state_ladder.json`,
generated by `scripts/summarize_modular_full_state_ladder.py`.

Trade compatibility alone is not a useful fixed-color heuristic for these
full runs. The original trade solver colored only semantic rows appearing in
residual trades and left every other valid inverse pair at state zero. Eager
all-row exposure rejects that particular coloring at 37, 41, 43, and the
two-state version at 47. These are witness rejections, not state-width lower
bounds: the joint color MIPs remain unresolved and may choose different
labels. `scripts/sample_modular_trade_state_witnesses.py` now randomizes every
unconstrained valid row while preserving every exact trade syndrome; several
diverse p47 colorings are being tested by fixed continuous exposure in
parallel. The rejected original p47 coloring is also undergoing exact integer
Farkas reconstruction so its higher-circuit obstruction can be reused safely.

The proposed reduction to a tiny finite obstruction alphabet also fails its
first census. The 35 stored exact modulus-31 projected circuits alone span
arities 6 through 12 and at least 17 inequivalent forbidden predicates under
row permutation, certified by distinct Hamming-weight, coordinate-incidence,
or pair-incidence invariants. Equal invariant signatures may split further,
so 17 is a lower bound. The inverse-three-cycle predicate is one recurring
family, not a complete alphabet. No uniform finite-alphabet theorem is
currently established; a proof must either classify the growing oriented-
matroid circuit family or show that all of it admits a bounded-width coloring
without enumerating templates individually. The reproducible census is
`research_results/linear_leaf/obstruction_alphabet_p31.json`.

The first confirmed obstruction above the four-row layer occurs at modulus
31. Its quotient-only LP is infeasible even though its residual trade set is
empty. `scripts/extract_modular_quotient_farkas.py` reconstructs an exact
12-row certificate: six valid zero rows and six invalid unit-margin rows have
identical complete degree-two moments, all ray weights are `+1/-1`, and the
summed right-hand side is `-6`. The invalid `y` values are two three-cycle
permutations of the valid inverses over the same six `x` values. The checked
certificate is `research_results/linear_leaf/p31_quotient_farkas_sparse.json`.

For one added state bit this circuit forbids 22 of the 64 colorings of its six
valid rows and permits 42; the forbidden family is complement-closed.
`scripts/analyze_modular_farkas_state_constraint.py` derives that constraint
without optimization. This is not an affine constraint over `F_2`: the
solution set of a consistent affine binary system has power-of-two
cardinality, whereas this circuit has exactly 42 allowed labelings. In
particular, it cannot be replaced by one XOR equation (which would split the
64 labelings 32/32), nor by any conjunction of XOR equations. Gaussian
elimination is exact for the four-row, one-state trade sublayer, but general
signed circuits induce nonlinear Boolean CSP constraints through matching
degree-two state moments.

A full SAT/Farkas one-state run learned 492 exact
higher-circuit clauses in 600 seconds but did not settle modulus 31. Its IIS
clauses typically mention 19--29 valid choices, while sparse dual-cone
optimization finds the much stronger width-six circuit. The next search
engine should therefore alternate sparse dual circuits with all of each
circuit's forbidden colorings, instead of learning one weak IIS clause per
candidate.

That circuit-level engine is now implemented. The state projection accepts
arbitrary exact integer ray weights, not only balanced unit rays: for each
upper coloring it matches the weighted moments `s` and `s*z_i` against every
lower coloring. `scripts/extract_modular_quotient_farkas.py --circuit-dir`
retains every sampled sparse ray and emits all of its forbidden colorings;
`scripts/prove_modular_one_state_from_circuits.py` combines them as a nonlinear
SAT instance, optionally including the operand-swapped image of every
circuit. The known 6+6 circuit and its swap impose 45 clauses but touch only
11 of the 30 inverse pairs. A 1,000-ray diversity campaign then retained 34
distinct projectable circuits. All still missed the same inverse pair
`(23,27)` and its swap, so a targeted dual run required that upper row and
found an exact 25-row circuit (12 upper, 13 lower, contradiction `-16`) that
forbids 300 of its 4,096 local colorings. The final 35-circuit family plus all
operand-swapped images touches all 30 inverse pairs and imposes 6,333 clauses,
but its nonlinear CSP remains satisfiable. Full semantic coverage is therefore
not itself a one-state lower bound; the surviving global colorings must still
be checked against the complete exposure cone.

`scripts/search_modular_quotient_one_bit_refinement.py` now accepts whole
constraint directories and swapped images, allowing those 6,332 circuit
nogoods to seed the unrestricted SAT/Farkas CEGAR loop in one run. This is the
direct implementation of the sparse-circuit alternation proposed above. The
loop terminates constructively after 44 SAT iterations and 52 exposure checks:
it starts with 6,176 distinct seeded choice clauses, finishes with 6,539 exact
conflicts, and returns the one-state certificate above after independent
exhaustive integer verification. Thus neither the standalone circuit CSP nor
the monolithic label/coefficient MIP is needed to decide this case.

The same constraints also accelerate constructive searches. Among the 870
trade-compatible operand-only XORs of two quadratic monomials at modulus 31,
the known circuit and its swap reject 669 by direct bit evaluation. Only 201
reach exact QUBO synthesis; 56 of those are factored forms already covered by
the earlier negative census, leaving 145 new nonfactored candidates. The
search script accepts these filters through `--state-constraint-source` and
`--include-constraint-swaps`. This is the intended circuit/solver division:
cheap exact structural obstructions prune witnesses, and the expensive
exposure LP sees only the unresolved residue.

The inverse-permutation structure is not unique to modulus 31.
`scripts/scan_inverse_three_cycle_circuits.py` recognizes it directly, without
an LP: it pairs two disjoint directed three-cycles whose changes to every
`x_i*y_j` moment cancel, then solves the remaining six-row quotient-bit moment
conditions exactly. An exhaustive scan through prime 127 finds the template
at 17, 31, 97, 109, 113, and 127. Every occurrence induces the same canonical
22-forbidden/42-allowed one-state predicate up to permutation of its six valid
rows. Thus this is a recurring higher-circuit family rather than a
modulus-31 accident. The checked scan is stored in
`research_results/linear_leaf/inverse_three_cycle_scan_127.json`. Its presence
at 17 also shows that the template is an additional constraint, not by itself
a lower bound of two state bits: the known exact one-state modulus-17 leaf
satisfies it together with that prime's other circuit constraints.

The circuit-intersection experiment keeps the local and joint questions
separate. `scripts/enumerate_modular_quotient_circuit_intersections.py`
samples extreme rays of the complete quotient-only dual cone, exactifies each
support, expands every balanced unit circuit into its full forbidden
predicate, and guards each circuit with a SAT selector. An UNSAT result would
therefore return a deletion-minimized circuit core. As a positive control, 32
ray trials at modulus 17 found four exact circuits and their intersection is
SAT. At modulus 31, 256 trials found five circuits: three instances of the
six-valid-row predicate, one eight-valid-row predicate forbidding 52 of 256
colorings, and one eleven-valid-row predicate forbidding 144 of 2048. Their
joint CSP is also SAT.

The active refinement engine can now search the entire currently installed
dual cone for sparse rays and, when it obtains a balanced unit circuit, add
all of that circuit's forbidden colorings at once. Seeded with the five-circuit
catalog, a bounded modulus-31 run discovered two additional eight-valid-row
unit circuits. `scripts/expand_modular_refinement_unit_conflicts.py` recovers
complete predicates from resumable refinement traces; the resulting seven
distinct circuits comprise three 12-row/22-forbidden, three
16-row/52-forbidden, and one 22-row/144-forbidden signed circuits. Their joint
one-state CSP remains SAT. Consequently these circuit families do not yet
prove that modulus 31 requires two state bits. The resumable exact trace is
`research_results/linear_leaf/state_ladder/p31_state1_resume_smoke.json`, and
the compact recovered catalog is
`research_results/linear_leaf/p31_refinement_unit_circuits.json`.

A SAT assignment for a sampled circuit catalog is not automatically an
exposing state. The seven-circuit modulus-31 CSP constrains 21 of the 30 valid
inverse pairs. With the remaining nine set to zero, its stored satisfying
labeling has a minimum-degree-three ANF extension on the valid rows with 18
terms. This is evidence that the catalog can admit states outside the small
monomial families, but `scripts/check_modular_circuit_state_exposure.py`
installs the complete 65,536-row lower system and proves that this particular
labeling's coefficient LP is infeasible. Thus it is not a modulus-31 leaf.

`scripts/solve_modular_quotient_one_state_mip.py` attacks the actual existence
question without a circuit catalog. It uses one binary choice for every valid
pair, continuous QUBO coefficients, all lifted lower bounds, and indicator
equalities selecting one zero-energy state per valid pair. At modulus 17 the
complete model found a state in 43 seconds and exact exhaustive verification
accepted the reconstructed integer QUBO. At modulus 31 a five-minute,
16-thread run explored 321 nodes without an incumbent or an infeasibility
proof; its status is `unknown`. A three-minute hybrid run with 344 exact
SAT/Farkas nogoods also remained unknown. These time limits prove neither
one-state feasibility nor two-state necessity; the later exact certificates
above supersede those historical resource-limited outcomes. The direct
artifacts are
`research_results/linear_leaf/p17_one_state_mip_check.json`,
`research_results/linear_leaf/p31_one_state_mip_check.json`, and
`research_results/linear_leaf/p31_one_state_mip_hybrid_check.json`.

Bounded SAT/Farkas runs now preserve both every exact learned conflict and a
pending labeling satisfying the accumulated clauses. This supports genuine
resumption and provides a valid MIP start for later hybrid runs; it does not
promote a pending labeling to a full exposure witness.

The original seven-circuit SAT model fixes 21 valid-pair labels and leaves
nine labels untouched. Its 512 completions have now been eliminated as one
exact SAT/Farkas fiber, rather than inferred from a single zero completion.
When those 21 labels are fixed, the 360 accumulated exact conflicts make the
SAT master UNSAT in 0.075 seconds without another coefficient check. A
deletion-minimal core contains only conflict 321: it fixes 15 of the 21 labels
in a forbidden pattern and therefore excludes all nine free bits at once. The
reconstructed signed Farkas support has 15 upper and 16 lower rows, exact
integer weights in `{+1,+2,-1,-2}`, identical degree-two moments, and
contradiction right-hand side `-17`. The independently checkable artifact is
`research_results/linear_leaf/p31_fixed_catalog_fiber_unsat_core.json`.
This proves that this particular catalog partial state has no exposing
completion; it does not exclude other assignments to the original 21 labels
and hence does not settle unrestricted one-state exposure.

The direct MIP also supports a scale-correct center objective: maximize the
invalid-row margin subject to `||Q||_1 <= 1`. Without that normalization the
margin objective is unbounded under QUBO scaling. On the modulus-17 control it
found positive margin `0.0043668` within 90 seconds, and exact reconstruction
again verified the leaf. The objective is therefore sound, although it was
slower than plain feasibility on that control.

The first unrestricted one-state CEGAR controls at 37, 41, and 43 also ended
as resource-limited `unknown`, after learning respectively 42, 84, and 58
exact conflicts in 30 minutes. They are neither lower bounds nor evidence for
a second state bit. The resumable artifacts are
`state_ladder/p37_state1_cegar.json`,
`state_ladder/p41_state1_cegar.json`, and
`state_ladder/p43_state1_cegar.json`; a second wave resumes those clauses and
increases sparse-ray diversification rather than restarting from scratch.

Only target-one certificates are needed asymptotically for fixed-`N` CRT.
For a nonzero target `t`, introduce a normalized right residue `y'`, use the
target-one leaf `x*y' == 1 (mod p)`, and add

\[
 t y'-y-pu=0.
\]

This is a linear equality, so its square is already a QUBO and its quotient
word costs `O(log p)` variables. A prime dividing `N` is detected by the
classical `gcd(N,p)` preprocessing and need not become a unit leaf.

Consequently a uniform `O(log p)` target-one leaf on a sufficiently dense
prime family would immediately change the direct CRT construction to

\[
 O(n)+\sum_i O(\log p_i)=O(n)
\]

variables. The finite certificates establish new exact leaves but do not yet
establish that uniform lemma. A publishable asymptotic claim still requires
either a symbolic nonnegative decomposition or an inductive coefficient/state
recurrence; extrapolating the LP successes would not be a proof.

Constantly many state bits are not required for this conclusion. If `s(p)` is
the extra state width beyond the quotient, then any proved
`s(p)=O(log p)` bound keeps every leaf at `O(log p)` variables and the full CRT
construction at `O(n)`. The observed coefficient-free ladder of at most two
bits is therefore far below the asymptotic ceiling, although the higher
Farkas/exposure layer is still the missing proof.

The payoff of that missing lemma is already quantified. Replacing only the
current `k_i**2` leaves by quotient-plus-two-state target-specific leaves gives
the first projection below. The second additionally reserves four complete
residue-width bands per prime for target normalization, canonical range
guards, and their quotients; it is deliberately conservative. Neither column
is labelled as a completed construction until the four-color lemma is proved.

| product bits | current exact CRT | one-state projection | two-state projection | normalized/range upper projection |
|---:|---:|---:|---:|---:|
| 1,024 | 13,861 | 4,469 | 4,601 | 8,989 |
| 2,048 | 29,637 | 8,845 | 9,079 | 17,795 |
| 4,096 | 63,039 | 17,517 | 17,936 | 35,232 |

`scripts/plan_crt_four_color_projection.py` regenerates these counts and
marks its JSON output `proved: false` so a conditional projection cannot be
mistaken for the existing exact 63,039-variable constructor.

Stored records can be checked without Gurobi. The verifier regenerates the
quotient/log witnesses and evaluates the complete lifted cube:

```console
python scripts/verify_modular_quotient_leaf_qubo.py \
  research_results/linear_leaf/subsets/p29_r2_s0c.json
```

`scripts/generate_linear_leaf_summary.py` applies the catalog priority
`(variables, maximum coefficient, nonzeros)` and regenerates the compact
`research_results/linear_leaf/catalog.txt` and `catalog.json` views.

## Practical dispatch

The recurrence is an upper-bound wrapper, not a mandate to replace a better
base case. A practical generator must minimize across all checked routes:

1. learned exact multiplication/square tiles at small widths;
2. solver-free windowed, schoolbook, Karatsuba, and Toom constructions;
3. cached fixed-modulus multiplication and squaring inside CRT;
4. the rectangular block recurrence using whichever base tile wins; and
5. NTT only after its measured variables, terms, and coefficient range all
   beat the alternatives.

Current small-width checked results make that ordering decisive. Full
`n x n` multiplication uses 14, 23, 34, and 47 auxiliaries at widths 4--7 in
the solver-free window family (the first three are generated measurements;
47 is the same closed-form one-saving continuation at width seven). Exact
learned squaring uses 1 and 2 auxiliaries at widths four and five; the current
solver-free window bounds at widths six and seven are 14 and 20 while the
low-auxiliary width-six search remains open. The NTT counts above are orders
of magnitude larger.

For fixed small moduli the radix catalog remains primary. Its zero- and
small-auxiliary `x*y mod p=k` and square certificates are precisely the
operations an NTT would otherwise expand into residue words, quotient words,
and butterflies. NTT does not help discover missing modulus-29 square entries
or missing residue classes at 81/128; those remain direct codebook/radix
problems.

## New common-factor atom

For nonnegative integer forms `R,S` and a Boolean selector `c`,

\[
 E(R,S,c)=RS+R-cR+cS
\]

is an exact zero-auxiliary penalty for

\[
 R=c(R+S).
\]

Indeed, `E=R(S+1)` when `c=0` and `E=S(R+1)` when `c=1`.  This atom can absorb
an entire bank of products sharing `c` whenever the surrounding arithmetic
already provides the two nonnegative residual forms.  It is implemented as
`nonnegative_product_selector_tile` and exhaustively tested.  The unresolved
research problem is arranging multiplication residuals so these forms are
shared across columns without paying `Theta(m)` fresh state per column.

## Redundant-radix multiplication codebooks

Binary factor and product words are not mandatory semantic coordinates.  An
exact subset-sum radix may represent one integer with several raw Boolean
words; the QUBO then needs only one zero-energy combined representative of
each semantic triple `(x,y,x*y)`.  These representation choices are
contextual: the selected raw word for `x` may depend on `y`, so an added radix
bit is more expressive than a fixed recoding bit while still remaining a
visible arithmetic variable.

A cheap predictor now has an exact small-width validation.  For each radix,
count the raw representatives in every semantic fiber and maximize the sum of
the logarithms of the resulting multiplication-domain sizes (the logarithm
of their geometric mean).  Among every tight four-coordinate factor radix
and every tight six-coordinate product radix at 3-by-3, this score selects
exactly the bases that generated the strongest closure cascade:

```
factor  = (1,1,2,3)
product = (1,2,4,6,12,24)
```

The same exhaustive score at 4-by-4 predicts
`(1,1,2,4,7)` and `(1,2,4,8,15,30,60,105)`.  Its zero-auxiliary exact core
probe is deliberately separate from the older split/fold recurrence.  This
is not a feasibility theorem, but it replaces blind radix enumeration with a
deterministic shortlist whose first retrospective prediction is correct.
The modular analogue is exposed by the `geometric` ordering in
`scripts/rank_complement_radices.py`.

The factor prediction is in fact a theorem.  With `n+1` positive weights
summing to `2^n-1`, the all-zero and all-one words are the unique endpoint
representations.  Distributing the other `2^(n+1)-2` raw words over the
`2^n-2` interior values maximizes their product when two counts are three and
all remaining counts are two.  `split_msb_basis(n,1)` attains exactly this
integer AM-GM bound: its two central values have three representatives, every
other interior value has two, and the endpoints have one.  It therefore
maximizes contextual factor-codebook entropy at every width.  What remains
open is whether a comparably clean product-radix theorem also guarantees an
exposed quadratic face.

The first width-four check is deliberately sobering: both the 17-variable
one-sided and 18-variable symmetric entropy-ranked candidates solve their
16-point diagonal cores in one exact iteration, but neither closes an omitted
product fiber.  Thus maximum codebook entropy is a strong basis prefilter and
an exact theorem for factor representation freedom; it is not by itself an
exposed-QUBO theorem.  The older folded-output 17-variable family remains the
stronger 4-by-4 closure frontier.

The strongest bases now form a width-independent family rather than an
unstructured enumeration.  For an `m`-bit factor, split its binary MSB
`2^(m-1)` into `s + (2^(m-1)-s)`.  With `q=2^m-1`, encode the product in the
tight folded basis

```
(1, 2, ..., 2^(m-1), q-1, 2(q-1), ..., 2^(m-1)(q-1)).
```

The two product subwords therefore express `z=p+(q-1)t`, with
`0<=p,t<=q`, and the weights sum exactly to `q^2`.  The functions
`split_msb_basis` and `folded_product_basis` expose this recurrence.  A
one-sided candidate has `4m+1` visible variables and zero auxiliaries: only
one more visible coordinate than the ordinary binary multiplication graph,
independent of width.  This is a basis recurrence, not yet a QUBO recurrence;
completion of the exact semantic graph is the decisive test.

For 3-by-3 multiplication the checked binary certificate uses 12 visible plus
4 auxiliary variables.  Three deliberately separated zero-auxiliary targets
are now under exact CEGAR growth:

| factor radices | product radix width | total variables | verified frontier | diagonal-seed max coefficient |
|---|---:|---:|---:|---:|
| binary / binary | 7 | 13 | core-UNSAT (this radix) | 2,756 |
| redundant 4-bit / binary | 6 | 13 | 41 / 64 | 540 |
| redundant 4-bit / redundant 4-bit | 6 | 14 | 36 / 64 | 48 |
| 4-bit split-MSB / binary | 8 | 17 | 31 / 256 | 35,143 (current core) |

The two redundant-factor rows are partial exposed faces, not full
multiplication QUBOs.  The binary/binary row is stronger negative evidence:
its 16-fiber low quadrant is exactly core-UNSAT, so that particular output
radix cannot encode the full graph at zero auxiliaries.  Nevertheless,
they establish that radix selection is computationally tractable at zero
auxiliaries and identify a useful seed.  Requiring the 16 points on `y=x` and
`y=7-x` with both factors redundant automatically closes the complete zero
row and zero column.  The resulting union has exactly 27 fibers.  With one
factor redundant it closes 22 fibers, and with only the output redundant it
closes 20.  Thus the factor radices, not merely removal of unreachable high
binary product values, are responsible for most of the boundary closure.

Growth retains the exact lifted witnesses and every compatible Farkas nogood,
then adds one uncovered fiber ranked by its current energy gap.  Alternative
beam branches show that the smallest gap is not always best: from a 35-fiber
13-variable core, adding `(7,1)` closed 39 fibers while several cheaper
choices closed only the required 36.  A general recurrence cannot yet be
claimed, but this gives a concrete search invariant: learn which added
semantic fibers trigger whole row, column, complement, or product-level
closures, then express those closures as reusable radix tiles.

The symmetric redundant-factor core has independently reached 36 of 64
fibers.  Exhaustive inspection of its 14-bit energy function finds only 40
zero raw words.  For factor values 3 through 6, no single radix
representation works across every covered counterpart: the representative of
`x` genuinely changes with `y`.  By contrast, 12 of the 13 represented
product values have a context-independent output word.  The extra factor
coordinate is therefore not merely a fixed recoding bit; it stores a
contextual multiplication/carry choice, precisely the mechanism a useful
recurrence would need to propagate.

There is also an exact negative control.  If operand exchange and permutation
of the two equal-weight factor coordinates are imposed as coefficient
symmetries, the complete zero-auxiliary 3-by-3 instance is UNSAT (two seeds,
460 exact CEGAR iterations each).  This only eliminates the
symmetry-restricted coefficient space, not the radix itself.  More
importantly, it shows that equal numerical weights must remain *labelled*:
their apparently interchangeable bits acquire different contextual roles.
Future radix searches must not quotient these coordinates merely because
their subset-sum weights agree.

The same split/fold family is under bounded exact core tests at 4-by-4 and
5-by-5.  The latter runs one 21-visible-variable, zero-auxiliary candidate at
a time because its dense verifier has `2^21` raw states.  These larger probes
are pattern tests only and are not reported as complete multiplication QUBOs
unless all semantic fibers close.

The first width lift is positive but partial: the 4-by-4 basis
`(1,1,2,4,7) / (1,2,4,8) / (1,2,4,8,14,28,56,112)` has grown from a
16-fiber diagonal seed to a verified 31-of-256 core with 17 visible variables
and no auxiliary.  At this frontier, factor value 10 and product value 210
already require context-dependent raw representatives.  The first 5-by-5
candidate timed out before a CEGAR iteration, so further width-five work
requires a streamed or implicit separation oracle rather than broad dense
enumeration.

The exact problem, solver, core campaigns, and adaptive growth are implemented
in `ExistentialRadixMultiplicationProblem`,
`scripts/search_radix_multiplication_codebook_cegar.py`,
`scripts/run_remote_radix_mul3x3_core16.sh`, and
`scripts/grow_radix_multiplication_semantic_core.py`.

## What can honestly be claimed now

The repository now contains an executable proof of the rectangular
recurrence, exact modular NTT building blocks, and a rigorous route from a
known `O(m log m)` bounded-degree square circuit to an exact sparse
`O(M log m)` QUBO.  The asymptotic statement by itself should not be announced
as a new quantum multiplication algorithm: it follows from a known classical
circuit upper bound plus standard nonnegative gate-penalty composition.

A potentially publishable and experimentally striking claim needs at least
one additional result:

1. a practical square engine with measured constants that beats existing
   multiplier QUBOs at annealer-sized widths;
2. a topology-aware embedding with materially fewer physical qubits;
3. successful anneals on random semiprimes beyond prior no-preprocessing
   records; or
4. a genuinely new direct recurrence, such as a residual-sharing use of the
   common-factor atom, with better constants or hardware precision than the
   circuit construction.

Logical variable count alone is not enough.  Physical minor-embedding size,
chain length, coefficient precision, spectral gap, and success probability
must all be reported.

## Primary references

- David Harvey and Joris van der Hoeven, *Integer multiplication in time
  O(n log n)*, Annals of Mathematics 193 (2021), 563--617.
  https://annals.math.princeton.edu/2021/193-2/p04
- Peyman Afshani, Casper Benjamin Freksen, Lior Kamma, and Kasper Green
  Larsen, *Lower Bounds for Multiplication via Network Coding*, ICALP 2019.
  https://doi.org/10.4230/LIPIcs.ICALP.2019.10
- Giuseppe Spallitta, Sebastiano Vigna et al., *Effective prime factorization
  via quantum annealing by modular locally-structured embedding*, Scientific
  Reports 14 (2024). https://doi.org/10.1038/s41598-024-53708-7
- Triantafyllos Xylouris, *On the least prime in an arithmetic progression
  and estimates for the zeros of Dirichlet L-functions*, Acta Arithmetica 150
  (2011), 65--91. https://eudml.org/doc/279129
- Martin Kumm et al., *Multiplierless Design of Very Large Constant
  Multiplications in Cryptography*, 2022. https://arxiv.org/abs/2205.10591
- Jean-Guillaume Dumas et al., *Generic design of Chinese remaindering
  schemes*, 2010. https://arxiv.org/abs/1005.0830
- Jean-Guillaume Dumas, *Fast arithmetics using Chinese remaindering*, 2008.
  https://arxiv.org/abs/0806.1722
