# Bounded-coefficient symmetric popcount QUBOs

## Scope

There are two related but different objects:

1. a symmetric constraint, `popcount(x) in K`;
2. a symmetric gate relation, `z = [popcount(x) in K]`.

The first is enough when a larger model merely requires a predicate to hold.
The second is needed when the Boolean result is routed to another gadget.
The formula `min_{k in K}(popcount(x)-k)^2` directly establishes the first,
not the second.  The output-substitution formulas in the original logic-QUBO
paper address the second for the important interval and parity families.

`compiler/symmetric_qubo.py` now provides exact, solver-free constructors for
both objects.  It reports complemented input/output ports explicitly.  A
complemented physical port `p` represents the semantic value `1-p`; this is a
free NOT/gauge choice and introduces no QUBO variable.

## Interval theorem and the coefficient tradeoff

Let `s` be the semantic popcount and accept `L <= s <= H`.  Complement any
`L` input ports, so

```
s - L = -p_0 - ... - p_(L-1) + p_L + ... + p_(n-1).
```

Choose positive selector weights `w_j` summing to `H-L-1`, with consecutive
subset-sum gaps at most two, and set

```
D = s - L - sum(w_j z_j).
Q = D(D-1)/2.
```

Every selector label supplies the two consecutive roots `D=0,1`.  Hence the
existential zero set is exactly the interval.  The polynomial is
integer-valued and has integer QUBO coefficients.  If `w=max(w_j)`, then

```
max |Q coefficient| <= w^2.
```

The greedy bounded two-complete radix minimizes the selector count under the
chosen digit cap.  Important endpoints of the tradeoff are:

- minimum-label construction: `ceil(log2(H-L+1))-1` selectors;
- max-|Q| one construction: `H-L-1` selectors of weight one;
- singleton `s=L`: the gauge-centered square has no selector and max-|Q| two.

Thus coefficient relaxation can be selected explicitly rather than obtained
by a second ILP polish.

## Arithmetic progressions and modular popcount

For

```
K = {a, a+m, ..., a+qm},
```

complement `a` input ports, choose a complete radix `w_j` for `0..q`, and use

```
D = s - a - m sum(w_j z_j),
Q = D^2.
```

This is exact and solver-free.  If `w=max(w_j)`, then

```
max |Q coefficient| <= 2 m^2 w^2.
```

Unary quotient digits therefore give a max-`2m^2` construction with `q`
selectors.  In particular:

- parity (`m=2`) has a max-|Q| eight construction;
- popcount modulo three has a max-|Q| eighteen construction;
- a requested dyadic cap chooses the largest complete-radix digit that meets
  the cap, automatically trading selectors for coefficient resolution.

The max-Q2 parity gadgets found by unrestricted synthesis remain useful, but
they are specialized improvements below the direct-square family's natural
cap.  They should not be used as the universal design constraint.

For the routed XOR gate itself, include the output in the quotient identity:

```
popcount(x) - z = 2 sum(w_j y_j).
```

Squaring is already ideal because a wrong output leaves an odd left-hand
side.  A complete radix for `0..floor(n/2)` supplies every valid quotient.
Unary weights therefore give a solver-free `floor(n/2)`-auxiliary, max-Q8
multi-XOR/XNOR.  This is implemented by `symmetric_parity_gate_qubo`; a
larger coefficient cap selects wider complete-radix digits.  At seven inputs
the exact bounded-state model proves that three auxiliaries are minimal at
cap eight and four are minimal at cap four within the declared model.

## Arbitrary symmetric accept sets

Let `K` be arbitrary and choose an anchor `a in K`.  Complement `a` input
ports.  Give every `k in K-{a}` a selector `y_k` and define

```
D = s-a - sum((k-a)y_k).
Q = D^2 + sum_{i<j} y_i y_j.
```

No selector means `a`; exactly one means the selected accepted weight; the
positive pair term rejects every multi-selector label.  This proves a
solver-free `|K|-1`-auxiliary upper bound for every symmetric constraint.
The constructor tries every anchor and retains the best coefficient/nnz/L1
gauge.

For the full gate relation there is a stronger universal construction.  Give
the popcount its thermometer word

```
u_j = [s >= j],  1 <= j <= n.
```

The nonnegative max-two penalty

```
(sum(x_i)-sum(u_j))^2 + sum(u_(j+1)(1-u_j))
```

forces the unique thermometer representation.  After complementing the
output when `f(0)=1`, let `g(0)=0` and write the telescoping identity

```
g(s) = sum((g(j)-g(j-1))u_j).
```

Every finite difference belongs to `{-1,0,1}`.  Squaring the output balance
and adding it to the thermometer penalty gives an exact solver-free
`n`-auxiliary, max-|Q| at most four encoding for **every** `n`-input symmetric
gate.  This is independent of the arithmetic structure of the accept set.
Structured interval/AP substitution formulas can use exponentially fewer
auxiliaries; the thermometer compiler is the bounded-coefficient universal
fallback.

### A universal max-Q2 gate compiler

The max-four bound is not the final constructive coefficient bound.  Make
three copies `a_j,b_j,c_j` of each thermometer coordinate and synchronize
them with the nonnegative repetition cell

```
a_j + b_j + c_j - a_j*b_j - a_j*c_j - b_j*c_j.
```

Its zero set is exactly `000,111`, and every nonzero value is one.  Put the
popcount square on `a`, the monotonicity terms on `b`, and the output-balance
square on `c`.  At a joint zero all three words agree and are the unique
thermometer representation, so the projected gate relation is unchanged.
No coefficient accumulates past two: each state field receives at most one
unit from its main penalty and one from the repetition cell, while every
square coupler is already at most two.  Therefore **every n-input symmetric
Boolean gate has a solver-free ideal QUBO with 3n auxiliaries and max-|Q| at
most two**.  This is a uniform upper bound, not an auxiliary-optimality claim;
the bounded synthesis catalog below searches for much smaller witnesses.

The gate bound immediately gives a coefficient-two construction for every
symmetric constraint as well.  Reinterpret the output as one more hidden bit
and pin its semantic value to one.  The physical pin either cancels the
output's unit field or raises it to two, so the coefficient cap is unchanged.
Thus every `popcount(x) in K` has a solver-free max-Q2 encoding with `3n+1`
auxiliaries, including arbitrary accepted sets that are neither intervals nor
arithmetic progressions.

The implementation also retains the default-row/at-most-one construction as
an independent correctness control, but it is normally dominated by the
thermometer formula.

The separate bounded-gate synthesizer improves these uniform upper bounds.
For a chosen coefficient cap and auxiliary count it searches all free-NOT
gauges and an arbitrary Boolean state word for each semantic popcount.  The
QUBO coefficients are permutation-symmetric within the complemented and
uncomplemented input groups, but the state code is not restricted to unary,
binary, or thermometer form.  SAT results are expanded and exhaustively
verified as ordinary QUBOs.  UNSAT is exact only inside this declared
permutation-symmetric, functional-witness model; it is not a global QUBO
lower bound.  This distinction lets the generated catalog record honest
minimum proofs where every smaller auxiliary count closes, and mark the
remaining entries as best-known when an intermediate solve times out.

## Technology mapping and the zero-hidden-variable boundary

`compiler/symmetric_gate_technology.py` exposes these records as technology
cells.  It recognizes a truth-table cut exhaustively up to free input/output
negations and input permutation, looks up the lexicographically best cell at
the requested coefficient cap, and falls back to the closed-form max-Q4 or
max-Q2 compiler when the exact catalog does not cover that fan-in.  Thus the
technology API is total for every cap at least two and every symmetric accept
set; no solver is invoked by technology mapping.

There is also a useful structural warning about "zero auxiliary" cells.  If
an explicit-output gate has no hidden variable, write its QUBO as

```
Q(x,z) = A(x) + z B(x),
```

where `B` is affine.  Zero energy on the correct output and positive energy
on the wrong output imply `B(x)>0` on the zero class and `B(x)<0` on the one
class.  Hence every direct zero-hidden-variable QUBO gate is necessarily a
strict linear-threshold function (although threshold separability alone is
not sufficient for a particular bounded QUBO).  For an ungauged symmetric
gate this restricts accepted popcounts to an initial or final interval.  It
explains why AND/OR and majority/minority recur as direct cells, while parity
and irregular accept sets require state supplied either by private witnesses
or by reusable wires already present in a larger circuit.  The synthesis
problem is therefore properly a **DAG technology-mapping** problem: a cell
with hidden state may become zero-*additional*-auxiliary when that state is
an existing reusable signal, but it is not a direct zero-hidden-variable
gate in isolation.

For symmetric one-output gates this boundary can be completed.  Average any
putative QUBO over every input permutation and write
`E(s,z)=A(s)+z B(s)`, where `A` is quadratic in popcount `s` and `B` is
affine.  On every rejected popcount `A(s)=0`; on every accepted popcount
`A(s)+B(s)=0`.  If either output class contains three distinct popcounts,
the corresponding quadratic polynomial is identically zero, contradicting
strict positivity for the wrong output in the other class.  Hence:

- at fan-in at least four no nonconstant symmetric gate has a direct
  zero-private-auxiliary QUBO;
- at fan-in three the only nonconstant direct families, up to complement,
  are majority/minority;
- at fan-in two the direct families are the initial/final thresholds
  (AND/OR and complements); parity is not linearly separable.

Global exact ILP gives minimum max-Q two for both two-input AND and
three-input majority in a one-complemented-input gauge.  The cells are
recorded in `qubo_gadgets.json`.  This is a physical-gauge result: a composed
circuit must choose each shared signal polarity consistently.  Complementing
one variable is logically free but need not preserve the coefficient bound
of an already assembled QUBO.

## What the five/six-input catalog says

The symmetric space is small: it has `2^(n+1)` functions, because a function
is determined only by which of the `n+1` popcounts it accepts.  The generated
catalog exhausts all 64 five-input and 128 six-input accept sets:

- five inputs: 21 interval sets, 27 arithmetic-progression sets, 31 sets in
  neither class (the classes overlap);
- six inputs: 28 interval sets, 41 arithmetic-progression sets, 80 sets in
  neither class.

For the universal thermometer **gate** construction, the exact emitted
coefficient distribution is:

| inputs | max-Q2 | max-Q3 | max-Q4 | total |
|---:|---:|---:|---:|---:|
| 5 | 4 | 28 | 32 | 64 |
| 6 | 4 | 40 | 84 | 128 |

Thus no five- or six-input symmetric gate needs a coefficient above four in
this construction.  This does not claim auxiliary minimality: every row uses
`n` thermometer auxiliaries, while the paper's range/parity formulas and the
small exact gadget catalog often use far fewer.

Every record contains explicit coefficients, port polarities, a Pareto set of
structured constraint constructions, and the general gate-relation upper
bound.  This makes exhaustive function search unnecessary for the symmetric
part of the technology library.  Expensive extension search should focus on
relations not determined by one popcount, especially counters and fused
product/carry gadgets.

The exact bounded-state census improves those formula-only rows.  At five
inputs all 64 functions have a max-Q2 certificate with at most five hidden
bits, and all have a max-Q4 certificate with at most four.  At six inputs all
128 have max-Q4 with at most four hidden bits; max-Q2 synthesis finds 94
functions with at most eight hidden bits (92 already by six), while the
remaining 34 use the universal 18-bit coefficient-two formula.  Complete
auxiliary minimality in the declared symmetric model is proved for 46/64
five-input max-Q2 rows and 38/128 six-input rows; intervening timeouts remain
best-known results, not lower bounds.  The full distributions and proof
labels are recorded in
`research_results/bounded_symmetric_gate_campaign/RESULT.md`.

## Artifacts

- `compiler/symmetric_qubo.py`: solver-free constructors and exact audits;
- `compiler/bounded_symmetric_gate_qubo.py`: exact cap/auxiliary synthesis;
- `compiler/symmetric_gate_technology.py`: catalog loader, free-gauge cut
  recognizer, and solver-free cap-specific fallback;
- `scripts/generate_symmetric_popcount_catalog.py`: deterministic generator;
- `scripts/generate_bounded_symmetric_gate_catalog.py`: resumable exact
  coefficient-frontier generator;
- `scripts/extend_bounded_symmetric_gate_catalog.py`: targeted continuation
  of formula-backed frontier gaps;
- `sat_qubo/data/qubo_symmetric_popcount.json`: machine-readable formulas;
- `sat_qubo/data/qubo_symmetric_popcount.txt`: compact human summary;
- `sat_qubo/data/qubo_symmetric_gate_bounded.json`: explicit gate frontiers;
- `sat_qubo/data/qubo_symmetric_gate_bounded.txt`: compact gate summary;
- `tests/test_symmetric_qubo.py`: exhaustive checks through six inputs and
  coefficient-bound tests through larger fan-ins.

The existing small relational gadget catalog remains separate.  OR is not
missing from its NPN census: it is the input/output-complemented form of AND,
and XNOR is similarly the complemented-output form of XOR.  The new port
polarity fields make these equivalences explicit.
