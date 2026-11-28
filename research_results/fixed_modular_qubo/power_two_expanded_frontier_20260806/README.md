# Power-of-two expanded radix frontier at modulus 256

The catalog sequence at target one is:

- mod 16: binary left basis, `maxQ=2`;
- mod 32: binary left basis, `maxQ=2`;
- mod 64: binary left basis, `maxQ=2`;
- mod 128: binary left basis plus a duplicated weight 64, `maxQ=2`.

This directory fixes the disciplined next search family at modulus 256.
Starting from `[1,2,4,8,16,32,64,128]`, `bases_width9.json` contains every
single duplicated power-of-two weight and `bases_width10.json` every unordered
pair of duplicated power-of-two weights.  The minimum 18-variable frontier is
therefore searched in the two distributions `(10,8)` and `(9,9)`, up to
operand exchange.  No arbitrary non-dyadic expansion belongs to this control.

The other basis need not itself be dyadic: the successful mod-128 certificate
uses `R=(42,52,56,16,32,64,29)`.  A separate all-dyadic control is useful, but
must not be confused with the stronger one-dyadic-side conjecture.

The solver-free inverse-polynomial constructor independently gives an
18-variable, zero-auxiliary mod-256 leaf with two majority radix coordinates.
Its raw direct penalty has `maxQ=3`.  Exhausting all `2^18` Boolean complement
gauges found 1,968 gauges with `maxQ=2`; mask 10506 is the first that preserves
both fixed-one coordinates.  Absorbing its affine offsets into the radices
gives the exact, exhaustively verified certificate

```text
L=(163,86,204,200,240,224,192,128,64,128)
R=(11,254,4,248,16,32,64,128)
vars=18 aux=0 maxQ=2 nnz=37 L1=56
```

The all-dyadic scans remain useful controls for the stronger claim that only
duplicated power-of-two weights are required before the conjugate/gauge step.

## What the two compact certificates are

The modulus-128 and modulus-256 entries are not isolated MILP accidents.
Write the odd operand in a Boolean chart

```text
x(a) = 1 + sum_i 2^(i+1) a_i.
```

Take the exact Boolean-lattice Mobius expansion of `x(a)^-1`.  The constant
and singleton terms provide one fixed coordinate and one copied coordinate
per free input bit.  Nonlinear terms are then collected with the identity

```text
ab + ac + bc - 2abc = majority(a,b,c).
```

The majority output is a genuine radix coordinate and its graph has the
direct nonnegative quadratic penalty

```text
ab + ac + bc - 2z(a+b+c) + 3z.
```

At `r=7` one such coordinate gives the duplicated weight 64 in the displayed
modulus-128 basis.  At `r=8` two such coordinates suffice.  Complementing
selected Boolean coordinates is a QUBO gauge transformation; negating their
radix weights and absorbing the affine offset into the fixed coordinate turns
the pre-gauge inverse chart into exactly

```text
L=(163,86,204,200,240,224,192,128,64,128)
R=(11,254,4,248,16,32,64,128).
```

Thus the strange-looking residues are the signed/gauged form of a structured
Mobius-plus-majority construction.

## Linear intrinsic state width

There is a stronger arithmetic compression than counting Mobius monomials.
Subtract the constant and singleton finite differences from the inverse and
write

```text
x(a)^-1 = 1 + sum_i alpha_i a_i + 64 S_r(a)  (mod 2^r).
```

Every nonlinear finite difference is divisible by 64.  The exact census in
`mobius-state-width.json` first showed, for `7 <= r <= 16`, that `S_r` assumes
every value modulo `2^(r-6)`.  This is now proved for every `r >= 7`.
Toggling `a_(j+2)` changes `x=1+2u` by `d=2^(j+3)`; after subtracting the
singleton finite difference, the inverse changes by

```text
d (x-1) (x+1+d) / ((1+d) x (x+d)).
```

After division by `2^(j+6)`, its parity is
`u(u+1)/2 = a_0 XOR a_1`.  Higher input bits cannot affect state bit `j`.
Fixing that XOR to one therefore makes the state map triangular with unit
diagonal at every width and proves surjectivity.  Consequently its
information-theoretically minimal radix uses exactly `r-6` state bits.
Constant, copied singleton, state, and binary input coordinates would total

```text
r + (1 + (r-1) + (r-6)) = 3r-6
```

variables.  This gives 15 and 18 at `r=7,8`, exactly the two compact
certificates above.  The census remains a finite regression test of the
all-width algebraic proof.

This is a linear *radix/codebook* theorem candidate, not yet a linear QUBO
theorem: binary encodings of the state graph cease to have an ideal quadratic
separator at `r=8`.  The successful majority coordinates are nonlinear state
charts selected precisely because their graphs are quadratically exposable.

The exact ANF audit in `state-anf.json` rules out a tempting shortcut.
Triangular with unit diagonal does **not** make this an `F_2`-linear system.
On `a_0 XOR a_1 = 1`, the direct state-bit degrees for `j=0,...,9` are
`1,1,2,3,4,5,6,7,8,9`.  After replacing the earlier input coordinates by
the earlier state coordinates, the forward-substitution offsets still have
degrees `0,1,2,3,4,5,6,7,8,9`, with ANF term counts
`0,1,2,10,13,27,49,114,250,476`.  Thus invertibility is linear-information
structure, but naive forward substitution is not a proved linear-size Boolean
circuit.  A compact factored recurrence remains the missing construction.

`state-recurrence.json` tests the stronger carry-chain possibility rather
than inferring circuit size from flattened ANFs.  Regard the triangular map
as a low-to-high transducer: after a prefix of `a2,a3,...` has been read, two
prefixes are equivalent only when every continuation gives the same remaining
state bits.  Backward minimization gives the exact maximum numbers of residual
classes

```text
horizon state bits:       8   10   12   14   16    18
a0=0 residual classes:   23   51  120  345  822  1837
a0=1 residual classes:   21   53  121  334  828  1838
```

Thus the natural chart is not hiding an ordinary bounded-state carry: an
exact online implementation through horizon 18 needs at least 1838 states,
or 11 bits of internal memory, rather than the two states of a one-bit carry.
Independently, each tested forward offset through state bit 14 needs the full
suffix of all earlier state coordinates; no bounded suffix suffices.  These
are exact finite-width obstructions to this particular coordinate order, not
an asymptotic circuit lower bound.  A different hidden state, non-online
factorization, or different radix chart may still have a linear circuit.

## Exact frontier ledger

## Boolean quotient-space lift recurrence

The lift from modulus `2**r` to `2**(r+1)` can be separated without an
integer solver.  Fix representatives of every existing affine radix weight
modulo `2**r`.  Each weight has only two lifts modulo `2**(r+1)`, differing
by `2**r`; consequently the remaining high-bit error is a Boolean column
modulo the GF(2) span of the existing coordinate columns.  Direct AND and
majority cells can be tested in this quotient by packed-bit Gaussian
elimination and meet-in-the-middle XOR, rather than by another global QUBO
MILP.

`scripts/derive_dyadic_quadratic_gate_lift.py` implements this exact lift.  It
starts from the proved exponent-seven majority leaf and independently
recovers the known compact sequence before transferring beyond it:

| exponent | new majority cells | total state cells | affine radix variables |
|---:|---:|---:|---:|
| 7 | base 1 | 1 | 13 |
| 8 | 1 | 2 | 16 |
| 9 | 2 | 4 | 20 |
| 10 | 2 | 6 | 24 |
| 11 | 4 | 10 | 30 |
| 12 | 4 | 14 | 36 |
| 13 | 6 | 20 | 44 |
| 14 | 7 | 27 | 53 |

Every row is solver-free after the Boolean recurrence is chosen and every
affine modular identity is exhaustively verified over all odd residues.  At
exponents eleven and twelve the same four shifted cells close the carry
coset.  At the next Lucas boundary two additional nested-majority cells are
required, and exponent fourteen requires one more.  The selected raw
majorities include the anti-diagonal family
`majority(x0, xi, xj)` with `i+j=r-4`; the additional cells are nested
majorities of earlier anti-diagonal states.

This is a constructive improvement in method, but not the requested linear
compiler.  Preserving every old state makes the observed gate count grow
triangularly.  The quotient calculation localizes the remaining problem:
replace each equal-top-weight XOR group by a jointly exposed state of bounded
width, or find an invertible recoding that discards old cells.  Treating the
individual majority outputs as permanent coordinates gives an exact bounded-
fanin DAG, but appears quadratic rather than linear.

### Rebased nested-majority continuation

The state family need not retain the inferior ten-direct-majority basis at
exponent eleven.  Replacing it with the independently verified nine-state
basis (whose last cell is `M(x3,x4,M(x0,x1,x2))`) changes the next quotient.
That rebased chart lifts to exponent twelve with four cells:

```
M(x0,x1,x7)
M(x0,x2,x6)
M(x0,x3,x5)
M(x0,x3,M(x3,x4,M(x0,x1,x2)))
```

This gives a 35-coordinate affine radix at modulus 4096, improving the prior
36-coordinate chart.  The aux-free shared-DAG compilation has 35 total
variables, 107 nonzero coefficients, and `max|Q|=6`, improving the old row in
both variable count and coefficient magnitude (`36`, `11`).
`direct_power_two_majority_dag_qubo_r12()` separately compiles the same radix
using bounded-fanout copy chains and the local max-Q2 majority cell.  Its
audited metrics are 35 radix coordinates, 35 local/routing auxiliaries, 70
total variables, 233 nonzero coefficients, and strict `max|Q|=2`.  All 2048
odd inverse semantics are generated and verified in both forms.

`scripts/derive_dyadic_compact_state_lift.py` also searches an affine lift
coset for one bounded-fanin ideal graph state, and then for a nested two-cell
block.  It recovers the small-width majority cells.  The current canonical
function-representative search does not find a one-cell continuation at
exponent nine or a two-cell continuation at exponent eleven; this is a
restricted search result, not a global impossibility proof.  The positive
rebase above is the important lesson: periodic global state replacement can
strictly beat permanent anti-diagonal accumulation.

The power-of-two result now has four deliberately separate layers:

1. **Proved information theorem:** the displayed inverse decomposition needs
   exactly `r-6` nonlinear state bits and has the ideal `3r-6` coordinate
   count.
2. **Proved working QUBO compiler:** a downward-connected support of size
   `S(r)` compiles to an exact `maxQ=2` QUBO with `2*S(r)` variables and
   `O(S(r))` nonzeros.
3. **Exact finite closed doors:** the direct binary state graph is not an
   ideal zero-auxiliary quadratic graph from `r=8`; the forward map is not
   affine; the natural online transducer requires 1,838 residual states by
   horizon 18; and the particular 21-variable XOR merge has a rational
   row-span obstruction.
4. **Open asymptotic step:** neither `S(r)=O(r)` nor a different linear-size
   quadratically exposable chart has been proved.

The natural feature space contains `binom(r-6,2)` state-state pairs, but that
is not a quadratic coupler lower bound.  The finite audits do not prove that
every natural-chart circuit is superlinear, much less that every chart is.
The remaining routes are (a) a different radix/state chart, (b) a non-online
factored or divide-and-conquer circuit, and (c) local constraints that imply
the inverse relation without explicitly constructing the binary state word.
Further ANF expansion in the current chart is not one of the priority routes.

## First aggregate-state improvement past the majority-only band

At `r=11`, six majority substitutions leave ten Mobius monomials.  Those ten
terms depend only on the four low input bits, are multiples of 64, and their
sum takes only eight values modulo 2048.  Four state coordinates with weights

```text
(64,256,960,1344)
```

replace all ten monomial coordinates.  Their complete four-input/four-output
graph has an exact integer quadratic separator with `maxQ=3`.  Composing that
tile with the six majority penalties and copied affine coordinates gives the
exhaustively verified constructor now returned by
`direct_power_of_two_unit_product_qubo(11)`:

```text
modulus=2048  L=21  R=11  total=32  aux=0  maxQ=4  nnz=95  L1=162.
```

The previous direct construction used 38 variables.  This is finite-width
evidence for aggregate-state compression, not yet the uniform recurrence.
The active lift campaign tests whether each new stabilized state bit can be
exposed with a bounded number of additional state coordinates.  An exact
server certificate has already ruled out two auxiliary coordinates at
`maxQ=2` for the first carry control; higher bounds and three-coordinate
controls remain in progress.

A complementary sparse-regression search used every signed two-input AND and
signed three-input majority on the relevant low input window as candidate
radix coordinates.  It recovered the known `r=8` two-majority formula and
proved a four-gate optimum at `r=9` within that complete gate library.  The
best verified coordinate counts currently are:

| r | state information minimum | direct gate/state coordinates | total leaf variables | status |
|---:|---:|---:|---:|:---|
| 7 | 1 | 1 | 15 | exact majority |
| 8 | 2 | 2 | 18 | gate-library optimum |
| 9 | 3 | 4 | 22 | gate-library optimum |
| 10 | 4 | 6 | 26 | verified incumbent |
| 11 | 5 | 10 | 32 | verified aggregate-state tile |
| 12 | 6 | 14 | 38 | verified signed-majority incumbent |

For `r=12`, the 14 signed-majority radix formula has `aux=0`, `maxQ=11`,
`nnz=107`, and `L1=198`; it replaces the former 43-variable default direct
leaf.  Variable minimization was the first objective here.  Complement-gauge
and routing passes for its coefficient profile remain separate work.  The
long optimality run has not proved that 14 is minimum.  Searches at `r=13`
and `r=14` are active, specifically to measure whether the exposure overhead
over the `3r-6` information floor has bounded increments.

The apparent correction-count sequence must be stated carefully.  The raw
inverse-polynomial construction uses one correction at exponent seven, two at
exponent eight, and four at exponent nine.  Thus the direct sequence is
`1,2,4`, not yet `1,2,3`.  Nevertheless, the first and fourth exponent-nine
corrections both have weight 256 modulo 512, so

```text
256*u + 256*v = 256*(u xor v) (mod 512).
```

This gives an exact 21-variable radix codebook: nine binary input coordinates,
nine affine inverse coordinates, and three correction coordinates of weights
`256,384,448`.  It is not, however, a QUBO codebook.  The obvious local
five-input/three-output correction graph has no quadratic separator.  For the
invalid state `(00110;000)`, whose required output is `100`, the complete
quadratic feature vector is an explicit rational linear combination of 16
valid feature vectors, with coefficients in `{+1/2,-1/2}`.  Consequently
every quadratic form that vanishes on the valid graph also vanishes on this
invalid state.  The machine-readable exact identity is stored in
`r9-three-correction-exact-no-qubo.json`.  Independently, the complete
256-row continuous feasibility LP is infeasible.  Adding the five
already-present input copies and asking one 13-variable tile to enforce both
copy equality and the correction graph is also continuously infeasible on all
8192 assignments.  This rules out every coefficient scale, not merely
maxQ two.  Fixing all remaining coordinates of the global codebook to any
valid values restricts a hypothetical global separator to this impossible
13-variable separator.  Hence the specific XOR-merged 21-variable codebook is
quadratically impossible even though its modular radix representation is
exact.  Exhausting all 64 complete three-digit radices for the same correction
residue does not evade the obstruction: every induced state graph has an exact
rational row-span collision.  Therefore a 21-variable construction would
have to change the affine singleton part of the inverse representation as
well as the three correction coordinates; merely recoding the same residual
in another radix cannot work.

## Constructive modulus-512 lift

The dyadic-expansion idea extends one step further without a solver.  The
raw inverse polynomial modulo 512 has four majority corrections of weights

```text
256, 384, 448, 256.
```

Expand them as

```text
128+128, 128+256, 64+128+128+128, 128+128.
```

The repeated input pairs would otherwise accumulate coefficients of three or
four.  Split the binary input weights `4=2+2` and `8=4+4`, enforce each pair
as equal, and route the five duplicated-majority tiles between the copies.
This first, strict all-dyadic decomposition gives the exact leaf

```text
n=512 k=1
L=(1,170,204,56,240,480,448,384,256,
   128,128,128,256,64,128,128,128,128,128)
R=(1,2,2,2,4,4,16,32,64,128,256)
vars=30 aux=0 maxQ=2 nnz=87 L1=114
```

Every constraint is a nonnegative fixed-bit, equality, or five-variable
duplicated-majority penalty, so exactness follows compositionally.  The 256
unit witnesses are also enumerated explicitly.  This result is not claimed
variable-optimal: the unsplit direct codebook uses 22 variables at maxQ=3,
and a server MILP is testing whether that same 22-variable codebook admits
an integer maxQ-two separator.  The XOR-compressed 21-variable codebook above
has now been ruled out by the exact local continuous obstruction.  The
30-variable construction is instead a proof that dyadic splitting removes the
coefficient obstruction at the next width.

## Compact power-split compiler through 12 bits

The strict decomposition above is not necessary.  A duplicated-output tile
only requires the two radix weights to sum to the original correction weight.
For a non-power-of-two weight `w`, peel off its lowest power of two `d` and
use `(d,w-d)`; for a power of two use `(w/2,w/2)`.  If an interaction pair is
still congested, add a congruent zero-sum clone pair `(2^(r-1),2^(r-1))` and
route the local tiles between the clones.  Thus every *new routing increment*
is dyadic even though one companion radix coordinate may retain a non-dyadic
remainder.

The same compiler handles duplicated-output AND tiles once residual monomial
coordinates first appear.  Processing the inverse AND DAG and the majority
hypergraph separately gives these solver-free, exact results:

| r | modulus | L vars | R vars | total | aux | maxQ | nnz | L1 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 256 | 10 | 8 | 18 | 0 | 2 | 37 | 56 |
| 9 | 512 | 17 | 11 | 28 | 0 | 2 | 76 | 100 |
| 10 | 1024 | 22 | 12 | 34 | 0 | 2 | 102 | 132 |
| 11 | 2048 | 43 | 13 | 56 | 0 | 2 | 185 | 236 |
| 12 | 4096 | 50 | 14 | 64 | 0 | 2 | 219 | 278 |

At modulus 4096 the underlying right chart directions are

```text
(1,2,12,8,16,32,64,128,256,512,1024,2048).
```

It is ordinary binary except for the triangular shear `4 -> 12 = 4+8`.
The routed realization adds the congruent zero-sum pair `(2048,2048)` to
the direction 2 when three equal copies are needed.  Coordinate descent over
every odd multiplier at each 2-adic level found the same 31-coordinate
inverse profile from three unrelated starts; it replaces the former
35-coordinate binary profile and reduces the QUBO from 72 to 64 variables.
Every complete QUBO is a sum of exact nonnegative fixed-bit, equality,
duplicated-AND, and duplicated-majority penalties.  Exactness is therefore
compositional, and the implementation additionally checks every unit witness:
128, 256, 512, 1024, and 2048 witnesses at exponents 8 through 12.

This is a proved finite-width coefficient-two family, not yet an asymptotic
linear-size theorem.  The remaining theorem question is whether the number of
inverse-DAG tiles and required routing clones is `O(r)` uniformly.  The data
above establishes the desired 12-bit leaf range without a solver and isolates
that asymptotic question from coefficient control.

## Uniform support compiler

Let `S(r)` be the number of nonzero monomials in the standard-binary modular
Möbius expansion of inversion modulo `2^r`, including the constant and
singletons.  When this support is downward-connected, keep one coordinate for
each constant/singleton and use two equal Boolean coordinates for every
nonlinear monomial.  The left side then has `2*S(r)-r` coordinates, the right
binary side has `r`, and the complete QUBO has exactly `2*S(r)` variables.
Every nonlinear coordinate pair is exposed with the duplicated-AND tile, so
all coefficients remain in `[-2,2]`.

The automatic sparse-support generator implements this through exponent 26
with a conservative dense-output memory cap.  It enumerates only masks whose
direction-valuation sum is below the exponent, then applies the same exact
majority substitutions used in the finite-width band.  The `S(r)` columns
below are standard-binary references; realized rows use the lifted balanced
chart and improve on the uniform `2*S(r)` fallback:

| r | modulus | S(r) | `2*S(r)` | realized vars | maxQ | nnz | L1 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 13 | 8192 | 53 | 106 | 82 | 2 | 288 | 366 |
| 14 | 16384 | 66 | 132 | 108 | 2 | 387 | 490 |
| 20 | 1048576 | 211 | 422 | 390 | 2 | 1507 | 1892 |
| 26 | 67108864 | 602 | 1204 | 1138 | 2 | 4486 | 5616 |

At exponent 13 all 4096 unit witnesses are enumerated.  At larger widths the
artifact uses the algebraic certificate: exact Möbius coefficients,
downward-parent checks, and independently truth-tabled nonnegative local
tiles.  This establishes a general coefficient-control theorem conditional
only on support size.  It does not establish `S(r)=O(r)`; the observed support
growth is precisely the remaining variable-complexity obstruction.

The balanced family starts with directions
`(2566,2092,8,16,32,64,128,256,512,1024,2048,4096)` at exponent 13 and appends
`8192,16384,...` unchanged at later widths.  The sparse mixed-difference
enumerator proves this lift directly through exponent 26 without a truth
table.  The generated coefficient vectors are stored densely for legacy
compatibility, but their actual interaction lists are sparse: the displayed
nonzero count grows by only about 3--4 terms per variable, not as the square
of the variable count.

## Balanced and redundant chart controls

`scripts/search_power_two_inverse_charts.py` searches the complete odd
multiplier choice at one 2-adic valuation at a time.  Distinct valuations
`1,...,r-1` prove that every tested minimal-width chart bijects the Boolean
cube with the odd residues; no solver or sampled coverage test is involved.
The majority-compressed support is the coordinate-descent objective, and
retained charts are passed through the exact coefficient-two compiler.

At exponent 12, three unrelated starts converged to the same profile: 42 raw
Möbius terms, 31 semantic coordinates after eight exact majority
substitutions, and a 64-variable compiled QUBO.  The simplest representative
is binary with the single shear `4 -> 12`.  At exponent 13, the first full
sweep reduced the compiled leaf from 94 to 82 variables.

The search now also permits fully arbitrary nonzero even directions, including
repeated weights and charts wider than `r-1`.  Such a chart is accepted only
after exact subset-sum enumeration proves that it covers every even residue;
therefore `1 + sum(d_i*a_i)` covers every odd unit, although representations
may be redundant.  This removes the dyadic-valuation restriction from the
finite-width experiment.

A high-volume arbitrary-chart wave at moduli 256 and 512 produced the
following best raw-support results:

| r | chart width | best raw support | majority/DAG coordinates | compiled vars | maxQ |
|---:|---:|---:|---:|---:|---:|
| 8 | 8 | 13 | 13 | 26 | 2 |
| 8 | 9 | 14 | 14 | 28 | 2 |
| 9 | 8 | 17 | 16 | 32 | 2 |
| 9 | 9 | 18 | 18 | 36 | 2 |

For comparison, the standard minimal charts have raw supports 14 and 19 at
`r=8` and `r=9`, respectively.  Thus arbitrary directions genuinely reduce
the raw inverse-Mobius support (14 to 13 at `r=8`, and 19 to 17 at `r=9`).
The reduction has not yet survived the complete encoding objective: the
specialized compiled leaves remain smaller, at 18 variables for modulus 256
and 22 variables for modulus 512.  Adding a second redundant direction also
made both tested widths worse.  The present evidence therefore supports
arbitrary-chart search as a real optimization axis, but not the stronger
claim that redundant width by itself drives support to `O(r)`.

This also distinguishes three quantities that must not be conflated: raw
Mobius support, semantic coordinates after exact majority substitutions, and
the final routed QUBO variable count.  Future searches minimize the latter two
directly in addition to raw support.  The completed JSON certificates are in
`research_results/power_two_arbitrary_expanded_20260806/`.

## Open-route audit beyond the natural chart

The linear/sparse/bounded-coefficient target was not inferred from the
`3r-6` information count.  Several genuinely different exposure mechanisms
were tested directly.

First, valuation-preserving affine charts were optimized for the exact online
residual transducer, rather than for Mobius support.  At horizon eight the
best single chart reduces the binary residual-class maximum from 23 to 18;
branch-specific searches reach 15--16.  Allowing independent affine charts on
the two operands is stronger: the exact maxima improve from `6 -> 4` at
`r=8`, `16 -> 11` at `r=10`, and `43 -> 33` at `r=12`.  The improvement is
real, but the state count still grows.  Exact reduced OBDDs for the best dual
charts likewise have `(nodes,width)` equal to `(42,6)`, `(116,16)`, and
`(305,46)` at `r=8,10,12`.  These experiments are stored in
`recurrence-chart-*.json`, `dual-chart-*.json`, and `obdd-dual-*.json`.

Second, a fresh scale-dependent symbolic chart search avoids the invalid
assumption that one chart must lift unchanged at every exponent.  Its current
best complete rows are:

| r | compiled variables | nnz | semantic coordinates |
|---:|---:|---:|---:|
| 18 | 258 | 976 | 127 |
| 20 | 382 | 1480 | 189 |
| 22 | 560 | 2199 | 279 |
| 24 | 798 | 3151 | 398 |

These improve the fixed lifted chart, but the curve has not bent toward a
linear compiler.  The server campaign remains useful because it searches a
strictly larger family; it is not evidence for linearity merely because each
finite row is sparse and coefficient two.

There is also an exact reason nested Hensel chart lifting cannot repair the
nonlinear support.  Replacing a direction `d_i` modulo `2^r` by either lift
`d_i + l_i*2^r` changes the lifted inverse value by

```text
2^r * parity(sum_i l_i*a_i)  (mod 2^(r+1)).
```

Every degree-two-or-higher Mobius coefficient of parity is even, so after the
factor `2^r` it vanishes modulo `2^(r+1)`.  A Hensel lift can change only the
constant and singleton coefficients.  Any successful affine family must
therefore retune lower residues as the exponent grows; selecting top lift
bits cannot change nonlinear support.

Third, the unit-group coordinates

```text
x = (-1)^s 5^e  (mod 2^(2m))
```

make the fixed-product condition a linear modular addition.  For exact
`m`-bit factorization it would then suffice to expose only the range predicate
`(-1)^s 5^e mod 2^(2m) < 2^m`.  This avoids the full binary-to-log interface,
but the first circuit census is negative: generic AND/XOR synthesis needs
`29,63,122,252` AND gates for `m=4,5,6,7`.  The machine-readable rows are in
`unit-log-range-aig-m2-m7.json`.

Finally, non-online synthesis was applied only to the proved minimal
`r-6`-bit nonlinear state, removing the affine shell entirely.  The AND counts
at `r=9,...,14` are

```text
17, 46, 106, 211, 372, 666.
```

Thus ordinary AIG rewriting does not recover the compact radix code.  The
result is in `residual-state-aig-r7-r14.json`.  A finite enumeration of all
small affine-threshold coordinates whose exact graph is directly quadratic
found no macro depending on four or more inputs
(`quadratic-threshold-macro-census.json`).  This explains why merely enlarging
the one-output library beyond signed AND and three-input majority did not
produce the missing tile; the next useful primitive must be a genuinely joint
multi-output relation.

A first redundant-check experiment confirms that joint exposure is strictly
more powerful than the bare binary state graph.  Keeping the minimal state
bits and adjoining the single check `a2 AND s1` gives an exact seven-variable
quadratic state tile at `r=8`.  At `r=9`, exhaustive search over unsigned
input/state AND checks finds the exact eleven-variable tile

```text
(a2 AND s0, a2 AND s1, a4 AND s2).
```

The complete integer certificates are `state-checksum-r8-c1.json` and
`state-checksum-r9-c3.json`.  They are constructive positives, but not yet the
desired family: their first separators have max coefficients 8 and 30, and
fixed-code integer feasibility proves no coefficient bound at most 6 and 16,
respectively.  Moreover, the checksum counts `1,3` are still consistent with
the unwanted pairwise staircase.  The next search must jointly optimize the
state code and the checks rather than retain the natural binary state word.

That joint control is now exhaustive over its stated affine family at `r=9`.
Every complete three-coordinate
radix modulo eight is, up to output ordering,

```text
(odd, twice-an-odd, 4).
```

All eight such radices were exhausted over all `8^5=32768` affine input
gauges.  None of the `262144` resulting state codebooks has an ideal
quadratic graph; exactly `162336` codebooks survived the row-span prefilter and
were rejected by the continuous ideal-QUBO LP.  The eight result shards are
in `affine-state-r9-exhaustion/`.  Subject to those LP infeasibility results,
the known four-coordinate majority chart at `r=9` is optimal within the
complete affine-radix class: its exposure overhead over the three-bit
information minimum is one.  Formal rational Farkas certificates for all
`162336` LP-infeasible gauges have not been materialized.

The correct finite sequence is therefore not the natural-state check count
`1,3`.  Counting every exposed state/check coordinate beyond the information
minimum, the best compiled charts at `r=8,...,12` currently give

```text
exponent                 8   9  10  11  12
information state width  2   3   4   5   6
exposed coordinates      2   4   6  10  14
exposure overhead        0   1   2   5   8
compiled max |Q|         2   3   4   4  11
```

The first three overheads are linear, but the jumps at widths 11 and 12 are
real and must not be extrapolated away.  Exact equal-weight merge controls did
not close them.  At `r=11`, replacing three normalized-weight-16 coordinates
by their parity is arithmetically exact and reaches the desired eight state
coordinates, but 56 distance-one invalid rows lie in its quadratic feature
span (`joint-state-r11-equal-weight-merge.json`).  At `r=12`, replacing three
normalized-weight-48 coordinates by the two count digits parity and majority
is also exact.  The complete eight-element complement/sign gauge family is
infeasible already on the one-output-flip constraints
(`joint-state-r12-count-merge-gauges.json`).

The live search now uses a freedom absent from all of those deterministic
graphs.  A radix leaf needs only one zero-energy representative per semantic
fiber.  Starting with the complete normalized basis `(1,2,4,8,16)` and adding
three redundant weights gives exactly eight arithmetic-equivalent state words
per width-11 input.  A SAT selector plus exact LP/Farkas oracle is searching
these *set-valued* state relations.  This is a genuine existential radix
construction, not another fixed Boolean state chart, and it directly targets
the overhead-three width-11 compiler.

An attempted affine-plane acceleration has been withdrawn as unsound.  Four
selected rows with XOR zero do form an affine two-plane, and a counting
argument can produce an all-invalid XOR translate.  However, arbitrary XOR
translation does *not* preserve sums of real Boolean monomials of degree at
most two.  The invalid inference confused algebraic degree over `GF(2)` with
multilinear degree over the reals, which is the feature space of a QUBO.

The exact `r=9` majority control makes the failure explicit.  Its selected
zero section contains 216 XOR-zero planes while its integer QUBO has zero
energy on every selected row and energy at least one on every invalid row.
For the first plane, an all-invalid translate differs in 12 quadratic-feature
sum coordinates.  Therefore neither the translate count nor Sidon-UNSAT is a
QUBO infeasibility certificate.  `compile_affine_cube_nogoods` now fails
loudly rather than adding these invalid clauses.  Only clauses returned by
the exact LP/Farkas oracle remain QUBO-valid.

The graph of an APN map is a Sidon set, so APN maps remain an optional
structured code family.  This was tested exhaustively for all eleven
Frobenius-inequivalent APN power maps on
`GF(2^7)`.  For each power map, an integer model could use all `255` nonzero
output parities, arbitrary weights modulo 32, and the complete input affine
shell.  Gurobi proved every class infeasible even without a support bound.
The exact census is `apn-state-radix-r11-unrestricted.json`.  Hence a
successful APN-monomial projection was not found.  This is a negative result
only for that optional family and does not constrain the broader existential
QUBO search.

Within the optional Sidon family, each input difference gives a cheap Hall
condition.  Its 64 unordered input pairs need 64 distinct output differences,
so the pair-to-derivative bipartite graph must have a perfect matching.  Five
of the first eight redundant triples fail this Sidon-family test, with minimum
matching sizes `16,62,38,32,62`; only `(1,2,4)`,
`(3,6,12)`, and `(5,10,20)` survive all 127 differences.  The exact sample is
`ambiguous-radix-hall-r11.json`.

The complete unordered-triple census is
`ambiguous-radix-hall-all-triples-r11.json`: of `5984` triples in
`Z_32`, difference 64 leaves `3364`, difference 127 leaves `3136`, and all
other 125 differences remove none of those survivors.  This is necessary
only for Sidon, not for a general QUBO.  The concentration at the two
top-scale differences remains a concrete 2-adic pattern, but it must not
filter the unrestricted joint-QUBO search.

The three survivors in the original eight-triple sample must not be confused
with the `3136` survivors of that complete census.  In particular, UNSAT for
the three sampled bases would be basis-specific and would not prove
infeasibility of all expanded affine radices.  Nor are the three whole-basis
scalar multiples: only their redundant triples are `(1,3,5)` times
`(1,2,4)`; the normalized complete prefix remains fixed.

The optional global Sidon layer has two representations.
`search_power_two_plane_free_radix.py`
works directly on the `85344` input affine planes; changing one of the 128
selected representatives updates exactly `2667` planes.  Its first short
min-conflicts probes plateau around 200 remaining collisions, showing that
passing all 127 separate Hall tests is far from global sufficiency.
`search_power_two_sidon_radix_smt.py` instead uses 128 eight-bit finite-domain
words and 127 all-different derivative constraints.  Either method calls the
full continuous ideal-QUBO LP before reporting a QUBO: a plane-free section
is a candidate from a stronger family, not a necessary-condition witness.
The completed ranking of Hall survivors describes that family only.

That complete `3136`-radix bounded ranking has now finished.  It found no
zero-collision section, but it exposed a strong empirical parity predictor.
Among the `690` triples with all three extra weights odd, the best and median
collision counts were `172` and `191`; among the other `2446`, they were `187`
and `205`.  Every one of the `102` scores at most `185` used three odd extras.
This is a result of the stated stochastic ranking budget inside the Sidon
family, not a proof that odd weights help unrestricted QUBOs and not an
infeasibility certificate.  The fact that odd weights are units modulo 32
makes the signal arithmetically plausible but does not prove its cause.

The parity signal motivates the next exact target without changing asymptotic
claims: add a fourth odd redundant coordinate.  This gives nine exposed state
coordinates, sixteen representatives per input, and overhead four rather than
the current deterministic overhead five.  Short pilots collapse the residual
affine-plane count from the overhead-three score near `172` to the low teens,
but zero is only the Sidon-family success criterion.  Exact
large-neighborhood models freeze the unaffected inputs and solve all 127
all-different derivatives on the collision support; their UNSAT results are
neighborhood certificates only, while any SAT section must still pass the
continuous ideal-QUBO LP.

The complete overhead-four experiment has now scanned all `3876` unordered
all-odd quadruples.  No bounded local-search run reached zero; the best score
was nine, attained by `(7,7,13,25)` and `(7,11,21,29)`.  The low tail contains
two score-nine, five score-ten, and twenty-one score-eleven radices.  These are
constructive upper bounds on the minimum collision count, not global lower
bounds.  Exact repair of the two score-nine witnesses proves UNSAT when only
their 31/29 collision-support inputs are free, and also when 16 additional
inputs are freed.  Those are neighborhood certificates for the stricter
Sidon problem, not QUBO infeasibility certificates.  The complete bounded
scan is archived in `sidon-odd-quadruples/`.

For every binary-prefix affine radix with overhead zero or one, SMT proves
Sidon-UNSAT at `r=9` and `r=10`; hence the Sidon threshold is at least two in
that restricted family.  These results do not imply QUBO-UNSAT.  Indeed, the
verified `r=9` majority QUBO has 216 XOR-plane collisions.  Thus the
small-width Sidon sequence cannot decide general exposure overhead.  All 31
exact Sidon controls remain archived in `sidon-small-width-ladder/` with this
corrected scope.

The live constructive target is consequently narrower: discover a reusable
multi-output radix tile, or a sparse factorization of the global linear maps
in a divide-and-conquer/bilinear multiplication scheme.  Linear bilinear
*rank* alone is insufficient because it does not charge the encoding and
interpolation maps; their wire/XOR complexity is exactly what a sparse QUBO
must pay.  This directory therefore keeps those routes open without treating
any of the finite information or rank counts as the requested compiler.

## Direct joint nonlinear-state decision model

The Sidon ladder is a strictly stronger code-design problem, not a necessary
QUBO condition.  Its negative results therefore do not bound unrestricted
QUBO exposure.  Fixing the radix basis and affine shell is a second,
independent restriction: the known majority charts use different output
weights and, at some widths, a different affine shell.

`search_power_two_ambiguous_state_joint_milp.py` now tests the actual
set-valued radix relation directly.  It chooses one output word in every
arithmetic fiber and every spin-linear/spin-quadratic coefficient in a single
losslessly normalized Gurobi MILP.  It imposes neither a collision-score
objective nor a Sidon surrogate.  Optional full-modulus affine-shell
coefficients make the input gauge explicit.

Two exact positive controls establish that the model reaches the known
nonlinear family rather than another restricted proxy:

```text
r=8  shell=(170,204,56,240), state basis=(3,2):
     SAT, normalized margin 2/3, exact integer verification
r=9  shell=(170,204,56,240,480), state basis=(4,6,7,4):
     SAT, positive normalized margin, exact integer verification
```

The certificates are `joint-milp-r8-majority-control.json` and
`joint-milp-r9-majority-control.json`.  The latter is also the exact
counterexample that invalidated the affine-plane clause compiler.  The
Sidon-only CP-SAT/Z3 jobs were stopped once this was confirmed, and the two
four-hour, four-thread width-11 joint models were started directly.  These
models now provide the first relevant feasibility experiment on the two
score-nine bases.

The verified `r=11` construction also suggests a smaller structured basis
frontier.  Normalize its six majority weights and four residual-state weights
by 64 modulo 32, merge the three equal weight-16 coordinates arithmetically,
and retain

```text
(8,16,24,28,1,4,15,21).
```

Adding one redundant weight gives an overhead-four chart that directly
extends the successful aggregate-state tile.  Preliminary 20,000-move
plane-free pilots for the uniform-fiber additions `2,6,10,14` reached
collision scores `24,23,22,25`.  These are not certificates and do not beat
the score-nine standard-shell bases inside the now-deprioritized Sidon metric.
The first direct structured joint-MILP lane instead uses addition `16`.  This
retains two weight-16 coordinates where the verified chart used three and the
failed deterministic parity merge used one.  It directly tests whether the
three equal-weight majority outputs can be compressed from three coordinates
to two by an existential multi-output tile.  This two-thread, four-hour lane
ran alongside the two standard-shell joint models.

All three direct width-11 models reached their 14,400-second limits without a
positive-margin incumbent.  The two score-nine standard-shell bases explored
328 and 214 branch-and-bound nodes; the majority-derived weight-16 shell
explored 206.  None produced selected rows, coefficients, or an exact
certificate.  These are timeouts, not QUBO-UNSAT results: width-11
overhead-four feasibility remains unresolved.  The raw JSON and logs are in
`width11_joint_milp_20260807/`.
