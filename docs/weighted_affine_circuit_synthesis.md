# Seeded weighted circuit synthesis for modular QUBO leaves

## Scope

The proposed compiler searches a constructive subclass of ideal QUBOs:
acyclic Boolean networks whose gates have independently nonnegative QUBO
gadgets.  This is a powerful practical restriction, but it is not currently a
theorem that every minimum ideal QUBO admits such a decomposition.  A general
QUBO may use nonfunctional witnesses or cancellation between coupled terms.

The working hypothesis is therefore falsifiable:

> The best compact modular-inverse leaves needed by the CRT compiler have a
> competitive circuit-local decomposition when mixed radices, affine offsets,
> complemented edges, shared subexpressions, and multi-output gadgets are all
> available.

## Technology cells, not abstract gate counts

Ordinary gate count is the wrong objective.  A technology cell is keyed by

```
(relation up to NPN equivalence,
 coefficient cap,
 exposed output ports,
 auxiliary variables,
 nonzero terms,
 maximum degree,
 port-field contribution)
```

and stores the actual verified QUBO certificate.  The mapper compares cells
lexicographically by total variables, coefficient cap, nonzero terms, and L1
norm, with hardware degree/embedding estimates available as later criteria.

The current logarithmic AND/OR/XOR formulas and universal symmetric
thermometer construction are *upper bounds*.  They are not a complete Pareto
library.  Exhaustive claims are consequently attached to a precise finite
relation family, physical-variable count and coefficient cap, rather than to
the informal phrase "all small gates."

### Exact zero-hidden-auxiliary census

For a deterministic cell with inputs `x` and exposed outputs `y=F(x)`, the
complete zero-hidden-auxiliary model is only

```
Q(x,F(x)) = 0
Q(x,y) >= 1  for every y != F(x).
```

The unknowns are the integer quadratic coefficients.  This is a tiny ILP for
each cut relation, not circuit-scale MaxSAT.  The implementation in
`compiler/zero_auxiliary_gate_qubo.py` lexicographically minimizes max-|Q|,
nnz and L1 for single-output gates.  The multi-output implementation in
`compiler/zero_auxiliary_relation_qubo.py` treats every quotient, carry,
duplicate or state bit as an exposed reusable port.

The complete symmetric single-output census through six inputs contains only
20 SAT functions among 252.  From four inputs onward only constant symmetric
outputs are directly zero-auxiliary.  Two-input XOR is globally UNSAT without
an exposed quotient/carry, at every coefficient scale.  It is not missing from
the catalog: it is mathematically absent.

Multi-output cells are much richer.  The exact catalog recovers:

- direct AND at max-Q3 and duplicated-output AND at max-Q2;
- direct majority at max-Q3 and duplicated majority at max-Q2;
- the direct full adder `(sum,carry)` at max-Q4;
- the exposed duplicate-carry full adder `(sum,carry,carry)` at max-Q2.

Two new complete vector-relation censuses sharpen this statement:

- all 65,536 maps `{0,1}^3 -> {0,1}^2` were classified at max-Q2 using
  6,616 coefficient-safe input/output-permutation classes; 185 classes are
  SAT, 6,431 are UNSAT, and none is unknown;
- fixing one exposed output to 3-input parity (or its complement) and allowing
  two arbitrary companion outputs gives 13,232 exact safe-orbit jobs.  Only
  five are max-Q2 feasible.  Every feasible companion is majority-class.

The best newly exposed parity cells use two different majority-class
companions and have 16 nonzero coefficients with L1=28, improving the old
duplicated-carry cell's 20 nonzeros and L1=36 at the same max-Q2.  Thus parity
is not a direct zero-auxiliary gate, but it *is* a zero-hidden-auxiliary
multi-output technology cell when exactly the right reusable state is exposed.

This is the correct meaning of a zero-auxiliary circuit technology: no hidden
witness is minimized away, but a cell may expose several named outputs and
later cuts may reuse all of them.

The existing exhaustive duplicated-output max-Q2 census is stronger still:
all 65,536 four-input Boolean functions were tested with two output copies.
Only 80 functions in four NPN classes are feasible, and none introduces a
genuinely four-input class.  Consequently the mapper should synthesize
multi-output cuts rather than assume a large alphabet of wide direct gates.

## Seeded improvement loop

No production search starts without an incumbent unless it is explicitly a
discovery run.

1. Construct any verified upper-bound circuit (catalog leaf, arithmetic
   circuit, known majority chart, or universal symmetric fallback).
2. Compile and audit it, obtaining an exact cost vector.
3. Impose a hard strict-improvement bound below that vector.
4. Run exact synthesis only on bounded cuts/windows of the circuit.
5. Accept a replacement only after functional and QUBO verification.
6. Repeat until no window improves.  An exact UNSAT result proves local or
   family optimality at the declared window/topology bound.

`compiler.seeded_generalized_gate_synthesis` implements the first exact
incumbent-bounded loop for the existing AND/XOR chain basis.  It is a bridge,
not the finished technology mapper: it uses the seed as a hard bound but the
underlying CDCL solver does not yet consume a phase warm start.

## State-of-the-art synthesis architecture

The appropriate architecture is cut-based rewriting and resubstitution, with
exact synthesis inside small windows and structural hashing/NPN
canonicalization.  This follows the architecture exposed by the EPFL logic
synthesis libraries (mockturtle for networks, percy for exact synthesis, and
exactmine for enumeration), but replaces area/delay gate costs with verified
QUBO technology-cell costs.

For each cut:

- compute its multi-output truth relation;
- enumerate/synthesize lower-cost implementations from the QUBO cell library;
- account for reuse and output aliases globally, rather than summing isolated
  output costs;
- retain a Pareto front over variables, max-|Q|, nnz, L1, fanout and degree;
- splice only an exhaustively equivalent replacement.

E-graph-style equivalence saturation is useful as a proposal generator, but
the extracted circuit still needs exact Boolean equivalence and QUBO audits.

## Joint radix and affine search

A monolithic search over every radix and every circuit is possible only at
small widths.  The scalable version alternates two much cheaper problems:

1. **Network fixed:** fit mixed-radix weights and affine offsets with a modular
   ILP.  This can change the semantic coordinate system without changing the
   circuit topology.
2. **Coordinates fixed:** rewrite or resynthesize circuit windows under the
   exact weighted technology objective.

After every accepted circuit rewrite, refit the affine/radix weights.  After
every improved coordinate fit, rerun cut enumeration because the care set and
useful shared functions may have changed.  This is a circuit/radix analogue of
logic Benders decomposition.

For modulus `2^k`, fixed-coordinate refitting is now solver-free.  The module
solver eliminates odd unit pivots over `Z/2^k Z`; when a residual system is
entirely even it checks the right-hand side and divides the system by two.
This exact specialized Howell/Smith reduction turns each candidate cut into a
millisecond-scale membership test and returns concrete radix weights.  General
composite moduli retain the slower full Smith-normal-form backend.

`scripts/search_affine_modinv_symmetric_basis.py` is the current small-width
joint control.  It already chooses affine offsets, mixed weights, and symmetric
state columns together.  Its max-|Q|=2 mode uses only exact catalogued cells.
It recovers verified controls at moduli 5 and 7.  Its modulus-23 timeout is
`UNKNOWN`, not infeasibility.

## Existential leaves versus functional circuits

This distinction is essential at modulus 23.  A general modular leaf may use
redundant radix words and require only one zero-energy representative for each
semantic inverse fiber.  A conventional circuit maps every raw input word to
one output.  Forcing every word into the unit group is therefore stricter than
the catalog semantics and can exclude valid leaves.

There are two production modes:

- **Functional affine mode:** fastest, directly applicable when every raw word
  is meaningful (notably the odd-word power-of-two charts).
- **Existential transducer mode:** includes a domain/care predicate and permits
  redundant raw representatives.  This mode is required for a complete search
  over prime leaves such as modulus 23.

The domain predicate itself is technology-mapped and charged.  It must never
be treated as a free choice of representatives.

## Coefficient composition audit

Local max-|Q|=2 cells do not imply a global max-|Q|=2 QUBO when penalties share
variables.  The compiler must either allocate nonoverlapping ports, duplicate
high-fanout wires with equality trees, or jointly refit penalty scales while
checking the assembled fields and couplers.  Every reported coefficient cap is
an assembled-QUBO property, not merely a cell-library label.

## Immediate experiments

1. Extend the now-complete five-variable vector-cell and six-variable
   parity-companion censuses to selected six-variable relation families;
   exhaustive enumeration of all six-variable vector functions remains far
   too large without a family restriction.
2. At modulus 23, seed an existential transducer with the known 13-variable
   max-|Q|=2 leaf and search only strict improvements (12, then 11 variables).
3. At modulus 1024, seed with the verified 24-variable six-majority affine
   circuit and search costs 23 and 22 by exact cut replacement plus affine
   refitting.  This setting has no prime-leaf representative ambiguity and is
   the cleaner test of the direct functional compiler.  Three complete
   one-cell neighborhoods have now closed UNSAT at 23 variables; the next
   round must use multi-cell resubstitution or change the raw affine chart.
4. Compare every result against the unrestricted ideal-QUBO catalog.  A
   persistent circuit/QUBO gap is evidence against the working hypothesis; it
   is not permission to relabel a restricted optimum as globally optimal.

## Relation to quadratization literature

Published pseudo-Boolean quadratization results primarily study
`f(x)=min_y Q(x,y)` and auxiliary counts for objectives, rather than exact
zero-set graph cells with an entrywise coefficient cap.  They provide useful
upper and lower bounds but do not supply the coefficient-aware technology map
needed here.  In particular, the classical quadratization literature already
notes that a product of more than two inputs cannot be equated to one new
output by a quadratic penalty alone.  Positive-monomial reductions introduce
state variables; whether those variables are hidden or reusable exposed ports
is exactly the circuit distinction used by this compiler.
