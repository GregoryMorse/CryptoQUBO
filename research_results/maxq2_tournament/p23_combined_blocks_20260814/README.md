# Modulus-23 combined-block probe

These six seven-coordinate radices are the coordinate-sorted concatenations
of the production max-`|Q| <= 2` radices at the additive splits `9+14=23`
and `10+13=23`, allowing either operand radix from each source entry.

All six bases cover every residue modulo 23. The exact experiment scans all
21 unordered basis pairs for an auxiliary-free max-`|Q| <= 2` ideal QUBO,
using the existing LP-first and bounded-integer fallback implementation.

This is a test of radix-block transfer, not a logical composition theorem:
the source QUBO coefficients are not reused because multiplication modulo 23
is a different relation from multiplication modulo 9, 10, 13, or 14.

## First bounded results

The full existential-selector scan processed all 21 pairs with a 1-second LP
and 5-second integer cap per pair. All 21 timed out; there was no SAT or UNSAT
decision. These outcomes are unknown, not negative certificates.

A second fixed-chart probe tested twelve deterministic charts per pair: minimum
and maximum Hamming weight, both lexicographic extremes, and eight signed
linear coordinate orders. All 252 charts were continuously LP-infeasible in
86.56 seconds. This rejects those chart rules only; it does not reject any
radix pair globally.

The interface finding remains positive: all six block-concatenated radices
cover every residue modulo 23 without another digit. The next controlled test
should preserve the two source blocks and rank target representatives by the
sum of their source-certificate energies, rather than discarding the block
structure through coordinate sorting.

The generalized candidate grammar is not restricted to `x+y=23`. For any
two earlier source moduli `x,y`, it retains direct concatenation or one added
digit `d` only when `x+y+d>=23`, followed by an exact target-residue coverage
test. The inequality is a compact generation rule; wrapped source radices make
the explicit coverage test indispensable.
