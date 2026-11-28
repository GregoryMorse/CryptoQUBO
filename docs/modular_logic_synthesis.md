# QUBO-aware logic synthesis for modular CRT atoms

## Construction classes

For a fixed prime modulus and a nonzero unit target,

\[
  xy \equiv k \pmod p
\]

is the graph of the partial function \(y=kx^{-1}\). Variable-output modular
squaring is similarly the function \(y=x^2\bmod p\). This gives three
immediate constructive QUBO baselines and one circuit objective that is
actually aligned with auxiliary count.

1. **Disjoint relation DNF.** List every valid \((x,y)\) row. The terms are
   disjoint and the penalty is \(1-\sum T_i\). Every full negative monomial
   needs one auxiliary. The resulting counts are \(p-1\) for a nonzero prime
   inverse and \(p\) for squaring.
2. **Two-level minimized logic.** Treat the output bits as incompletely
   specified Boolean functions, use invalid input encodings as don't-cares,
   share product cubes across outputs, and choose every output polarity.
3. **Factored XAG logic.** Synthesize affine XOR--AND cones and compile them
   with affine wires eliminated. Terminal ANDs may alias semantic outputs,
   and identical quotient truth columns are shared.
4. **Exact-cost generalized-gate DAG.** Search an arbitrary-depth reusable
   circuit over free NOTs and multi-input AND/OR/XOR/XNOR gates. Score every
   topology by its exact compiled auxiliary count, including internal wires.

The fourth construction is the intended model. The first three remain useful
guaranteed upper bounds and comparisons. Its implementation and exact cost
formula are described in
[`generalized_gate_synthesis.md`](generalized_gate_synthesis.md).

The first baseline is usually better than raw Espresso for modular maps.
Permutation-graph minterms cannot merge directly: changing only the input or
only the output cannot move between two rows of an injective graph. Useful
compression therefore requires multi-level factoring, not merely Karnaugh
minimization.

The disjoint-DNF construction is executable rather than only an estimate.
For a full match row with literals \(z_1,\ldots,z_d\), it uses

\[
 -\prod_i z_i=\min_a a\left(d-1-\sum_i z_i\right).
\]

Consequently a 12-bit prime inverse has about 4,092 auxiliaries, coefficients
bounded by 23, and approximately \(4,092\times24\) sparse couplings. It should
be generated on demand, not stored in the compact direct-exposure catalog.

## Checked small results

The following canonical-binary counts include a separately composable domain
penalty. The XAGs minimize AND count and then total selected affine literals;
they do not yet minimize physical QUBO variables directly.

| modulus | relation | disjoint DNF | two-level | compiled XAG | generalized DAG |
|---:|---|---:|---:|---:|---:|
| 7 | inverse | 6 | 2 | 2 | 2 |
| 7 | square | 7 | 15 | 8 | 6 |
| 11 | inverse | 10 | 11 | 14 | 7 |
| 11 | square | 11 | 22 | 12 | 7 |
| 13 | inverse | 12 | 23 | 20 | unknown |
| 13 | square | 13 | 26 | 21 | unknown |

The mod-7 inverse is affine on its valid domain. Generalized-gate synthesis
also gives single-digit results for mod-7 squaring and both mod-11 maps.
“Unknown” means the bounded beam search found no topology in 60 seconds; it
is not an infeasibility result. Minimum AND count is already the wrong proxy:
affine fan-in, internal wires, and local gate quadratization widths must all be
priced directly.

Raw two-level logic scales poorly:

| approximate width | representative modulus | inverse DNF | inverse two-level |
|---:|---:|---:|---:|
| 7 | 127 | 126 | 366 |
| 8 | 251 | 250 | 777 |
| 9 | 509 | 508 | 1,780 |
| 10 | 1,021 | 1,020 | 3,894 |
| 11 | 2,039 | 2,038 | 7,785 |
| 12 | 4,093 | 4,092 | 15,860 |

These are fast guaranteed upper bounds, not competitive CRT atoms.

## Why arbitrary radices are more interesting

For a radix basis \(B=(b_0,\ldots,b_{r-1})\), many bit strings can represent
the same residue. A fixed modular relation therefore supplies a *set* of legal
right-hand codewords for each left-hand codeword. Selecting one lexicographic
representative destroys most structure: on the current mod-67 and mod-73
radices, the two-level counts rise to 1,561 and 3,108 auxiliaries even though
the catalog has zero-auxiliary direct exposures.

The correct problem is consequently Boolean-relation minimization:

\[
  \text{choose }h(u)\in A(u)
  \quad\text{and a circuit for }h
  \quad\text{to minimize compiled QUBO cost}.
\]

Here \(A(u)\) is the set of permitted radix witnesses. This codebook choice
must be optimized jointly with the circuit. It is valid when the radix
coordinates are existential witnesses in the surrounding CRT construction;
when they are semantic variables, the full relation must instead be
preserved.

## Required optimizer

The scalable search should use the lexicographic objective

1. distinct nonsemantic truth columns;
2. maximum absolute compiled coefficient;
3. nonzero quadratic terms.

A practical implementation has four layers.

1. Generate a pool of multi-input AND/OR/XOR/XNOR, exact-count, threshold,
   comparator, and arithmetic atoms on small cuts.
2. Let SAT/MaxSAT choose legal radix output codewords and circuit cuts
   together. Gate choices imply the set of required physical truth columns,
   so weighted MaxSAT minimizes the union rather than an additive gate count.
3. Compile every retained circuit exactly, including quotient-column sharing
   and GF(2) output-basis optimization, then rescore it by the real QUBO
   metrics.
4. Compare the circuit upper bound with direct exposure at the same auxiliary
   width. A direct UNSAT certificate is still required for global optimality.

Exact whole-circuit synthesis becomes expensive at four input bits in the
current implementation, so widths 7--12 require heuristic multi-level
rewriting with exact synthesis restricted to small cones. The modular
structure supplies additional high-value candidates: quotient/remainder
circuits, modular negation and inversion identities, radix carry states, and
shared arithmetic predicates.

## Reproduction

Canonical binary maps:

```text
python scripts/benchmark_modular_logic_synthesis.py \
  127 251 509 1021 2039 4093 \
  --relation both \
  --output research_results/modular_logic/two_level_scaling_7_to_12bit.json
```

Generate the sparse guaranteed DNF QUBO:

```text
python scripts/generate_modular_dnf_qubo.py 4093 \
  --relation fixed_product \
  --target 1 \
  --output research_results/modular_logic/mod4093-k1-dnf.json
```

One existential radix codebook:

```text
python scripts/benchmark_radix_logic_synthesis.py 67 \
  --left-basis 1,1,1,3,3,8,11,17,22 \
  --right-basis 1,1,1,3,3,8,11,17,22 \
  --relation fixed_product \
  --target 1
```
