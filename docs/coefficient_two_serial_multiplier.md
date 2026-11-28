# Sparse integer max-Q-two serial multiplication

Date: 2026-08-08

## Result

For exact-width odd factors with `m` and `n` bits, respectively,
`coefficient_two_serial_factoring_bqm` constructs a complete fixed-target
factoring QUBO with

```text
5*m*n - 2*m + n - 4
```

Boolean variables.  Every linear and quadratic coefficient is an integer in
`[-2,2]`.  The construction is solver-free and factor-blind: it uses the same
local tiles at every width and fixes only the public binary bits of `N`.

This is a practical quadratic-size result, not the still-open linear-size
Möbius leaf.  Its importance is that it simultaneously controls coefficient
alphabet, sparsity, and minor-embedding shape.  It also provides a reusable
coefficient-two carry network for a future Möbius range adapter.

## Local certificates

The ordinary five-wire full-adder relation has no ideal integer QUBO inside
the coefficient box `[-2,2]`.  Duplicating only its carry closes it:

```text
a + b + c = s + 2*t,   u = t.
```

The stronger multiplication compressor is

```text
p + q + a*b = s + 2*c,
z = w = a*b,
u = c.
```

It has six semantic wires `(p,q,a,b,s,c)` and three local witnesses
`(z,w,u)`.  The exact 512-row certificate has max-Q two.  A fixed complement
gauge `(0,0,1,1,0,0,0,1,0)` gives local linear biases

```text
(p,q,a,b,s,c,z,w,u) = (2,2,0,0,0,0,0,0,2).
```

This gauge is the composability mechanism:

- factor inputs `a,b` may fan out to every multiplication row without field
  accumulation;
- a produced sum or carry contributes zero field and its unique consumer
  contributes two;
- the duplicated product/carry witnesses remain local;
- no quadratic variable pair is reused by two tiles.

The initial partial-product row uses the duplicated-AND certificate in gauge
`(1,1,0,1)`.  Its exposed product has field `-1`; its next consumer adds two,
so the accumulated field is one.  Final product pins add only `+1` or `-1`
to producer fields which are zero.

## Global proof

Process multiplier rows from least to most significant.  Row zero exposes
each `a_i*b_0`.  Every later cell replaces

```text
(old accumulator bit) + (incoming carry) + a_i*b_j
```

by a new sum bit and outgoing carry.  Hence a zero of every tile is exactly a
valid serial multiplication trace.  Pinning the final accumulator to `N`
makes the common zero set exactly the exact-width odd factor pairs of `N`.

Every local certificate is nonnegative and ideal, so their sum is
nonnegative and has no spurious zero.  The gauge accounting above proves that
the sum remains inside the integer coefficient alphabet `[-2,2]`; this is not
a post-hoc real rescaling.

The variable count consists of `m+n-4` free factor bits, `2m` variables in
the duplicated-AND first row, and `5m(n-1)` fresh cell variables in later
rows, giving `5mn-2m+n-4`.

After the same endpoint substitutions, the exact nonzero counts are

```text
quadratic couplers = 22*m*n - 22*m - 12*n + 4
linear terms       =  3*m*n -  2*m
total nnz          = 25*m*n - 24*m - 12*n + 4
```

The largest logical degree is `3*max(m,n)-2` in the balanced orientation.
It occurs on the shared factor-input wires; this is the source of the long
minor-embedding chain tail, not the local carry cells.

## Coefficient-safe factor ports

`coefficient_two_ported_serial_factoring_bqm` replaces every repeated use of
an unfixed factor bit by a local port. Consecutive ports are joined with
`(x-y)^2 = x+y-2xy`. Because factor inputs have zero tile field in the fixed
gauge, every path port accumulates linear field at most two and every equality
coupling is `-2`; the complete QUBO therefore remains in `[-2,2]`.

The exact added variable and coupler count is

```text
(m-2)*(n-1) + (n-2)*(m-1).
```

Consequently the complete ported counts simplify to

```text
variables =  7*m*n -  5*m -  2*n
couplers  = 24*m*n - 25*m - 15*n + 8
```

At 12-by-12 width this adds 220 variables (704 to 924) and 220 couplers
(2,764 to 2,984), while reducing maximum logical degree from 34 to 12.
The exact zero set is unchanged: zero equality energy collapses every port
path to its original factor bit, and every original witness extends by
copying the bit along its path.

The global maximum logical degree is at most 12 at every width. Factor ports
have degree at most five; a produced/consumed arithmetic wire receives at
most the fixed local degree contributions of two adjacent cells. An
executable audit over all 289 width pairs from 2 through 18 confirms the
bound.

## Measured annealer preflight

The ported compiler has valid generic embeddings on the ideal defect-free
Zephyr-12 graph at every product width from 16 through 31. The selected
maximum chain is at most seven throughout the valid 16--31-bit frontier; a
targeted warm-start portfolio reduced the former 28-bit chain-eight outlier
to maximum chain six and 2,295 physical qubits. Searches at 32--36 bits returned overlapping
placements and are unresolved, not impossible.

At the 24-bit record boundary, four independent embeddings closed with
maximum chains `8, 5, 5, 6`. The best uses 924 logical and 1,638 physical
qubits with mean/p95/maximum `1.77/4/5`. The shared-factor predecessor used
704 logical but 1,910 physical qubits and chains `2.71/6.85/24`; porting both
shortened the chain tail and reduced physical use. Every selected valid row
has required nominal hardware downscale one at chain strengths 1, uniform
torque compensation, and 2.

## Higher-arity compressor audit

The solver-free product-balance atom has been sharpened to

```text
2*L**2 + (2*a + 2*b - 1)*L + a*b.
```

For integer `L` this is nonnegative and vanishes exactly at `L + a*b = 0`.
It gives a zero-auxiliary `1 product + 6 bits -> 3 bits` tile with 11
variables, 64 nonzero coefficients, and max coefficient 36. The analogous
`7 products -> 3 bits` tile witnesses six products and has 23 variables, 82
nonzeros, and max coefficient 36.

Joint exact synthesis reveals a much better bounded-coefficient Pareto
point. Exposing `a*b`, its complement, and copies of the two high count bits
gives an ideal `1 product + 6 bits -> 3 bits` lift with 15 variables, four
auxiliaries, 79 nonzeros, and max coefficient four. Replacing the six input
bits with six witnessed products yields an exact `7 products -> 3 bits`
tile with 27 variables, ten auxiliaries, 97 nonzeros, and max coefficient
six. Seven serial product-adder cells use 35 new arithmetic variables; the
wide tile uses 13, a 63 percent reduction before global routing. Its local
coefficient alphabet remains inside the practical magnitude-seven target.

The complete seven-term mix is constructive:

| fresh products | existing carry/data bits | local aux | fresh outputs+aux | per product | max-Q | nnz |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 6 | 4 | 7 | 7.000 | 4 | 79 |
| 2 | 5 | 5 | 8 | 4.000 | 6 | 82 |
| 3 | 4 | 6 | 9 | 3.000 | 6 | 85 |
| 4 | 3 | 7 | 10 | 2.500 | 6 | 88 |
| 5 | 2 | 8 | 11 | 2.200 | 6 | 91 |
| 6 | 1 | 9 | 12 | 2.000 | 6 | 94 |
| 7 | 0 | 10 | 13 | 1.857 | 6 | 97 |

Thus product-heavy use is decisively better when the scarce resource is
fresh arithmetic state per previously unwitnessed partial product. Carry-only
heap reduction remains better served by the coefficient-two full-adder tile.

The same bound survives the signed case needed by subtractive Karatsuba.
Directly synthesizing, rather than merely complement-gauging, one term gives
`a*b + (1-x0) + x1 + ... + x5 = S` at max coefficient four and 80
nonzeros. With product witnesses this represents
`-a0*b0 + sum(i=1..6, ai*bi) = S-1` using 27 variables, ten auxiliaries,
98 nonzeros, and local max coefficient six. The bias of one is a known
column constant. This is a concrete signed carry-save interface; a complete
Karatsuba compiler still has to tile arbitrary positive/negative column
populations and control fields at tile boundaries.

This does not establish a global max-six multiplier: producer/consumer
linear fields can accumulate when tiles are composed, and the complete
compiler must audit or port those interfaces. Nor does any fixed-size
compressor change the schoolbook partial-product count `Theta(m*n)`. It is
a strong constant-factor route rather than a subquadratic recurrence.

The logical equality path is part of the problem Hamiltonian rather than a
minor-embedding chain, so its domain-wall excitation rate remains an actual
QPU measurement question. These are embedding preflights only; no QPU
samples were submitted. Actual record claims require a working-graph
embedding, calibrated chain-strength/schedule experiments, and successful
factor-recovery statistics on analog hardware.

Artifacts:

- implementation: `sat_qubo/block_multiplication_qubo.py`;
- local certificates: `sat_qubo/multiplication_qubo.py`;
- embedding runner: `scripts/analyze_dwave_coefficient_two_serial.py`;
- measured reports and table: `research_results/dwave_single_leaf/`.

The runner accepts `--qpu` and optional `--solver` to replace the ideal graph
with the selected Solver-API working graph. This retrieves topology and
performs embedding only; it does not submit annealing samples.
