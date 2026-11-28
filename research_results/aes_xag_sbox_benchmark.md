# AES XAG S-box QUBO benchmark

All rows use 8 input and 8 output semantic bits. `Variables` includes those
16 bits; `Auxiliaries` does not. `Couplers` counts nonzero off-diagonal QUBO
terms. Every imported circuit was evaluated on all 256 inputs, and every
compiled satisfying witness was checked to have zero energy.

| Construction | ANDs | Variables | Auxiliaries | Couplers | All terms | Max \|coefficient\| |
|---|---:|---:|---:|---:|---:|---:|
| Current production Frobenius-4 tower | composite atoms | 110 | 94 | 580 | 689 | 38 |
| Existing monolithic tower compiler | 27 plus GF(16)-inverse atom | 101 | 85 | 1,149 | 1,246 | 1,210,904 |
| Published 29-AND XAG, literal output equations | 29 | 223 | 207 | 3,901 | 4,124 | 519,192 |
| Published 29-AND XAG, exact output basis | 29 | 217 | 201 | 3,623 | 3,838 | 519,192 |
| NIST 32-AND XAG, literal | 32 | 149 | 133 | 2,192 | 2,341 | 251,064 |
| NIST 32-AND XAG, exact output basis | 32 | 141 | 125 | 2,010 | 2,146 | 251,064 |
| NIST 32-AND XAG, searched affine product basis | 32 | 134 | 118 | 1,699 | 1,828 | 169,488 |
| NIST inverse 34-AND XAG, exact output basis | 34 | 141 | 125 | 2,030 | 2,167 | 234,808 |

The 29-AND certificate is from
<https://umizame.github.io/S-box_29-AND/>. The 32-AND forward and 34-AND
inverse SLPs are from the
[NIST circuit repository](https://github.com/usnistgov/Circuits/tree/master/data/slp/aes).

The exact output-basis pass is a minimum-weight basis calculation in a binary
vector matroid. The product-basis search uses the 12 affine representations
of each product `ab`; every representation differs from `ab` only by an affine
term, which is propagated through all later masks.

The best known-circuit XAG remains strictly dominated by the current
production S-box in auxiliaries, couplers, all terms, and coefficient range.
As a monolithic marker it nevertheless avoids the exposed legacy XOR system,
so whole-cipher coupler counts can improve at the cost of variables and
coefficient range.

## Fixed-output full AES results

Each cell is `variables / couplers / max |coefficient|`.

| Instance | Current automatic mode | 85-aux tower marker | 118-aux XAG marker |
|---|---:|---:|---:|
| AES-128 enc | 21,136 / 457,680 / 2,401 | 24,142 / 296,878 / 1,210,904 | 30,742 / 406,451 / 169,488 |
| AES-128 dec | 22,653 / 1,342,797 / 12,846 | 24,874 / 447,022 / 1,210,904 | 31,474 / 556,495 / 169,488 |
| AES-192 enc | 24,122 / 583,394 / 3,157 | 27,513 / 345,613 / 1,210,904 | 34,905 / 468,276 / 169,488 |
| AES-192 dec | 25,759 / 1,576,881 / 18,806 | 28,783 / 666,885 / 1,210,904 | 36,175 / 789,418 / 169,488 |
| AES-256 enc | 28,871 / 620,420 / 2,236 | 33,348 / 410,656 / 1,210,904 | 42,456 / 561,831 / 169,488 |
| AES-256 dec | 31,047 / 1,620,305 / 13,709 | 34,483 / 653,006 / 1,210,904 | 43,591 / 803,935 / 169,488 |

The XAG marker is not a clean win: the 85-auxiliary tower marker beats it on
both variables and couplers, while the current automatic construction beats
it on variables and coefficient range. Its only role is an intermediate
coefficient/coupler tradeoff, so it remains opt-in rather than becoming the
paper default.
