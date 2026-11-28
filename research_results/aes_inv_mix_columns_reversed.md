# Reverse-oriented AES InvMixColumns benchmark

Date: 2026-07-26

Configuration:

- fixed-output AES QUBOs;
- automatic S-box selection;
- default XOR-search budgets and seeds (`100000` for AES-128 and `50000`
  for AES-192/256);
- every generated QUBO validated with the known witness at energy zero.

`inv_mix_columns_reversed` computes the ordinary direct map
`y = MixColumns^-1 x`, but emits the equivalent full-rank parity basis
`MixColumns y = x`.  This gives InvMixColumns the row sparsity of forward
MixColumns.

## One 128-bit InvMixColumns layer

| Encoding | Parity incidences | Maximum row weight | QUBO variables | Quadratic terms | Max abs coefficient |
|---|---:|---:|---:|---:|---:|
| Conventional expanded inverse | 2016 | 20 | 572 | 6244 | 155 |
| Reverse-oriented inverse | 864 | 8 | 512 | 3464 | 101 |
| Change | -1152 | -12 | -60 | -2780 | -54 |

These layer QUBOs use no stochastic XOR search.

## Full fixed-output AES QUBOs

| Instance | Variables before | Variables after | Quadratic before | Quadratic after | Max abs coeff before | Max abs coeff after |
|---|---:|---:|---:|---:|---:|---:|
| AES-128 enc | 21136 | 20921 | 457680 | 452120 | 2401 | 2288 |
| AES-128 dec | 22653 | 21137 | 1342797 | 557567 | 12846 | 7392 |
| AES-192 enc | 24122 | 24107 | 583394 | 580411 | 3157 | 2983 |
| AES-192 dec | 25759 | 23974 | 1576881 | 611765 | 18806 | 3885 |
| AES-256 enc | 28871 | 28871 | 620420 | 620420 | 2236 | 2236 |
| AES-256 dec | 31047 | 28748 | 1620305 | 614851 | 13709 | 2464 |

Decryption changes:

| Instance | Variable change | Quadratic change | Max abs coefficient change |
|---|---:|---:|---:|
| AES-128 dec | -1516 (-6.7%) | -785230 (-58.5%) | -5454 (-42.5%) |
| AES-192 dec | -1785 (-6.9%) | -965116 (-61.2%) | -14921 (-79.3%) |
| AES-256 dec | -2299 (-7.4%) | -1005454 (-62.1%) | -11245 (-82.0%) |

AES-256 decryption is now smaller than encryption in both variables and
quadratic terms.  AES-192 decryption uses fewer variables than encryption and
only 5.4% more quadratic terms.  AES-128 retains a larger coefficient and
quadratic-term gap, but the former decryption blow-up is removed.

## Runtime correction

Affine expansion itself took about 0.7 seconds.  The initial implementation
exposed a legacy quadratic fixed-point bottleneck: every simultaneously ready
XOR row was compared with every other row using Python set intersections, and
the subsequent reducer repeatedly rebuilt frozensets and overlap dictionaries.

The fixed implementation:

- builds the dependency graph through a variable-to-row incidence index; and
- performs greedy sparse reduction with integer bit masks and `bit_count()`.

It preserves the same elementary GF(2) row operations, ordering rules, and
tie-breaking.  After this correction, the six paper-budget builds completed
in roughly 25 to 85 seconds each on the benchmark host instead of remaining
in fixed-point processing for hours.
