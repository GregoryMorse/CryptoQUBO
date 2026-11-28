# Factoring QUBO validation and benchmarks

This report separates verified QUBO construction from arithmetic-only
experiments and from runs stopped by the resource guard. No missing result is
extrapolated into a claimed model size.

## Correctness status

- Fixed-product grade-school and Karatsuba QUBOs were exhaustively checked for
  every target from 1 through 512. The validation covered 175,788 assignments
  per method and checked both zero and positive energies.
- CRT multiplication has an exhaustive small regression and verified
  random-prime witnesses at 128, 256, 512, and 1024 bits.
- CRT square is exhaustive for the \(17\cdot19\) test domain and has a verified
  128-bit random-prime witness.
- Difference of squares is exhaustive on its parity-reduced
  \(17\cdot19\) domain and has a verified 128-bit witness.
- Montgomery REDC has a verified \(17\cdot19\) witness. Its 128-bit construction
  exceeded the 2 GiB benchmark limit, so no large-size count is claimed.
- Generic `toom_cook_k` is an exact rational-interpolation arithmetic oracle,
  tested for \(k=2,\ldots,7\).
- Toom-2, Toom-3, and Toom-4 now have fixed-product QUBO builders. The
  balanced and nonnegative Cook point schedules were exhaustively checked on
  a four-by-four-bit truth table, including positive energy for every invalid
  product.
- Unsigned constant floor division is encoded as \(x=dq+r\), with
  \(0\leq r<d\); exact division fixes \(r=0\). Both forms were exhaustively
  checked for \(0\leq x\leq31\), \(d=3\).

The exact small-domain result is stored in
`research_results/factoring_qubo_small_validation.json`.

## Corrected 128-bit comparison

All successful rows use the same deterministic random-prime target and include
a zero-energy witness check.

| Method | Variables | Max coefficient | Quadratic terms | Peak memory | Status |
|---|---:|---:|---:|---:|---|
| CRT, block 1 | 2,981 | 1,002 | 98,527 | 157 MiB | verified |
| Grade school, block 1 | 4,791 | 1,027 | 147,330 | 93 MiB | verified |
| Karatsuba, block 1 | 3,813 | 49,550 | 625,935 | 166 MiB | verified |
| CRT square | 2,893 | 401,367,241,705,551,337,667,328 | 3,903,352 | 886 MiB | verified |
| Difference of squares | 2,680 | 358,916,879,274,238,233,942,272 | 3,252,700 | 814 MiB | verified |
| Montgomery REDC | — | — | — | >2 GiB | resource limit |

Karatsuba saves variables at this size but loses badly on density and
coefficient range. Its QUBO crossover is therefore not the ordinary arithmetic
crossover.

## 64/128/256-bit total-variable comparison

All rows use deterministic balanced random-prime factors and the same
one-bit carry blocks. A number is reported only after checking that the known
factor witness has zero energy. “limit” means the isolated worker exceeded
the fixed 2 GiB construction-memory guard.

| Method | 64 bits | 128 bits | 256 bits |
|---|---:|---:|---:|
| Difference of squares | **858** | 2,680 | limit |
| CRT square | 930 | 2,893 | limit |
| CRT multiplication, old relation-only selection, block 1 | 1,247 | 2,981 | 7,726 |
| CRT multiplication, complete-cost selection, block 4 | 902 | **2,092** | **4,657** |
| Karatsuba | 1,223 | 3,813 | 11,676 |
| Toom-2 direct interpolation | 1,577 | 4,573 | 13,275 |
| Toom-3, nonnegative Cook points | 1,930 | 4,932 | 13,573 |
| Toom-3, GMP signed points | 1,877 | 5,195 | 14,913 |
| Toom-4, nonnegative Cook points | 2,900 | 6,348 | 15,330 |
| Toom-4, balanced signed points | 2,412 | 5,873 | 15,618 |
| Grade school | 1,320 | 4,791 | 17,988 |
| Montgomery REDC | 1,971 | limit | limit |

The low-variable difference-of-squares and CRT-square rows are exceptionally
dense. At 128 bits they have 3,252,700 and 3,903,352 quadratic terms,
respectively, and both exceed the 2 GiB guard at 256 bits. Complete-cost CRT
selection with four-bit carry blocks has 316,357 quadratic terms at 256 bits.
Karatsuba has fewer variables than every Toom variant from the original
comparison at 256 bits, but has 6,333,786 quadratic terms versus 1,903,985 for
nonnegative Toom-3.

The detailed machine-readable rows, including coefficients, timings, and peak
memory, are in:

- `research_results/factoring_qubo_benchmarks_64_full.json`
- `research_results/factoring_qubo_benchmarks_128_full.json`
- `research_results/factoring_qubo_benchmarks_256_full.json`
- `research_results/factoring_qubo_benchmarks_crt_full_cost.json`

## Does CRT scale as \(O(n\log n)\)?

It is still not proved for the legacy `sat_qubo.factoring_qubo` construction,
and the measurements below should not be described as a complexity theorem.
There is now a separate proved variable-count construction in
`compiler.crt_tree_multiplication_qubo`: direct CRT idempotent coordinates
give exact solver-free `O(n log n)` variables.  Its current global recovery
squares are dense and have very large coefficients, so it does not supersede
the coefficient-controlled legacy builder for hardware experiments. With complete-block
selection and four-bit carry blocks, total variables are 902, 2,092, and
4,657 as target width doubles from 64 to 128 to 256 bits. Across the fourfold
width increase that is an empirical exponent of about 1.18. This is much
closer to the hoped-for behavior than the former 1,247/2,981/7,726 sequence,
but three finite measurements are not evidence of a proved \(O(n\log n)\)
bound.

There is also a structural reason to be cautious. If the first \(r\) coprime
small moduli are used, their log-product grows like \(r\log r\), so covering an
\(n\)-bit range needs about \(n/\log n\) moduli. Each modulus separately
reduces both roughly \(n/2\)-bit factors and enforces a residue product.
Zero-auxiliary cached residue multipliers remove an important constant cost,
but they do not make those repeated reductions free. A quasi-linear
integer-CRT algorithm based on product/remainder trees therefore does not
automatically imply a quasi-linear QUBO produced by this code.

For the measured targets the optimizer selected 16, 23, and 40 moduli. Their
least-common-multiple widths were 81, 128, and 256 bits. The 64-bit overshoot
is intentional: the optimizer found the extra cached moduli cheaper in its
auxiliary-variable objective than a tighter cover.

## Large-size results

| Bits | Method | Block | Variables | Max coefficient | Quadratic terms | Peak memory | Status |
|---:|---|---:|---:|---:|---:|---:|---|
| 512 | Grade school | 1 | 69,205 | 16,387 | 6,814,308 | 1.33 GiB | verified |
| 512 | CRT | 4 | 10,669 | 1,048,592 | 1,251,219 | 442 MiB | verified |
| 1024 | Grade school | 1 | — | — | — | >2.5 GiB | resource limit |
| 1024 | CRT | 1 | 41,135 | 16,384 | 7,133,148 | 1.91 GiB | verified |
| 2048 | CRT | 32 | — | — | — | >3 GiB | resource limit |
| 4096 | all | — | — | — | — | — | not run after preflight |

The 1024-bit CRT row is the strongest complete large result. The 2048-bit run
was stopped at the fixed 3 GiB limit after 408 seconds. Since every calibrated
non-CRT builder grows faster and 2048-bit CRT already exceeded the limit, a
4096-bit construction was not launched.

Block size is a genuine multi-objective parameter. One-bit blocks sharply
reduce coefficients; larger blocks can reduce variables, terms, and build
memory but increase coefficient range.

## Important fixes

- Fixed-target column equalities now place target bits on the subtraction side;
  nonzero targets previously asserted instead of building a QUBO.
- Carry ranges use signed coefficient bounds rather than raw term counts.
- CRT no longer asks the synthesizer for a compact relation before checking
  whether the exact residue class exists.
- CRT covering selection now minimizes the measured auxiliary count of each
  complete constructed modulus block: both operand reductions and the fixed
  modular relation.  The previous relation-only estimate could assign cost
  zero to a cached relation while omitting dozens of reduction variables.
  Coefficient size is intentionally not part of this primary selection
  objective.
- The covering MILP represents every prime-power layer of the selected LCM.
  It no longer adds logarithms of overlapping composite moduli as if they
  were coprime.
- Partial modulus tables are respected: 81 does not claim classes 3 or 9, and
  128 does not claim class 2.
- Generated powers of two above 128 are not automatically chosen for CRT. Their
  polynomial is cheap, but the coupled witness map costs \(2^{2e}\) states for
  modulus \(2^e\).
- The Montgomery path now truncates the product to exactly \(B\) low bits and
  constrains the full identity \(T+mN=NR\).
- Public builders return models without automatically invoking Gurobi, D-Wave,
  or writing solver files.

## Toom-Cook and exact division

Division by a positive constant is not a barrier to a QUBO encoding. For floor
division, `floor_div_const_qubo` enforces
\(x=dq+r,\ 0\leq r<d\). For the exact divisions in a Toom interpolation chain,
the same primitive uses \(r=0\). This directly implements the observation that
\(\lfloor x/3\rfloor=q\) iff \(x=3q+r\), \(r\in\{0,1,2\}\).

The new Toom QUBOs usually take a still cheaper route: introduce the
nonnegative convolution coefficients and constrain all evaluation equations
simultaneously. This is exact integer interpolation, but it does not
materialize classical temporary quotients and then eliminate them. It is a
one-level Toom split whose pointwise products use the existing
grade-school/Karatsuba base machinery.

Two source-labelled point families are benchmarked:

- GMP Toom-3 uses \(0,1,-1,2,\infty\), five products, and an exact division by
  3 in its classical interpolation schedule:
  [GMP Toom-3](https://gmplib.org/manual/Toom-3_002dWay-Multiplication).
- The nonnegative Cook baseline uses \(0,1,\ldots,2k-3,\infty\).
  Balanced signed schedules follow the small-point matrix families studied by
  Bodrato and Zanoni:
  [What About Toom-Cook Matrices Optimality?](https://www.crypt-security.com/site/wp-content/uploads/2018/05/WhatAboutToomCookMatricesOptimality.pdf).

The classical schedule with the fewest additions/divisions is not necessarily
the QUBO with the fewest variables. At 128 and 256 bits, nonnegative Toom-3
beats GMP's signed points in variables, density, and coefficient range. This
does not prove global QUBO optimality, but it rules out assuming that a
classical optimal chain remains optimal under the QUBO cost model. The
division lower bounds in
[The Division Barrier](https://epubs.siam.org/doi/10.1137/1.9781611978971.190)
concern classical interpolation complexity; they do not prevent the
\(x=dq+r\) constraint above.

## Reproduction

```powershell
python scripts/validate_factoring_qubos.py --maximum-target 512
python scripts/benchmark_factoring_qubos.py --bits 64 128 256 --blocksize 1 --memory-gib 2
python scripts/benchmark_factoring_qubos.py --bits 1024 --methods crt --blocksize 1 --memory-gib 3 --timeout 300
```

The benchmark harness generates deterministic prime pairs, isolates each
method in a child process, checks the known witness, records structural metrics,
and terminates a worker that exceeds its time or memory limit.
