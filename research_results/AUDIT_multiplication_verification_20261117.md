# Audit: multiplication-verification research (state as of 2026-11-17)

Scope: `research_results/`, `sat_qubo/data/`, `sat_qubo/*` (new modules), `compiler/`,
`scripts/`, `docs/`, `rsa_paper/`. `formal/` was excluded on purpose.

Target used to judge everything: an exact (ideal) QUBO for **multiplication
verification** (`A*B = N` with `N` fixed, or `A*B = Y` with `Y` free). It should have
**O(n) or O(n log n)** variables, **max|Q| <= 2** (maxQ2), and be **sparse**, meaning
bounded degree and O(1) couplers per variable.

Evidence labels: **[P]** proved, **[X]** exhaustively or solver verified,
**[E]** empirical or measured, **[C]** conjectural, **[M]** this audit's own cost
model (not yet a built or verified construction).

Unless stated otherwise, `n` below is the **factor** width. The product `N` has `2n` bits.

---

## Status after review (revised 2026-11-18)

This section supersedes the conclusions of the first version. The body has been
corrected to match it.

The bar: **O(n log n) variables or better, bounded coefficients and bounded
degree, all at once.** Quadratic and other power-law constructions are out,
however small their coefficients.

### What is now established

1. **The bar is met in principle, by an existence construction.**
   - Harvey and van der Hoeven state that their O(n log n) multiplication bound
     also holds in the Boolean circuit model.
   - Any fan-in-two Boolean circuit with S gates compiles to an ideal QUBO with
     O(S + n) variables and couplers, max|Q| = 1 and degree ≤ 6 (§1.1). The
     construction came from review; this audit checked it independently.
   - Together they give an exact, solver-free QUBO for multiplication
     verification with O(n log n) variables, max|Q| = 1 and degree ≤ 6.
   - Nobody has built that circuit, and its constants are far too large for RSA
     widths. It settles the asymptotic question, not the practical one.
2. **The manuscript understates this.** `rsa_paper/main.tex:1084-1116` uses
   Fürer's weaker `O(n log n 4^{log* n})` circuit bound and says a bounded, sparse
   O(n log n) QUBO "remains open". Both statements need correcting.
3. **Nothing built meets the bar.** Every dense result fails on coefficients and
   degree. Every bounded, sparse result built or costed so far fails on size.

### The open targets

- **(a) An in-class construction with good finite-size counts.**
- **(b) A genuinely linear verifier.** It must be *uniform*: either the
  free-product relation `AB = Y`, or a fixed-`N` compiler that does not know the
  factors. Otherwise a per-instance O(n) encoding can simply hardwire the answer.

### Everything re-scored at a 1024-bit N (n = 512 factor bits)

| construction | variables | largest coefficient | max degree | size class once bounded and sparse | meets the bar? |
|---|---:|---:|---:|---|---|
| Harvey–van der Hoeven circuit + maxQ1 compiler (§1.1) | not built; constants very large | 1 | 6 | O(n log n) | yes, as an existence result |
| dense CRT coordinate (built) [P] | 13,861 | 2,083 bits | 1,622 | not bounded or sparse | no: coefficients, degree |
| the same CRT with carries added | ≈3.4M [M] (1.14M adder-bit sites) | small | bounded | Θ(n²) with the current expansion | no: size |
| CRT product tree with carries added | ≈1.8M [M] (0.61M adder-bit sites) | small | bounded | Θ(n²) with the current expansion | no: size |
| generic-prime NTT (repo estimate) | 176,047 | ~p⁴, about 150 bits | O(log n) cliques | not bounded | no: coefficients |
| ported serial [P] | 1.83M | 2 | 12 | Θ(n²) | no: size |
| maxQ2 Karatsuba, §4.1 [M] | 0.59M | 2 | ~12 | Θ(n^1.585) | no: size |
| Mersenne-CRT, §4.2 [M] | 0.38M | 2 | ~12 | n^(1+ε), about n^1.35 here | no: size |
| Schönhage–Strassen, §4.3 [M] | 1.04M | 2 | ~12 | O(n log n log log n) | no, by a log log n factor; prototype candidate |

The dense CRT, adder-bit-site and NTT figures are from
`docs/fast_multiplication_qubo_recurrence.md`. The dense CRT row is two cliques of
1,623 variables with 2,632,506 couplers. The ≈3.4M and ≈1.8M figures multiply the
repo's adder-bit counts by 3 variables per maxQ2 adder bit.

### How to read the numbers

- **The dense CRT count is not comparable with any bounded, sparse count.** Its
  size comes from two weighted equality cliques of 1,623 variables with 2,083-bit
  weights.
- **The CRT carry counts are not a lower bound.**
  - The quadratic incidence count is the cost of the *current* carry expansion,
    not of every way to bind binary factors to residues.
  - Known remainder-tree methods cost `O(M(n) log n)`, a log factor above
    multiplication.
  - Whether binding fits in O(n log n) with bounded coefficients and degree is
    open. It is the decisive question for the CRT line (§8, step 3).
- **Leaf research matters if binding becomes cheap.** In the dense model, the
  repo's conditional compact-leaf column gives 5,440 variables against 13,861 at
  this width, 61% fewer (`docs/fast_multiplication_qubo_recurrence.md:280`). That
  is neither measured nor sparse, but it is the size of the prize.
- **The SSA figure is a model, not a floor.** It is about `230·n·log2(n)`, and
  about 88% of it is pointwise products, so optimising the butterflies alone
  cannot move it much.

### Corrections to the first version (each now fixed in the body)

- **Power-law constructions were ranked as leads.** Karatsuba, Toom-k and
  Mersenne-CRT are now parked (§4).
- **SSA was called "in class".** It is O(n log n log log n), outside a strict
  O(n log n) bar.
- **"Even a perfect leaf catalog changes total CRT size by ≤ 2.3%" was wrong.**
  - The 2.3% figure is what the *existing* catalog replaces: 736 leaf variables
    at 2048-bit `N`, where 22 of the 234 primes have catalog leaves.
  - A complete compact-leaf family would save about 61% in the dense model.
- **The quadratic dyadic fit is for an older interface.**
  - `floor((r-3)^2/4)+r+4` fits the disjoint-port counts on the finite prefix
    r = 7..13.
  - The current shared-decoder catalog
    (`sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.txt`) has 12, 15, 19, 23, 28,
    35 and 42 variables at r = 9..15, excluding adapters. The overhead grows, but
    the series does not establish quadratic scaling.
  - Recent exact exclusions say which local rewrites to stop repeating, not which
    global encodings are impossible.
- **Karatsuba is documented, and a 24-bit comparison exists.**
  - The manuscript has a section on the carry-save Karatsuba
    (`rsa_paper/annealer_friendly_factor_port_qubo.tex`, around line 527).
  - The five-method 24-bit table on ideal Zephyr-12
    (`rsa_paper/generated_accepted_method_comparison.tex`) has factor-ported CRT
    at 1,080 physical qubits against 1,635 for Karatsuba, with larger
    coefficients (46, 61) and logical degree 34.
  - What is missing is the same comparison at larger widths.
- **The product-sum bound was over-read.** `t−1` auxiliaries for `t ≤ 6` bounds
  constructions that treat each column as an independent product sum with fresh
  witnesses. It does not prove every column-processing architecture quadratic.
- **The lower-bound framing needed updating.**
  - The Afshani–Freksen–Kamma–Larsen Ω(n log n) bound is conditional on the
    network coding conjecture and concerns circuits that *compute* the product.
  - Braverman and He's October 2026 preprint (arXiv:2610.10108) claims a
    counterexample to the undirected multiple-unicast conjecture. It has not
    been peer reviewed.
- **The SSA twiddle is not free.** In `Z/(2^K+1)` a power-of-two twiddle is a
  signed shift, not a free permutation of canonical unsigned bits. The wrap has
  to be fused into the butterfly's carry equations (§4.3).

---

## 0. Bottom line

1. **The target was never posed precisely, and two incompatible metrics got mixed.**
   - Most headline numbers count *variables* in a *dense, unbounded-coefficient*
     QUBO: the CRT construction, the linear-leaf conjecture, the dyadic and modular
     leaves.
   - In that setting a linear equality with n-bit weights is free. That is why the
     variable counts look near-linear: 29,637 variables at 2048-bit `N`.
   - In the maxQ2 + sparse setting the same equality costs one adder bit for every
     populated coefficient bit. The repo itself measured this: 17.8M bit-incidences
     at 4096 bits.
   - **Results in the dense setting do not carry over to the sparse one.** Most of
     the past three months of effort went into the dense setting.
2. **The maxQ2 + sparse problem has a clean characterisation that the corpus never
   states (§1).**
   - For bounded coefficients and bounded degree, minimum QUBO size equals
     *nondeterministic Boolean circuit size*, up to constants.
   - **O(n log n) is therefore already true in principle, at max|Q| = 1 and degree
     ≤ 6.** The Harvey–van der Hoeven circuit compiled gate by gate with the §1.1
     compiler gives it.
   - **Linear size would be a new complexity-theoretic result.** No catalog search
     will turn it up by accident.
3. **The best bounded + sparse results are real and under-sold, but none of them is
   O(n log n).**
   - The **coefficient-two serial multiplier** is maxQ2, has degree ≤ 12, and is
     solver-free and proved. It uses `7mn-5m-2n` variables.
   - The **carry-save Karatsuba** is ~n^1.6, has degree 9 and maxQ 7. It beats the
     serial multiplier from 128-bit `N` upward. The manuscript describes it and
     includes it in a 24-bit comparison table, but `docs/` does not.
   - Neither appears in `ready_to_use_formula.md`.
4. **None of the classical fast-multiplication structures in §4 meets the strict
   bar.**
   - **Schönhage–Strassen over `Z/(2^K+1)`** (§4.3) is maxQ2 and sparse at
     `O(n log n log log n)`, so it misses by a log log n factor. Its twiddles are
     signed shifts rather than generic-prime constants, which removes the reason
     the repo dismissed NTT. It is the concrete prototype candidate. My cost model
     **[M]** puts it at about 1.04M variables for a 1024-bit `N`.
   - **Karatsuba, Toom-k and Mersenne-modulus CRT** (§4.1, §4.2, §4.4) are smaller
     at RSA widths in the same model (0.59M and 0.38M at 1024-bit `N` for the first
     and last), but they are power-law, not O(n log n). They are kept as a record
     of what was costed, not as recommendations.
5. **The October–November campaign (rounds 1–2576) should pause for the sparse
   objective.**
   - It optimizes per-modulus inverse leaves `x*y ≡ 1 (mod 2^r)`. The current
     shared-decoder cores have 12, 15, 19, 23, 28, 35 and 42 variables at
     r = 9..15, excluding adapters **[X]**. The overhead grows, but the scaling is
     not established either way. The quadratic fit in
     `linear_compiler_contract.txt` is for the older disjoint-port interface.
   - maxQ and degree grow with r. Nothing has improved since round 2328 (Nov 5).
   - Leaf quality pays off only once residue binding is cheap in the bounded,
     sparse setting, and that has not been measured (§8, step 3). The existing
     catalog replaces only a few percent of flat CRT variables; a complete
     compact-leaf family would save about 61% in the dense model.
6. **Hygiene risk.**
   - `compiler/`, `scripts/`, `docs/`, `sat_qubo/data/` and almost all of
     `research_results/` are **untracked by git**. Only 4 files under those
     directories are tracked.
   - That is about 2,100 scripts, about 310 compiler modules and about 4 GB of
     certificates with no version history.

---

## 1. Framing: what "maxQ2 + sparse" actually buys (and forbids)

**Observation (easy, but it should be written down) [P-sketch].** Let *q(n)* be the
minimum number of variables in an ideal QUBO for `A*B=Y` with integer coefficients
bounded by a constant *c* and maximum variable degree bounded by a constant *d*. Let
*S(n)* be the minimum size of a fan-in-2 *nondeterministic* Boolean circuit that
accepts exactly the valid triples, with the auxiliary variables as the
nondeterministic witness. Then `q(n) = Θ(S(n))`.

- **QUBO ⇒ circuit.**
  - The energy is a sum of `O(q·d)` terms, each bounded by c.
  - Each term is an AND of at most two bits, times a constant.
  - A carry-save adder tree sums them and tests whether the total is zero, using
    `O(q·d·log c) = O(q)` gates.
- **Circuit ⇒ QUBO.**
  - Bound fan-out with copy trees; this costs O(S).
  - Replace each gate by a constant-size ideal cell: maxQ2 AND or majority with a
    duplicated output, maxQ2 XOR with 2 auxiliaries
    (`sat_qubo/data/qubo_structured_gate_frontier.txt`), and so on.
  - Each cell is nonnegative, so the sum is ideal.
  - Coefficients stay bounded because every wire meets O(1) cells. With the
    field-neutral link of §1.1 they stay in `[-1,1]` for an arbitrary circuit, at
    degree ≤ 6.

**Consequences.**

- **O(n log n) multiplication verification at max|Q| = 1 and degree ≤ 6 exists.**
  - Harvey and van der Hoeven state that their bound holds in the Boolean circuit
    model, and §1.1 compiles any circuit.
  - `docs/fast_multiplication_qubo_recurrence.md` calls this only "a credible
    route", and `rsa_paper/main.tex` still calls it open. Both should be updated.
  - The open problem is **constants**, not the exponent.
- **O(n) maxQ-bounded sparse is equivalent to linear-size nondeterministic circuits
  for multiplication verification.**
  - As far as I know, no such construction is known, and none is ruled out. Only
    linear lower bounds exist.
  - The Afshani–Freksen–Kamma–Larsen Ω(n log n) bound is conditional on the network
    coding conjecture and concerns circuits that *compute* the product. Whether it
    covers *verification* with a free witness is, to my knowledge, unsettled.
  - Its premise is now also challenged. Braverman and He's October 2026 preprint
    (arXiv:2610.10108) claims a counterexample to the undirected multiple-unicast
    conjecture. It has not been peer reviewed.
  - **A linear result would be a genuine breakthrough**, but it would come from an
    algorithmic idea about verification, not from cell censuses.
  - **The linear target must be uniform.** Use the free-product relation
    `AB = Y`, or a fixed-`N` compiler that does not know the factors. Otherwise a
    per-instance encoding for a fixed `N` can simply hardwire the answer.
- **Verification is strictly more permissive than computation**, and the corpus
  under-uses this. Witnesses can carry any intermediate value: quotients, residues,
  transform values, convolution coefficients. Anything a computation must
  *derive*, a verifier only *checks*. That removes CRT reconstruction, Toom
  interpolation and every exact division (§4).
- **Coefficient bits are the honest currency in the dense setting.**
  - The dense CRT has 29,637 variables at 2048-bit `N`, but 10.4M reconstruction
    couplers carrying 4,144-bit coefficients.
  - Variable count alone does not compare a dense construction with a sparse one.
  - Report variables, couplers, max degree and max|Q| together, and preferably
    physical qubits after embedding.

### 1.1 Field-neutral circuit compiler: max|Q| = 1, degree ≤ 6 [P, checked]

The construction came from review. This audit checked it independently.

**Cells.**

- **Gate:** the maxQ1 NOR cell `and_complemented_dual_q1`
  (`sat_qubo/gadget_catalog.py:254`). It has pins `(a, b, z)` and a private `w`,
  with `z = NOR(a, b)` and `w = 1 − z`. NOR is functionally complete.
- **Link:** the field-neutral equality `E(x, y, t) = 1 − t − xy + xt + yt`.
  - Minimising over the private bit `t` gives 0 when `x = y` and 1 when `x ≠ y`.
  - It adds **no linear term to either endpoint**, and its quadratic terms are ±1.

**Construction.**

1. Every gate gets its own pins and its own `w`.
2. Every net becomes a copy path `c_0 – c_1 – …`, with consecutive nodes joined by
   links. Each path node is linked to exactly one gate pin.
3. Primary inputs are path nodes. A fixed output bit is substituted at its driver
   pin.

**Why coefficients cannot accumulate.**

- Links add no linear field. A path node's field is therefore 0, and a pin's field
  is whatever its one gate cell gives it, at most 1.
- No variable pair occurs in two cells, so every coupler is ±1.
- **Degree.** A path node meets at most three links (two neighbours and one pin),
  and each link adds two couplers, so its degree is at most 6. A pin meets one
  gate cell (3 couplers) and one link (2), so its degree is 5.
- Substituting a fixed output at its driver pin adds at most one unit of field to
  each neighbour, and every neighbour starts at field 0.
- Each cell is nonnegative and ideal, so the sum is ideal.

**Size.** O(S + n) variables and couplers for an S-gate circuit. The 3×3
multiplier below uses about 11.7 variables per NOR gate.

**Exhaustive check.** The script is
`research_results/audit_20261117_field_neutral_copy_check.py`. It minimises
exactly over every hidden variable by min-sum variable elimination.

| circuit | rows checked | variables (before fixing N) | max\|h\| | max\|J\| | max degree |
|---|---:|---:|---:|---:|---:|
| `NOR(a, a)` (repeated input to one gate) | 4 | 9 | 1 | 1 | 5 |
| XNOR from 4 NORs, with fan-out | 8 | 44 | 1 | 1 | 6 |
| 2×2 multiplier (18 NORs), every N in 0..15 | 256 (A, B) pairs | 206 | 1 | 1 | 6 |
| 3×3 multiplier (66 NORs), N ∈ {0, 6, 12, 13, 21, 35, 49, 63} | 512 (A, B) pairs | 774 | 1 | 1 | 6 |

Every row gives energy 0 exactly on valid rows and at least 1 on every invalid
row. For the multipliers, the coefficient and degree columns are the worst case
with `N` fixed.

**Consequence.** Any circuit-size bound for multiplication transfers, with a
constant-factor overhead, to a QUBO with max|Q| = 1 and degree ≤ 6. With
Harvey–van der Hoeven the size is O(n log n). This replaces the first version's
caveat that exact coefficient control "has not been proved for an arbitrary
circuit".

---

## 2. Scoreboard: what exists today

`n` is factor bits; `N` has `2n` bits. "Measured" means the audit re-ran the
constructor.

| construction | where | vars @ n=128 | vars @ n=256 | vars @ n=1024 | max\|Q\| | max degree | status |
|---|---|---:|---:|---:|---:|---:|---|
| coefficient-two serial (unported) | `sat_qubo/block_multiplication_qubo.py:331` | 81.7k | 327k | 5.24M | **2** | 3n−2 | [P] |
| coefficient-two **ported** serial | `...:495` | 113,792 | 456,960 | ≈7.33M | **2** | **12** | [P], measured |
| carry-save ported **Karatsuba** | `...:832` | 83,929 (55,698 with base case 6) | 257,860 (172,497 with base case 6) | — | 7 (h), 4 (J) | **9** | measured, exact by composition |
| legacy schoolbook (dense) | `sat_qubo/factoring_qubo.py` | 17,988 | 69,205 | — | 4,099–16,387 | dense | [E] |
| CRT coordinate (flat) | `compiler/crt_tree_multiplication_qubo.py` | 3,014 | 6,527 | 29,637 | 2^534 – 2^4144 | clique | [P] variables |
| CRT product tree | same | 7,414 | — | 82,839 | ~2^n | O(n log n) | [P] |
| NTT (generic prime) | `compiler/ntt_multiplication_qubo.py` | — | 77,692 | 395,755 | ~p⁴ ≈ 1e43–1e49 | O(log n) cliques | estimate |
| Möbius mod 2^r (fixed odd target) | `rsa_paper/mobius.tex` | superpolynomial support ~exp(1.74√r) | | | 2 | up to 604 | [X] through r=80 |

The legacy and CRT rows are indexed by product width in their sources and are
placed here at the matching factor width. The NTT row is indexed by operand width
in its source and is copied as is.

Small exact multipliers have internal-variable counts `q(r,s)` (schoolbook is `rs-1`):

- 2×3 = 2 [X]
- 3×3 in [3, 4]
- 3×4 ≤ 7
- 4×4 ≤ 14
- 2×M ≤ 2M−3 [P]

These matter for base cases only, not for asymptotics.

---

## 3. Accomplishments worth keeping (ranked by relevance to the goal)

1. **The maxQ2 sparse serial multiplier [P].**
   - The key facts are exhaustive and minimal:
     - the plain full adder needs maxQ 4 [X];
     - **duplicating the carry makes it maxQ2** (20 nonzeros) [X];
     - the fused `p+q+ab=s+2c` cell with witnesses `z=w=ab`, `u=c` is maxQ2 with
       29 nonzeros [X];
     - a fixed complement gauge gives factor bits zero linear field, so fan-out
       costs couplers, not coefficients.
   - This gauge/port technique is the reusable invention for maxQ2 arithmetic. The
     field-neutral link of §1.1 is the general-purpose complement: it composes any
     circuit at maxQ1 without gauge bookkeeping, at the price of one private bit
     per link.
   - **Not in `ready_to_use_formula.md` or the README.**
2. **Carry-save ported Karatsuba (measured; in the manuscript, not in `docs/`).**
   - It is the only measured family that is sub-quadratic, sparse and
     bounded-coefficient at once.
   - Local exponents measured by the audit: 1.92 → 1.62 trending to log₂3.
   - Its maxQ 7 comes only from the cells it uses: square-form full adders and the
     plain AND.
3. **Exhaustive cell censuses at maxQ2 [X].**
   - The complete 3-input/2-output cell census at Q2/Q4/Q8/Q16/unbounded.
   - The complete 4-input/2-output graph census (round 2558).
   - The duplicated-output maxQ2 censuses.
   - The universal maxQ2 symmetric gate: 3n auxiliaries [P].
   - Parity at maxQ2 needs a majority-class companion [X].
   - Together these are a near-complete maxQ2 technology library. That is the right
     raw material for a compiler.
4. **Product-sum lower bound [X for t ≤ 6].**
   - `Σ_{r<t} a_r b_r = Y` needs exactly `t−1` auxiliaries. The proof uses
     pair-syndrome cliques K5, K9, K17, i.e. `2^(t−2)+1` (`product_sum_carry_optimality.json`).
   - Combined with the diagonal audit, it shows that constructions treating each
     column as an independent product sum with fresh witnesses are quadratic. It
     does not prove that every architecture that processes columns is quadratic.
     Sub-quadratic constructions share work across columns, as Karatsuba, Toom and
     CRT do.
   - This negative result deserves headline status. A symbolic proof of the
     clique recursion would make it a theorem for all t.
5. **The O(n log n)-variable CRT construction and the honest audit of its
   reconstruction [P].**
   - The construction is correct.
   - The audit is a very good piece of work. It covers the incidence counts, the
     failure of NAF, and the `T(n)=2T(n/2)+Θ(n)` tree recurrence.
6. **Rectangular limb recurrence** `Q(M,m) ≤ ⌈M/m⌉Q(m,m)+O(M)` [P, implemented in
   `compiler/rectangular_multiplication_circuit.py`].
7. **Lift identity mod 2^(r+1)** [P]: `XY = 1 + 2^r T` ⇒ the next bit is the parity
   of `T+a+b`. The observation that the next carry is always quadratic on the parent
   chart [X at six widths] is the cleanest structural fact from the dyadic line.
   See also `compact_campaign_20261001/linear_compiler_contract.txt`.
8. **Common-factor atom** `E = RS + R − cR + cS` for `R = c(R+S)` [P]. It is
   elegant, but it is a product of two linear forms and so dense. It is useful only
   in the dense setting.

---

## 4. Directions costed in this audit

None of these meets the strict bar; the strict bound comes from §1.1.

- §4.3 misses by a log log n factor. It is the concrete prototype candidate.
- §4.1, §4.2 and §4.4 are power-law in size. They are recorded because they are the
  smallest maxQ2 + sparse counts found at RSA widths, not because they meet the
  goal.

### 4.1 maxQ2 Karatsuba (out of class: Θ(n^1.585))

- **What to do:** in `_PortedArithmeticBuilder`
  (`sat_qubo/block_multiplication_qubo.py:631`), replace the square-form full adder
  and the plain AND with:
  - the duplicated-carry full adder;
  - the duplicated-output AND;
  - the fused product-adder cell.
- **What has to be checked:** redo the gauge/field audit at every
  producer/consumer boundary. Use equality ports `(x−y)²` (field +1 at each end)
  versus NOT-ports to keep each wire's field within ±2. Alternatively, use the
  field-neutral link of §1.1, which adds no field at all and costs one private bit
  per link.
- **Expected result [C]:** maxQ2, degree ≈ 12, about n^1.6 variables.
  - The cost model [M] gives about **1.8M** variables at n=1024, against 7.33M for
    the serial multiplier.
  - The measured maxQ7 version, 172k–258k at n=256, calibrates the model (191k).
- **Kill criterion:** if the field audit forces port overhead above ~3 variables
  per adder bit, the crossover moves out past 512-bit factors.

### 4.2 Mersenne-modulus CRT verification (out of class: n^(1+ε))

**Idea.**

1. Choose pairwise-coprime exponents `k_i` (for example distinct primes). Then the
   moduli `M_i = 2^{k_i} − 1` are pairwise coprime, since
   `gcd(2^a−1, 2^b−1) = 2^{gcd(a,b)}−1`.
2. Optionally add `2^{k_0}`, whose residues are just the low bits and so are free.
3. Choose enough moduli that `Π M_i > 2^{2n}`.
4. For each modulus:
   - **Residue extraction, A and B.** `A mod (2^k−1)` is the sum of A's k-bit
     chunks with end-around carry. A carry-save fold costs about `n−k` maxQ2 full
     adders (≈3 variables per bit), so it is **linear and sparse**.
   - **The target.** `N mod M_i` is a constant, so it is free when `N` is fixed.
   - **Leaf check.** Check `a_i·b_i ≡ n_i (mod M_i)`, either as a k×k product
     followed by a fold, or by cyclic schoolbook or Karatsuba.
5. Soundness: the congruences give `AB ≡ N (mod ΠM_i)`, and `|AB−N| < ΠM_i`, so
   `AB = N`. Completeness: every true product has zero-energy witnesses.

**Why this fixes the documented bottleneck.**

- The repo's CRT binds residues by **reconstruction**,
  `x − Σ E_i r_i + Pq = 0`. That equality is dense with n-bit constants, and its
  carry expansion is Θ(n²).
- A verifier never reconstructs. It only needs **forward reduction**.
- For a generic prime, forward reduction is a division by a constant. It costs
  about `n·popcount(p)` incidences per prime, with about `n/log n` primes, which is
  quadratic again.
- For `2^k−1` the reduction is a fold, costing `O(n)` per modulus, and the moduli
  can be *large* (k ≫ log n), so there are few of them. The leaves are then general
  multiplications and recurse.
- The CRT audit agent concluded that "a CRT route can't beat fast multiplication".
  That conclusion stands asymptotically. Special-form moduli make each reduction
  cheap, but the moduli must then be large, and the recursion is n^(1+ε), which is
  above O(n log n). The special-form version improves the count at RSA widths only.

**Cost model [M]** (maxQ2, sparse; full adder = 3 variables per bit; leaves
recursive, falling back to Karatsuba; see the appendix):

| n (factor bits) | ported serial (formula) | Karatsuba-maxQ2 [M] | Mersenne-CRT, recursive [M] | gain vs serial |
|---:|---:|---:|---:|---:|
| 128 | 113,792 | 61,691 | 56,284 | 2.0× |
| 256 | 456,960 | 191,947 | 150,057 | 3.0× |
| 512 | 1.83M | 589,619 | 375,525 | 4.9× |
| 1024 | 7.33M | 1.80M | **0.96M** | 7.6× |
| 2048 | 29.3M | 5.44M | **2.40M** | 12.2× |

- **Asymptotics:**
  - With t moduli of size about 2n/t, the recurrence is
    `V(n) = t·V(2n/t) + O(t·n)`.
  - For constant t the exponent is `1/(1 − log_t 2)`: 1.5 at t=8 and 1.33 at t=16.
  - Letting t grow slowly gives n^{1+o(1)}. This is the classical multi-modular
    method (cf. Knuth, *TAOCP* Vol. 2, §4.3.3, Schönhage's modular algorithm).
- **Verification advantage:** no CRT reconstruction, and no garbage residues.
- **Composes with the dyadic line:** the power-of-two modulus `2^{k_0}` slot is
  exactly where the repo's mod-2^r work could plug in.

### 4.3 Schönhage–Strassen over `Z/(2^K+1)` (prototype candidate: O(n log n log log n))

- **Why it works here:**
  - In `Z/(2^K+1)`, 2 is a 2K-th root of unity.
  - Every NTT twiddle multiplication is a **signed shift**: the bits are rotated
    and the wrapped part is negated modulo `2^K+1`.
  - That is not a free permutation of canonical unsigned bits. Negating the
    wrapped part needs a complement plus a modular correction. Fuse that
    correction into the butterfly's carry equations rather than materialising a
    separate shifted residue.
  - Each butterfly is then one modular add and one modular subtract of
    (K+1)-bit words with the signed wrap folded in: maxQ2 adders, O(K) variables,
    bounded degree. The exact per-butterfly cost has not been measured.
  - A verifier guesses all transform values and checks each butterfly locally.
    Pointwise products are negacyclic K-bit products, handled recursively.
- **Result [C/M]:** about `O(n log n log log n)` variables, maxQ2, bounded degree,
  built only from adders. Unlike Harvey–van der Hoeven, the constants are explicit.
  They are not small: the model gives about `230·n·log2(n)` variables at RSA widths.
- **Why the repo missed it:** it dismissed NTT
  (`docs/fast_multiplication_qubo_recurrence.md`, "NTT is not a useful base case")
  on the basis of **generic-prime** NTT, where the twiddle constants cause the
  ~p⁴ coefficient blow-up. That objection does not apply here.
- **Model output [M]** (`n` is factor bits; pointwise word products fall back to
  Karatsuba):

  | n | ported serial | Karatsuba-maxQ2 | SSA | SSA / (n·log2 n) |
  |---:|---:|---:|---:|---:|
  | 256 | 0.46M | 0.19M | 0.43M | 210 |
  | 512 | 1.83M | 0.59M | 1.04M | 226 |
  | 1024 | 7.33M | 1.80M | 2.65M | 259 |
  | 2048 | 29.3M | 5.44M | 6.34M | 281 |
  | 4096 | 117M | 16.4M | 16.1M | 327 |
  | 8192 | 470M | 49.6M | 38.2M | 359 |

- **Reading the table:**
  - SSA overtakes Karatsuba only at about 4096-bit factors.
  - The pointwise word products dominate: about 88% of the total at n=512, where
    the model picks 32 words of 80 bits.
  - It misses a strict O(n log n) bar by a log log n factor; the strict bound
    comes from §1.1. Its role is a buildable prototype with explicit constants.
    It is not a small QUBO at RSA widths.

### 4.4 Toom-k as verification, without interpolation (out of class: Θ(n^1.465) for Toom-3)

- **The construction:**
  1. Guess the `2k−1` convolution coefficients.
  2. Check `c(x_j) = a(x_j)·b(x_j)` at `2k−1` small points (0, ±1, ±2, …, ∞).
     Evaluation is shift-add with small constants, so it is linear and maxQ2.
  3. Check `N = Σ c_i 2^{i·n/k}` with a carry chain.
- **What it saves:** interpolation and its exact divisions, the usual practical
  pain of Toom, disappear entirely.
- **Cost:** `V(n) = (2k−1)·V(n/k) + O(k n)`. Toom-3 has exponent 1.465. Karatsuba
  is the k=2 case.
- **Fit:** it slots into the same builder as 4.1.

### 4.5 Cheap constant-factor items

- **Fewer witnesses per maxQ2 product-adder.**
  - Today the cell uses 3 witnesses plus 2 outputs per partial product.
  - Witness minimality has never been checked. A 2-witness maxQ2 cell would cut
    about 20% from every schoolbook leaf.
  - It is an 8-variable exhaustive search.
- **The 7-product → 3-bit compressor.**
  - It uses 1.857 fresh variables per product at maxQ6 [X], against about 5 for
    the serial cell.
  - It was never assembled into a full multiplier.
  - A maxQ2 or maxQ4 version, if one exists, is the obvious leaf accelerator.
- **Unused low-coefficient cells:** `and_complemented_dual_q1` (maxQ 1) and the
  maxQ1 zero-field 4×2 cells are unused by every multiplier compiler. The first
  is the gate cell of the §1.1 compiler.

---

## 5. Goals that pulled effort away from the target

| effort | share of scripts (by name) | why it does not move the target |
|---|---:|---|
| Per-modulus leaves (`x*y≡k mod p`, p up to 83; powers of 3), catalog compaction and coefficient polishing | ~60–65% | The existing catalog covers 22 of the 234 primes needed at 2048-bit `N` and replaces only a few percent of flat CRT variables. A complete compact-leaf family would save about 61% in the dense model. Neither pays off until residue binding is cheap in the bounded, sparse setting. Prime-leaf maxQ grows with p (16 at p=47 → 626 at p=79). maxQ2 leaves exist only for primes ≤ 23. |
| Inverse leaves mod 2^r (Oct–Nov campaign) | large | Shared-decoder cores have 12, 15, 19, 23, 28, 35 and 42 variables at r=9..15; the growth law is not established. The quadratic fit `floor((r−3)²/4)+r+4` is for the older disjoint-port interface. Strict maxQ2 stops at r=11. Max degree grows from 7 at r=9 to 27 at r=15. Plateau since round 2328, and the last ~236 rounds are polishing and exclusions. Counts **exclude** binary adapter and interface costs (`linear_compiler_contract.txt`). |
| Möbius / unit-log mod 2^r | moderate | Möbius support grows superpolynomially [X to r=80]. Unit-log is stuck at r=9 (the 6 h Gurobi run is a timeout, not a proof). The binary↔log interface is as hard as multiplication itself. |
| Small-tile auxiliary minimisation (3×3 to q=3, 3×4 to q=6, 4×4 to q=14) | ~15% | Saving one auxiliary in a 3×3 tile changes nothing asymptotically, and those tiles have maxQ in the hundreds to 318k. |
| Exclusion machinery for restricted grammars (Farkas/RUP/SMT2 replays, 8.75M-cell scans, full regressions every round) | large | Each result is self-described as "not a global lower bound". |
| Campaign infrastructure (`launch_`, `admit_`, `closeout_`, receipts, forensics) | ~430 scripts | Pure overhead. |
| Asymptotic multiplication scaling (CRT, NTT, Karatsuba, serial, recurrence) | **~3–5%** | This is the actual target. |

**Diagnosis.**

- The objective drifted from *n-scaling of a multiplier* to *best constant for each
  fixed modulus*.
- That happened because the CRT construction made leaves look like the dominant
  cost, in variable count, in the dense setting.
- Once sparsity and maxQ2 are required, binding the factor bits to their residues
  is the bottleneck, in either direction (reconstruction or forward reduction).
  The current carry expansion of it is quadratic, but that is not a lower bound.
  Special-form moduli make forward reduction cheap, but only for large moduli, and
  the construction then becomes power-law (§4.2).
- Leaf work was therefore not wasted. It was a bet on cheap binding, which has
  never been measured in the bounded, sparse setting (§8, step 3).

---

## 6. Under-reported negative results (keep them; they prune the search)

**Proved or exhaustive:**

- Zero-auxiliary maxQ2 full adder: impossible.
- Zero-auxiliary product full adder: needs maxQ 10.
- XOR at maxQ2: needs 2 auxiliaries.
- A gate with no hidden variables must be a strict threshold function.
- Product-sum needs t−1 auxiliaries (t ≤ 6).
- Compressors `ab+de=s+2c` and the three-product version: no zero-auxiliary
  solution.
- p=23 maxQ2 with any of the canonical charts: infeasible.
- Raw Mahler carries as auxiliaries (r=5..8): LP-infeasible.

**Structural:**

- The current carry expansion of the CRT constants is Θ(n²) (17.8M incidences at
  4096 bits). This is a cost of that expansion, not a lower bound on residue
  binding.
- The product tree with linear nodes is still Θ(n log n).
- Per-column `O(log m)` state is disproved, so diagonal carry tiles are quadratic.

**Caveat:** a bug in `solve_modular_affine_weights`, fixed 2026-08-18, invalidated
some earlier dyadic *negative* results. Check that every negative cited in a draft
was produced after that date.

---

## 7. Hygiene and consistency issues

- **Version control.** `git ls-files compiler docs scripts research_results` lists
  4 files. Everything else in those directories is untracked:
  - all compiler modules;
  - all scripts;
  - all docs;
  - nearly all certificates.

  Commit (or at least back up) before anything else. The 13 MB tarballs and
  manifests could go to Git LFS or an archive.
- **`ready_to_use_formula.md` is stale.** It is missing the coefficient-two serial
  multiplier, its cells and ports, Karatsuba, and the universal maxQ2 symmetric
  gate. It still lists 3×3 ≤ 6 auxiliaries, but a 4-auxiliary certificate exists
  (`compiler/multiplication_qubo.py`).
- **Other stale docs.**
  - `docs/qubo_aware_circuit_minimization.md` says "3×3 five auxiliaries, max 312".
    The current result is 4 auxiliaries, max 268.
  - `maxq2_tournament/COMPACT_P23_FRONTIER.md` and `ROUND1_CONCLUSION.md` say there
    is no maxQ2 p=23 leaf. One now exists (15 variables, round 139).
- **Manuscript theorem.** `rsa_paper/main.tex:1084-1116` should use the
  Harvey–van der Hoeven circuit bound and the §1.1 compiler: O(n log n) variables,
  max|Q| = 1 and degree ≤ 6. It currently states Fürer's weaker bound and says the
  bounded, sparse O(n log n) case remains open.
- **Inconsistent formula.** The product-sum selector appears as
  `3L²+2L(c+d)+cd` in the JSON and as `2L²+(2c+2d−1)L+cd` in the doc. Both are
  valid, but they should be reconciled.
- **Stale ledger.** `campaign_ledger.json` was last updated 2026-10-26. The true
  state is in `round2576/turn_progress.*`.
- **No benchmark beyond 24 bits.**
  - `rsa_paper/generated_accepted_method_comparison.tex` compares five builders at
    24 bits on ideal Zephyr-12: Wallace, serial, Karatsuba and two CRT variants.
  - There is no such table from 64 to 2048 bits. `factoring_qubo_validation.md`
    covers only the legacy builders, and the 2048- and 4096-bit runs were never
    redone with sparse builders.
- **No QPU samples anywhere.** Only minor embeddings exist (Zephyr-12):
  - ported serial through 31-bit N;
  - CRT without the coefficient gate through 42 bits.
- **Unarchived campaigns.** These are listed as running in
  `multiplication_tiles/README.md` (2026-08-01) and have no recorded outcome:
  - 3×3 q=3;
  - 4×4 q=7;
  - 2×5 q=4;
  - 3×4 q=6;
  - the m=4, B=2 staircase.

---

## 8. Recommended program (ordered; each step has a stop rule)

Revised after review. The bar: O(n log n) or better, with bounded coefficients
and bounded degree together.

1. **Correct the theorem and preserve the baseline.**
   - Write up the §1.1 compiler and state the O(n log n), maxQ1, degree-6
     existence result. Correct `rsa_paper/main.tex:1084-1116`.
   - In every table, separate built results from projections ([M] rows).
   - Put a curated set of sources and certificates under version control or a
     backup.
   - Pause the compact campaign for the sparse objective.
2. **Measure one exact special-modulus transform level.**
   - Build one `Z/(2^K+1)` butterfly with the signed wrap fused into its carry
     equations, and one pointwise modular product.
   - Verify both exhaustively at tiny K and by witness energy at a realistic K.
   - Pointwise products are about 88% of the modelled cost at 1024-bit `N`, so
     measure them, not only the butterfly.
   - Stop rule: if the measured per-level cost puts a 1024-bit `N` above 1.5M
     variables, the model was optimistic. Keep SSA as a theorem prototype and
     stop building.
3. **One decisive CRT adapter benchmark.**
   - On one target, price the complete path from binary factor bits to leaf
     coordinates, including range constraints, copies and assembled coefficients.
   - Compare shared forward reduction with the existing reconstruction and
     carry-save rows on variables, couplers, coefficient bits and degree.
   - If binding still dominates, park larger leaf searches for the sparse
     objective.
   - If binding gets cheap, the catalog is ready to exploit. The dense model's
     compact-leaf column shows a 61% saving at 1024-bit `N`.
4. **One leaderboard with all three axes.**
   - Extend the 24-bit table to 2n ∈ {64, 128, 256, 512, 1024, 2048}. Columns:
     variables, couplers, largest coefficient in bits, max degree, and embedding
     where feasible.
   - A row counts toward the bar only if coefficients and degree are bounded.
5. **Long shot, research only: a uniform linear verifier.**
   - Use the free product `AB = Y`, or a fixed-`N` compiler that does not know
     the factors.
   - Work it on paper first, against the literature on the nondeterministic
     circuit complexity of multiplication. Do not run it as a catalog search.
   - The "next carry is quadratic on the parent chart" observation gives a
     bounded-*degree* recurrence, not a bounded-*size* one.
6. **Cheap side checks:**
   - the 2-witness maxQ2 product-adder search;
   - a symbolic proof of the K_{2^{t−2}+1} clique recursion;
   - moving the coefficient-two results into `ready_to_use_formula.md`.

**Parked under the bar:** maxQ2 Karatsuba (§4.1), Mersenne-CRT (§4.2) and Toom-k
(§4.4). All three are power-law in size. They matter only if the goal becomes the
smallest maxQ2 + sparse count at a fixed width, where the model puts Karatsuba and
Mersenne-CRT at 0.59M and 0.38M for a 1024-bit `N`.

---

## Appendix A: cost-model assumptions [M]

These are planning estimates, not constructions. Each must be confirmed by
building and verifying the QUBO.

- **Full adder:** maxQ2 with duplicated carry, 3 fresh variables per bit (s, t, u).
- **Schoolbook leaf:** `7n²`, the ported serial formula.
- **Karatsuba:**
  `K(n) = 2K(⌈n/2⌉) + K(⌈n/2⌉+1) + 15n`, which charges the two operand sums, two
  subtractions, assembly and fan-out ports. Fall back to schoolbook whenever that
  is cheaper.
  - With a 12–30n overhead the ratio to schoolbook is 0.23–0.29 at n=1024.
  - The measured maxQ7 Karatsuba at n=256 (172k–258k) brackets the model's 192k.
- **Mersenne-CRT** (fixed N):
  - Moduli are `2^p − 1` over a consecutive run of primes p < n, with Σp ≥ 2n+1.
  - Per modulus: fold A and B for `3·2(n−p)` variables. N's residue is free.
  - Leaf: `V(p)` for a general p×p product, plus `3p` to fold the product. The leaf
    recurses with a variable output; its fold costs `3(2n−p)` at that level.
  - The cheapest run of consecutive primes is selected.
- **SSA:**
  - Split into `L = 2^l` pieces.
  - `K ≥ 2m + l + 1`, rounded up to a multiple of L/2.
  - Three transforms (A, B, guessed C), each `(L/2)·l` butterflies at
    `2·3·(K+2)` variables.
  - L pointwise negacyclic products at `V(K) + 3(K+2)`, plus a carry chain.

The model scripts are `karat.py`, `mers2.py` and `ssa.py`, in this session's
scratchpad. The formulas above are enough to re-derive every number.

## Appendix B: principal sources consulted

- `ready_to_use_formula.md`
- `docs/fast_multiplication_qubo_recurrence.md`
- `docs/coefficient_two_serial_multiplier.md`
- `docs/practical_fast_path.md`
- `docs/compiler_research.md`
- `docs/crt_modular_leaf_paper_draft.md`
- `docs/fixed_modulus_qubo_research.md`
- `docs/bounded_symmetric_popcount_qubo.md`
- `rsa_paper/main.tex`, `rsa_paper/mobius.tex`
- `sat_qubo/data/README.md` and the `.txt` inventories
- `sat_qubo/block_multiplication_qubo.py`
- `compiler/crt_tree_multiplication_qubo.py`
- `compiler/ntt_multiplication_qubo.py`
- `compiler/rectangular_multiplication_circuit.py`
- `research_results/compact_campaign_20261001/` (`linear_compiler_contract.txt`,
  `round*/turn_progress.*`, `campaign_ledger.json`)
- `research_results/maxq2_tournament/`, `multiplication_tiles/`,
  `factoring_qubo_*`, `dwave_*`, `linear_leaf/`, `product_sum_carry_optimality.json`

Added in the 2026-11-18 revision:

- `rsa_paper/generated_accepted_method_comparison.tex`,
  `rsa_paper/annealer_friendly_factor_port_qubo.tex`
- `sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.txt`
- `sat_qubo/gadget_catalog.py` (`and_complemented_dual_q1`)
- `research_results/audit_20261117_field_neutral_copy_check.py` (the §1.1 check)
- D. Harvey and J. van der Hoeven, "Integer multiplication in time O(n log n)",
  *Annals of Mathematics* 193 (2021). The authors state that the main results
  also hold in the Boolean circuit model.
  <https://www.texmacs.org/joris/nlogn/nlogn.pdf>
- M. Braverman and Z. He, "The Multiple Unicast Conjecture is False",
  arXiv:2610.10108 (October 2026; not peer reviewed).
  <https://arxiv.org/abs/2610.10108>
