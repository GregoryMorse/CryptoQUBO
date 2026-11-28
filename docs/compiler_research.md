# CryptoQUBO

[![DOI](https://img.shields.io/badge/DOI-10.48550%2FarXiv.2409.07501-blue)](https://doi.org/10.48550/arXiv.2409.07501)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

Official code supplement for the paper:

> **A compact QUBO encoding of computational logic formulae demonstrated on cryptography constructions**  
> Gregory Morse, Tamás Kozsik, Oskar Mencer, Peter Rakyta  
> arXiv:2409.07501 [cs.CR] — https://doi.org/10.48550/arXiv.2409.07501

## Description

CryptoQUBO provides example QUBO instances and a validation script for cryptography constructions including AES-128/192/256, MD5, SHA1, and SHA-256. The instances leverage the compact encoding techniques introduced in [arXiv:2409.07501](https://arxiv.org/abs/2409.07501), achieving both small QUBO size and low coefficient magnitudes. For each algorithm, the QUBO instances are reduced by thousands of logical variables compared to previously published results — in the particular case of AES-256, a reduction of more than 8× in variable count was achieved.

The AES instances encode the message `"e=mc^2"` with an encryption/decryption key shown in the first line of each individual QUBO file. For the hash function instances, the 6-character password `"e=mc^2"` was used in all examples, with the original message shown in the first line of each QUBO file.

## Related Work

The compact encoding builds upon ILP-based QUBO construction methods developed in the earlier paper:

> **On Optimal QUBO Encoding of Boolean Logic, (Max-)3-SAT and (Max-)k-SAT with Integer Programming**  
> Gregory Morse, Tamás Kozsik  
> ICACS '23: Proceedings of the 7th International Conference on Algorithms, Computing and Systems, pp. 145–153, ACM, 2024  
> https://doi.org/10.1145/3631908.3631929

The code for that paper is available at: https://github.com/GregoryMorse/ILPSatQubo

## Repository Contents

| File/Folder | Description |
|---|---|
| `sat_qubo/` | Python package containing the QUBO generation code (see module table below) |
| `logic_crypto.py` | Validates reference QUBO instances, regenerates AES/hash QUBOs, compares outputs, and builds a reviewer artifact ZIP |
| `QuboTests/` | Example `.qubo` instance files and `.sol` solution files for AES-128/192/256, MD5, SHA1, and SHA-256 |
| `README_Artifact.md` | Reviewer-focused instructions for installing dependencies, validating references, regenerating QUBOs, and packaging the artifact |

The `QuboTests/` folder contains both standard and `smallcoeffs` variants for the hash function instances (MD5, SHA1, SHA-256). The `smallcoeffs` variants demonstrate the low-coefficient-magnitude encodings discussed in the paper.

### `sat_qubo/` package modules

| Module | Contents |
|---|---|
| `bool_exp` | `BoolExp` class — symbolic boolean expression representation and manipulation |
| `cnf_tools` | CNF/SAT utilities: WFF-to-CNF (Tseitin), SAT preprocessing (unit propagation, BVE, etc.), arithmetic CNF (adder, multiplier, Montgomery), SAT solver wrappers (`do_pysat`, `do_pycryptosat`, `do_ortoolscpsat`) |
| `qubo_encoding` | Core ILP/IQP QUBO encoding engines (`ilp_ideal_qubo_encoding`, `iqp_ideal_qubo_encoding_allsubs`, `find_ideal_qubo_encoding_allsubs_tree`), ternary QUBO lookup-table generation, linear-algebra closed-form solvers |
| `atom_qubo` | Relation-agnostic constructive SAT engine over exact nonnegative integer atoms; returns QUBO coefficients and auxiliary Boolean functions without LP/ILP coefficient synthesis |
| `lazy_atom_qubo` | Memory-compact lazy SAT construction over local atoms and certified global potentials; demonstrated end-to-end at 16 semantic variables |
| `potential_qubo` | Automatic stationary-transition discovery from truth tables, telescoping potential synthesis by continuous path-cut LP, exact rational certification, and global tile assembly |
| `layered_potential_qubo` | Phase-specific state inference, causal boundary partitions, and automatic state-bit refinement for nonstationary layouts |
| `global_exposure_qubo` | Continuous fixed-witness row generation with rational reconstruction and exhaustive exact verification |
| `scalable_exposure_qubo` | Lazy fixed-witness multiplication exposure with persistent QUBO separators and bounded-memory exhaustive integer verification |
| `refinement_cegar_qubo` | SAT/Farkas discovery of unrestricted or sparse-patch auxiliary Boolean functions, with exact IIS-supported theory clauses |
| `bool_qubo` | Composable multiplication carry interfaces and SAT/Farkas synthesis of shared nonlinear carry-state codes and quadratic transition tiles |
| `multiplication_qubo` | Solver-free exact unsigned schoolbook multiplication (`r*s-1` auxiliaries), 2-by-k multiplication (`2*k-3` carry auxiliaries), and five-auxiliary 3-by-3 learned-codebook certificate |
| `multiplication_window_qubo` | Exact carry-aware multiplication windows and the five-state low-three-bit stream obtained from GF(2) kernel `011101` |
| `product_sum_qubo` | Solver-free exact `sum(a_r*b_r) == Y` selector with `t-1` auxiliaries and coefficient-free small-width optimality checks |
| `range_qubo` | Solver-free binary ranges: cutoff-bit formulas, nested endpoint comparators with shared labels, consecutive products, and canonical dyadic prefixes |
| `trade_qubo` | Coefficient-free octahedral-trade lower bounds and auxiliary-function generation for arbitrary Boolean predicates |
| `modular_qubo` | Direct linear-congruence, one-hot, and prime exponent-coordinate QUBOs; affine inverse-cube factorization; paired residue-basis search; existential-codebook verification |
| `modular_cache` | Versioned JSON loader/writer for verified fixed-product and modular-square certificates |
| `ksat_qubo` | k-SAT → QUBO pipeline (`max_ksat_to_qubo`, `max_three_sat_to_qubo`), random k-SAT benchmarks, QBSolv interface, DIMACS/QUBO file I/O |
| `aes_qubo` | GF(2²)/GF(2⁴)/GF(2⁸) field arithmetic, AES round functions, AES key schedule, AES QUBO generator (`get_aes_qubo`, `aes_qubo`), circuit/LUT minimization (`circuit_min`, `xag_min`) |
| `hash_qubo` | MD5, SHA-1, SHA-256 implementations and QUBO generators (`md5_cnf`, `sha1_cnf`, `sha256_cnf`, `get_hash_instance_qubo`) |
| `factoring_qubo` | Integer multiplication QUBO (grade-school and Karatsuba), CRT-based factoring QUBO (`get_crt_factoring_qubo`, `get_crt_factoring_qubo_sqr`), Montgomery reduction, Barrett reduction |
| `lad_classifier` | `QUBOLADClassifier` — QUBO-based Logical Analysis of Data classifier; `smt_to_sat` SMT-to-SAT bridge |

## Installation

```
git clone https://github.com/GregoryMorse/CryptoQUBO.git
cd CryptoQUBO
pip install -e .
```

Optional solver stacks are declared as extras in `pyproject.toml`:

```
pip install -e ".[sat]"     # python-sat, pycosat, OR-Tools
pip install -e ".[ilp]"     # Z3, PuLP, docplex
pip install -e ".[gurobi]"  # Gurobi Python bindings
pip install -e ".[dwave]"   # D-Wave/minor-embedding tooling
pip install -e ".[all]"     # everything above
```

## Usage

Run the validation script to verify all included QUBO instances against their known solutions:

```
python logic_crypto.py validate
```

Regenerate the AES and hash QUBO instances into a separate output directory:

```
python logic_crypto.py generate --kind all --out-dir generated_qubos
```

Build the compact journal-review artifact ZIP:

```
python logic_crypto.py package-artifact --zip-path anonymous-qubo-artifact.zip
```

To omit the checked-in `QuboTests/` corpus and submit a source-only artifact
that regenerates instances before validation:

```
python logic_crypto.py package-artifact --zip-path anonymous-qubo-artifact-compact.zip --no-reference
```

See `README_Artifact.md` for the exact reviewer workflow and dependency notes.

To use the QUBO generation code directly, import from the `sat_qubo` package:

```python
from sat_qubo.ksat_qubo import max_ksat_to_qubo, random_k_sat
from sat_qubo.qubo_encoding import ilp_ideal_qubo_encoding
from sat_qubo.bool_qubo import make_multiplication_carry_interface_relation
from compiler.multiplication_qubo import (
    three_by_three_four_aux_qubo,
    three_by_four_composed_qubo,
    three_by_four_eight_aux_qubo,
    three_by_four_seven_aux_qubo,
    two_by_k_carry_qubo,
)
from sat_qubo.aes_qubo import aes_qubo
from sat_qubo.hash_qubo import get_hash_instance_qubo
```

### Multiplication carry-tile synthesis

The proved 2-by-k construction does not need a solver:

```python
from compiler.multiplication_qubo import two_by_k_carry_qubo

encoding = two_by_k_carry_qubo(8)
assert encoding.nsubs == 13                 # 2*k - 3
coefficients = encoding.coefficients        # qubo_encoding coefficient order
carry_truth_tables = encoding.substitutions # zero-energy auxiliary witnesses
```

It sums one fixed eight-variable transition tile over the multiplier columns.
A finite carry-potential certificate proves the construction for every
`k >= 2`; `verify_two_by_k_tile_certificate()` checks that certificate without
SAT, LP, or MILP.  The `2*k-3` count is a constructive upper bound, not a
minimality claim for every width.

That distinction is now strict across three consecutive widths.  Exact
SAT/Farkas codebook searches give 2-by-3, 2-by-4, and 2-by-5 constructions
with 2, 3, and 5 auxiliaries, versus generic counts 3, 5, and 7.  Their
lexicographic `(auxiliaries, max coefficient, nonzeros)` metrics are
`(2,63,68)`, `(3,185,103)`, and `(5,4067,144)`.  Every solver result was
rationally reconstructed and independently checked over its complete lifted
cube (`2**12`, `2**15`, and `2**19` rows).  The checked-in
`two_by_three_two_aux_qubo()`, `two_by_four_three_aux_qubo()`, and
`two_by_five_five_aux_qubo()` constructors are solver-free at use time.

The first two counts fit the candidate recurrence `q(2,M)<=M-1`; the active
2-by-5/four-auxiliary search is its first unresolved prediction.  The older
four-auxiliary 2-by-4 certificate remains useful when coefficient magnitude
is more important than one variable: it has maximum coefficient 28 rather
than 185.

The fixed 3-by-3 certificate is also solver-free at use time:

```python
from compiler.multiplication_qubo import three_by_three_four_aux_qubo

encoding = three_by_three_four_aux_qubo()
assert (encoding.n, encoding.nsubs) == (12, 4)
```

Alternating latent-codebook search first produced several independent five-bit
witness families, then compressed one to four bits by minimum-energy
relabeling. Fixed-witness row generation exactified the result, and exhaustive
checking covers all `2**16` lifted assignments. The selected certificate has
maximum coefficient 268 and 119 nonzero coefficients. It is the exact
`a=7,b=2` sparse shear of coordinates zero and two; the prior exposure had
maximum coefficient 280 and 121 nonzero coefficients. The five- and
six-auxiliary constructions remain available for comparison. The rigorous
minimum is now between three and four auxiliaries.

The learned core can also be extended constructively by one multiplier bit:

```python
from compiler.multiplication_qubo import three_by_four_composed_qubo

encoding = three_by_four_composed_qubo()
assert (encoding.n, encoding.nsubs) == (14, 9)
```

The construction aliases the low three product bits, retains the high three
bits of the 3x3 subproduct, and incorporates the fourth multiplier bit with
three exact `L+c*d=0` atoms and two carry wires. It has maximum coefficient
283 and improves the previous ten-auxiliary weighted-window construction.

Nonlinear quotient search subsequently compressed that nine-bit witness to
eight auxiliaries. The exact certificate changes 15 of 128 labels after
deleting the first extension carry and passes the complete `2**22` lifted
cube. It is exposed as `three_by_four_eight_aux_qubo()`. Its present maximum
coefficient is 13,130, so coefficient polishing remains separate follow-up
work; auxiliary count has lexicographic priority.

A second nonlinear quotient has now reached seven auxiliaries. Two independent
seven-bit codebooks were exactified on the full `2**21` lifted cube, despite
every fixed coordinate deletion being infeasible. The selected solver-free
API is `three_by_four_seven_aux_qubo()`. Its current maximum coefficient is
318,412, and coefficient polishing remains deliberately behind discovery of
the auxiliary frontier.

One symbolic coordinate is exactly stable across the 3x3 four-auxiliary and
both 3x4 learned certificates:
`b1 & majority(a0, ~a1, ~b0)`. It is therefore a candidate element of a
width-independent multiplication state basis rather than a search artifact.

An ensemble audit now compares both independently exactified seven-coordinate
3x4 certificates, both operand orientations, and every zero-energy auxiliary
label rather than only the stored witness.  In the consistent low-boundary
orientation, all certificates intrinsically determine the same three-state
partition: the majority coordinate above, split once more at the singleton
event `(a,b)=(5,3)`.  No zero label mixes those three states, including the
small degenerate fibers.  Arbitrary affine-coordinate comparison had hidden
this nonlinear common information.

Sparse-shear exactification then found a strictly better q=4 certificate.
XORing the event `(a,b)=(7,2)` into coordinates zero and two changes only one
of 64 valid labels, reduces their ANF degrees from six to five, and exactifies
with maximum coefficient 268 and 119 nonzeros (previously 280 and 121).  The
catalog therefore uses the sheared exposure.  Other singleton shears also
exactify at q=4, demonstrating genuine local gauge flexibility.  Frozen
analogous shears of the q=7 certificates are mostly infeasible, so the
width transition cannot be a literal repeated minterm.  A server campaign now
applies eight sparse events before q7-to-q6 projection and permits unrestricted
label repair; this tests a moving boundary-puncture family rather than a fixed
coordinate deletion.

There is now also a solver-free streaming decomposition. Starting from the
six-state mined low-three-column atom, an exhaustive audit of all 63 rank-five
GF(2) quotients found exact kernel direction `011101`. It eliminates the high
carry and XORs it into three witnesses, giving
`low_three_column_streaming_tile()` with state
`(carry0, a0b1^carry1, a0b2^carry1, a1b1, a2b0^carry1)`. The checked-in QUBO
has five state variables, maximum coefficient 42, and 80 nonzero
coefficients. Exhaustive verification covers all `2**14` lifted assignments
with a unique state for every operand pair. If a downstream
4x4 continuation costs `t` variables, the complete multiplier costs `5+t`,
making this a concrete reusable state formula rather than a monolithic solve.
`low_three_column_state_exposing_tile()` presents the identical zero set with
the five coordinates typed as circuit outputs rather than local auxiliaries,
so downstream tiles can couple to them without duplicating variables.
The eliminated `carry1` equals the all-ones monomial
`a0*a1*a2*b0*b1*b2`; consequently the XOR coordinates are ordinary product
witnesses punctured only at `7*7`. The initial coefficient table's sole
degenerate label at `2*4` is removed by the nonnegative unit implication
`q2*(1-a0)`, without another variable or a larger maximum coefficient. This
identifies rare extreme-carry indicators and their redundant product witnesses
as a systematic quotient family to test in wider windows.
The five-state core cannot complete the 4x4 high continuation with zero fresh
variables even when every state coordinate is available, so its focused
one-variable frontier targets six internal variables. The superseded
six-state decomposition was also audited over every state subset; its compact
negative certificate remains in the research results for provenance.
Each of the five high product bits is separately infeasible without a fresh
variable, and all 20 fixed one-bit carry/threshold/partial-product witnesses
are infeasible for the joint continuation. Thus a six-variable 4x4 encoding
must learn a nonlinear shared continuation coordinate; a two-coordinate,
seven-variable search runs as the constructive fallback.
All 190 pairs among the 20 ordinary structural candidates are also exactly
infeasible. The seven-variable frontier therefore tests transferred 3x4
learned states and unrestricted nonlinear codebooks rather than more carry
pairs. All 91 pairs drawn solely from the 14 transferred 3x4 coordinates are
now also exactly infeasible. The remaining fixed-pair audit crosses one
structural coordinate with one transferred coordinate. That audit has now
also closed all 280 mixed pairs as infeasible. Thus every one of the
`C(34,2)=561` fixed pairs in the combined library is excluded; in parallel,
the unrestricted search is learning a genuinely new two-bit continuation
basis.

For rectangular multiplication, the current data motivate—but do not prove—
a subquadratic auxiliary hypothesis. If `m=min(r,s)` and `M=max(r,s)`, the
diagonal carry magnitude has only `O(m)` possible levels, or `O(log m)` bits
of information per product column. Successful learned states can fold
partial-product witnesses into that carry state, as the low-three-column
quotient demonstrates. The resulting research target is
`q(r,s)=O(M*log2(m))` plus boundary terms. The exact facts are more modest:
the proved `2*s-3` family is only an upper bound, `3 <= q(3,3) <= 4`, and
`q(3,4) <= 7`. In particular, `floor(M*log2(m))` predicts 4 and 6 for the
last two cases. A dedicated six-bit 3x4 campaign now starts from an injective
perfect-hash repair of the seven-bit codebook: dropping its first coordinate
creates only four collisions among 41 states, and the seed moves only those
four states into unused six-bit labels. Closing either this six-variable 3x4
frontier or the six/seven-variable 4x4 continuation frontier is the first
meaningful test rather than evidence already established.

These counts concern the complete multiplication graph. Substituting the
bits of a fixed `N` turns it immediately into a factoring QUBO with no extra
variables, but the minimum for `x*y=N` depends on `N` and can be strictly
smaller. Accordingly, a width-only asymptotic conjecture describes a uniform
construction or the worst fixed-`N` case, not every individual integer.

For this compression campaign, `stable_separation=True` delays every latent
relabel until all lifted-row lower bounds are satisfied by the current LP.
This prevents a partially separated response field from destroying a useful
codebook; the legacy fast behavior remains the default for existing callers.

The asymptotic investigation now uses a diagonal carry recurrence rather than
monolithic multiplier truth tables. For a column containing `m` partial
products, the numeric carry has only `m` values and
`ceil(log2(m))` bits. Exact local certificates have been found for
`m=1,2,3,4` with 0, 1, 2, and 3 local witnesses and maximum coefficients
3, 10, 34, and 36.
`diagonal_multiplier_tile(r,s)` composes these certificates for every
rectangle with `min(r,s)<=4` without a solver.

There is also a rigorous obstruction that focuses the next step. At
`carry_in=0`, the local transition restricts to the complete product-sum
graph. Existing exact trade cliques therefore force local auxiliary counts
of at least 3, 4, and 5 for `m=4,5,6`; the `m=4` three-witness construction
matches its lower bound. Consequently independent per-column tiles remain
`Theta(m*M)`. The active construction fuses adjacent columns so this fixed
product-sum cost can be amortized over a window. For two full `m=4` columns,
the decomposed cost is eight internal bits: three local witnesses, two bits
of internal carry, and three more local witnesses. A stronger whole-window
balance absorbs one of the eight partial products, witnesses the other seven,
and removes the internal carry entirely. Hence `q(4,2)<=7` has a solver-free
certificate. Direct jumps to four/three states did not close; the active
staircase begins at the exact seven-product codebook and tests all 28 ways to
choose its absorbed product and delete one of its seven coordinates, producing
six-coordinate seeds.

More generally, let `q(m,B)` be the internal width of an exact `B`-column
window. Tiling a rectangle costs approximately
`ceil((M+m)/B)*q(m,B) + O((M/B)*log(m))`. It is therefore enough to construct
a growing-width family with `q(m,B)=O(B*log(m))`; the disproved premise
`q(m,1)=O(log(m))` is unnecessary. This block recurrence is now the precise
solver-free generalization target.

A separate construction now closes the *asymptotic upper-bound* question.
`rectangular_multiplier_circuit` proves and implements
`Q(M,m) <= ceil(M/m) Q(m,m) + O(M)` by stitching adjacent two-limb block
products. Harvey--van der Hoeven's `O(m log m)` multiplication result applies
in the Boolean-circuit model, and the generalized-gate compiler maps a
bounded-degree circuit to an exact sparse QUBO with constant overhead. Thus a
rigorous solver-free `O(M log m)` family exists. This does not close the
practical problem: the asymptotically optimal square engine has galactic
constants. The simpler QUBO-specific NTT route, its coefficient/coupler
tradeoff, the executable rectangular composer, and the new common-factor
selector identity are detailed in `docs/fast_multiplication_qubo_recurrence.md`.

An asymptotic claim must be stated carefully. Quasilinear integer
multiplication algorithms and near-quasilinear bounded-fanin multiplication
circuits already exist, so merely compiling a fast circuit gate by gate is
not the intended novelty. The potentially new result is a practical direct
QUBO/window construction with small constants and coefficients. Likewise an
exact projected zero set immediately gives a correct binary MILP/IQP extended
formulation, but it does not by itself prove an ideal LP relaxation or better
branch-and-bound behavior than McCormick. Those polyhedral properties must be
measured or proved separately.

Hierarchical exposure also supports a ternary care set. A row can be required
zero, required positive, or left as an interface don't-care while global
nonnegativity is retained. This is important when an earlier exact tile has
already excluded part of a downstream macro's input space: the downstream
QUBO need not waste expressive power classifying unreachable states. Both
`synthesize_fixed_witness_qubo()` and `search_alternating_relation_qubo()`
accept `care_mask=` for this purpose.

There is also a solver-free baseline for every unsigned rectangular
multiplier:

```python
from compiler.multiplication_qubo import schoolbook_multiplication_qubo

encoding = schoolbook_multiplication_qubo(4, 4)
assert (encoding.n, encoding.nsubs) == (16, 15)
```

It shares the least-significant partial product with the least-significant
output bit and introduces one witness for every other partial product, hence
`r*s-1` auxiliaries.  The QUBO is an exact sum of a squared arithmetic identity
and nonnegative AND penalties; this is an upper bound, not a minimality claim.

`compiler.scalable_exposure_qubo` tests proposed smaller witness families
without constructing the full lifted truth table.  A continuous coefficient
master receives rows lazily from persistent binary-QUBO separators.  Gurobi is
only a discovery oracle: a candidate is accepted only after exact integer
evaluation of all lifted assignments by a bounded-memory meet-in-the-middle
verifier.

For a fixed-width multiplicand, multiplication is represented as the finite
block transition

```text
A*B_block + carry_in = Y_block + 2**block_bits*carry_out.
```

`make_multiplication_carry_interface_relation(r, b)` returns this Boolean
relation in the layout `A, B_block, Y_block, state_in, state_out`.  Ordinary
binary carry values are the default, while a complete
`state_encoding[(A, carry)] = code` mapping can select a nonlinear encoding
shared by every multiplier block.

`scripts/search_multiplication_carry_tile.py` jointly searches the state code
and one ideal quadratic tile.  SAT chooses an injective code for each fixed
`A`; Gurobi checks the complete tile cube.  An infeasible LP yields a Farkas
ray whose active 0/1 moment system is reconstructed over exact rational
arithmetic.  The resulting SAT lemma is expressed over row-legality predicates:
some zero row in the certificate must become false or some positive-margin row
must become legal.  This excludes a complete infeasible status pattern rather
than only one state-code permutation.

```bash
python scripts/search_multiplication_carry_tile.py 3 \
  --block-bits 1 --timeout 300 \
  --checkpoint tile-r3-b1.json
```

Checkpoints are resumable and contain the exact certified status conflicts.
Global state-code complements and bit permutations are canonicalized.

### Fixed-modulus QUBOs

`sat_qubo.modular_qubo` separates the directly generatable linear congruence
from compact modular multiplication:

```python
from sat_qubo.modular_qubo import direct_linear_congruence_qubo

# A = x0 + 2*x1 + ... + 128*x7; enforce A % 13 == 5.
encoding = direct_linear_congruence_qubo(
    [1 << index for index in range(8)], 13, 5
)
```

For an odd prime and nonzero fixed target, multiplicative-exponent coordinates
give a closed-form zero-auxiliary QUBO:

```python
from sat_qubo.modular_qubo import (
    direct_prime_exponent_modular_multiplication_qubo,
)

encoding = direct_prime_exponent_modular_multiplication_qubo(4093, 1234)
assert encoding.verify() == (True, "verified")
```

It uses the information-theoretic minimum `ceil(log2(p-1))` bits per operand
and the square `(E_left-E_right)**2`.  These words decode through powers of a
primitive root; they are not affine subset-sum residue radices and therefore
are not yet a drop-in replacement for `get_crt_factoring_qubo`.

A universal solver-free bridge to ordinary affine residue bits is also
available as an explicit baseline:

```python
from sat_qubo.modular_qubo import (
    direct_prime_exponent_interface_product_qubo,
    limited_residue_basis,
)

radix = limited_residue_basis(43)
interface = direct_prime_exponent_interface_product_qubo(
    43, 1, radix, radix
)
assert interface.verify_semantic_witnesses() == (True, "verified")
```

It compiles conditional modular exponentiation into residual squares and
Rosenberg gates, using `O(log**2 p)` auxiliaries.  This closes the interface
logically but is a correctness baseline, not a competitor to the compact
zero/constant-auxiliary codebook certificates.

Prime-power affine radices have a direct Hensel recurrence, and the top
nonzero gcd class has a complete solver-free QUBO:

```python
from sat_qubo.modular_qubo import (
    direct_prime_power_top_gcd_product_qubo,
    prime_power_hensel_radix,
    prime_power_place_radix,
)

radix = prime_power_hensel_radix(3, 4)
problem, encoding = direct_prime_power_top_gcd_product_qubo(3, 4)
assert problem.modulus == 81 and problem.target == 27
assert len(problem.left_basis) == 8
assert encoding.nsubs == 0

# Compact catalog-style candidates are products of small digit atoms.  The
# low place may be redundant, so different places need not use the same atom.
assert prime_power_place_radix(
    7, ((1, 1, 2, 3), (1, 2, 3))
) == (1, 1, 2, 3, 7, 14, 21)
assert prime_power_place_radix(
    5, ((1, 1, 2),) * 3
) == (1, 1, 2, 5, 5, 10, 25, 25, 50)
```

The direct construction uses `e*(p-1)` nonzero-symbol digit bits per operand.
For `p=2` it becomes an ordinary binary QUBO for target `2**(e-1)`, valid at
arbitrary exponent with coefficients only `{-1,0,2}`.  This does not solve
the other prime-power gcd classes; it isolates the Hensel class for which no
carry state is needed.

The place-product helper is a radix constructor, not a QUBO-existence
theorem.  It reduces prime-power radix discovery from arbitrary weights
modulo `p**e` to small digit atoms modulo `p` and an allocation of redundant
bits among the places.  Exact coefficient feasibility must still be checked.
Unit multiplication is the difficult case: the canonical one-hot place
radix is infeasible as a zero-auxiliary quadratic codebook at `9`, `27`, and
`81`, even with unbounded coefficients.  Conversely, the top valuation class
collapses to one leading-digit equation, which is why its direct theorem is
so much easier.

Unit scaling removes another apparent search dimension.  For a fixed
`p**e`, it is enough to search one representative `p**v` for each valuation
`v=0,...,e-1`; multiplying one operand radix by a unit retargets every other
member of that gcd class.  Thus a focused prime-power campaign has only `e`
semantic target classes.  The class `v=e-1` is already solved by the direct
construction above, while `v=0` is the CRT-relevant unit frontier.

Odd-target multiplication modulo powers of two has a direct affine-radix
construction through 30 bits:

```python
from sat_qubo.modular_qubo import direct_power_of_two_unit_product_qubo

problem, encoding = direct_power_of_two_unit_product_qubo(12, target=123)
assert problem.modulus == 4096
assert encoding.n == 43
assert encoding.nsubs == 0
```

For exponents 9 through 12, modular Möbius differences generate the inverse
polynomial.  Exact majority substitutions and a 2-adically triangular radix
at 12 bits compress compatible terms before the remaining quadratic and cubic
monomials become expanded-radix coordinates.  Generation uses no SAT, LP, or
MILP, coefficients have maximum magnitude five, and multiplying the right
radix by any odd target reuses the same QUBO.

Through exponent 30, every higher-degree inverse monomial factors into two
lower-degree nonzero radix coordinates.  The resulting degree-ordered AND DAG
still uses zero conventional auxiliaries and coefficients of magnitude at
most three.  A sparse valuation-pruned Möbius transform avoids enumerating the
full inverse truth table.  At `2**30` it has 1,139 left radix bits and 30 right
bits.  This is a verified scalable construction, although not yet a
linear-size one.

The same valuation-pruned inverse idea gives a first odd-prime-power unit
family for `3**r`:

```python
from sat_qubo.modular_qubo import direct_power_of_three_unit_product_qubo

problem, encoding = direct_power_of_three_unit_product_qubo(8, target=17)
assert problem.modulus == 6561
assert (len(problem.left_basis), len(problem.right_basis)) == (128, 16)
assert encoding.nsubs == 0
```

Each ternary place uses two equal-weight Boolean bits.  Fixing one low digit
to one makes every free word a unit; exact Möbius coefficients of inversion
become expanded left-radix coordinates and a factor-closed Rosenberg DAG
exposes them.  The API supports exponents 2 through 12 without SAT, LP, or
MILP and has maximum QUBO coefficient three.  It is a rigorous baseline, not
yet a variable-count improvement over the compact prime CRT certificates.

For fixed-`N` factoring, only unit certificates are practically required:
choose CRT prime powers coprime to `N`, then retarget their target-one QUBOs by
unit scaling.  A nonunit residue means `gcd(N,p**e)` has already exposed `p`
as a factor before QUBO construction.

For the affine-radix CRT model, the research API includes joint affine
inverse-cube generation and exact cyclic-histogram factorization, plus the
older existential representative search.  A continuous alternating-codebook
search has also produced exact zero-auxiliary target-unit certificates at
prime 47 (14 variables) and prime 53 (16 variables).  The latter uses the
expanded radix `(1,1,1,2,4,8,16,20)`: the extra coordinate supplies duplicate
residue representatives and replaces a conventional auxiliary.  Every stored
success is exactified and exhaustively verified; a timeout is not a lower
bound.  See
`docs/fixed_modulus_qubo_research.md` for the exact results and interface
boundary.

## Redundant-radix ordinary multiplication

### Bounded odd factors with a compile-time product code

`ExistentialBandRadixMultiplicationProblem` models every multiplication in
two affine arithmetic bands.  `odd_exact_width_basis` constructs the common
factoring specialization, in which fixed endpoint bits are absorbed into an
offset and the remaining even weights represent exactly every odd factor in
the promised width.  This is target-uniform: the solver sees the whole band,
not the factors of one semiprime.

Product-radix redundancy is free after compilation if its selected word is a
function only of the product.  The direct joint MILP now supports
`--output-code-policy`; choosing a minimum-Hamming code for each product
found the complete four-bit relation

```
P = 9 + (2,2,2).u
Q = 9 + (2,4).v
Z = (1,1,2,4,8,16,32,64,127).z
```

with no conventional auxiliaries.  Fixing the code for `N=143` and applying
`specialize_fixed_output_qubo` leaves five variables.  Exact integer
fixed-codebook recovery establishes a primitive universal bound of 9 (bound
8 is infeasible for the same codebook); the specialized QUBO has ten
couplers, `max|J|=6`, and `max|h|=14`.  The complete Wallace instance has 44
variables and 137 couplers with `(max|J|,max|h|)=(4,9)`.  This is a genuine
small-width compactness result, not yet a recurrence or a large-width claim.

The existential residue-codebook machinery now also models ordinary bounded
integer multiplication with independent subset-sum radices for both operands
and the output.  This exposes a search space that binary multiplication hides:
an extra visible radix coordinate may replace several unconstrained auxiliary
labels while preserving the integer semantics.

For 3-by-3 multiplication the binary reference uses 12 visible variables and
the best checked-in complete QUBO uses four auxiliaries, for 16 total.  The
first radix frontier therefore restricts itself to 13- and 14-visible-variable
families with zero auxiliaries, plus a small one-auxiliary control frontier.
Every reported construction is still globally nonnegative and separates all
invalid raw rows; a partial core only relaxes zero coverage of omitted valid
semantic products.

The most informative exact core uses

```
left = right = (1, 1, 2, 3)
output = (1, 2, 4, 6, 12, 24)
```

and requires zero energy only on the 16 products lying on `x=y` or `x+y=7`.
With no auxiliaries, one CEGAR iteration finds an integer QUBO that
automatically has zero witnesses for 27 of the 64 products.  Its maximum
coefficient is 48 and 94 of 106 coefficients are nonzero.  Reducing the radix
freedom weakens both closure and coefficient quality:

| input radices | visible variables | required fibers | automatic closure | max coefficient | nonzeros |
|---|---:|---:|---:|---:|---:|
| `(1,1,2,3)` / `(1,1,2,3)` | 14 | 16 | 27 | 48 | 94 |
| `(1,1,2,3)` / binary | 13 | 16 | 22 | 540 | 88 |
| binary / binary | 13 | 16 | 20 | 2,756 | 90 |

This is not yet a complete multiplier certificate.  It is evidence that the
useful pattern is nonlocal: low-value quadrants and stripes close only their
required fibers, while the diagonal/anti-diagonal interpolation geometry
closes additional products.  Adaptive searches now preserve the lifted radix
witnesses and add uncovered fibers in energy-gap order.  The exact seeds and
logs are in
`research_results/multiplication_tiles/radix_mul3x3_core16_20260801`, with
reproducible runners in `scripts/run_remote_radix_mul3x3_core16.sh` and
`scripts/grow_radix_multiplication_semantic_core.py`.

The radix geometry has a direct width lift.  For operands in
`0..2**n-1`, split the top binary input weight as

```
(1, 2, ..., 2**(n-2), 2**(n-1))
    -> (1, 1, 2, ..., 2**(n-2), 2**(n-1)-1)
```

and use the `2*n`-coordinate product radix

```
(1,2,...,2**(n-1),
 (2**n-2), 2*(2**n-2), ..., 2**(n-1)*(2**n-2)).
```

Its weights sum exactly to `(2**n-1)**2` and remain gap-free.  At `n=4`
this predicts input `(1,1,2,4,7)` and output
`(1,2,4,8,14,28,56,112)`.  The first exact zero-auxiliary experiment uses
17 visible variables, requires only the 16 products `x=y`, and automatically
closes 18 of all 256 multiplication fibers in one CEGAR iteration.  The
maximum coefficient of this unpolished partial certificate is 65,004.  This
proves that the radix/closure mechanism transfers to 4-by-4, but it does not
yet prove a complete 17-variable multiplier.  Exact growth records live in
`research_results/multiplication_tiles/radix_mul4x4_small_cores_20260801`.
The first two energy-gap extensions also solved in one iteration each and
advanced the same zero-auxiliary construction to 22 verified fibers.  The
completed growth chain subsequently reached **46 of 256** verified fibers.
Adding `(4,7,28)` as the 47th required fiber timed out after producing six
exact Farkas conflicts; every one contains `(4,7)`.  Thus 46 is a certified
partial closure, not a complete multiplier or a lower bound at 47.

There is now a second, data-driven lift.  Ranking tight radices by the sum of
the logarithms of their semantic witness-domain sizes retrospectively ranks
the successful 3-by-3 factor and product bases first.  At 4-by-4 it ranks

```
factor = (1,1,2,4,7)
output = (1,2,4,8,15,30,60,105)
```

first among the enumerated tight-width candidates.  Exact zero-auxiliary
diagonal-core probes for this symmetric 18-variable family, and a single
memory-bounded 5-by-5 continuation, are reproducible through the
`run_remote_radix_mul4x4_entropy_core.sh` and
`run_remote_radix_mul5x5_entropy_core.sh` runners.  Pending cores are not
reported as constructions.

### Conflict-weighted radix capacity

Raw representation entropy is too coarse near the present frontier.  A
positive subset-sum radix always gives value zero a unique word, and other
fibers have very different amounts of freedom.  The new
`scripts/rank_multiplication_radix_capacity.py` decodes retained exact CEGAR
clauses back to their semantic products and ranks same-width tight and
non-tight radices by two quantities on the repeatedly conflicting fibers:

1. their Cartesian-product representative counts; and
2. the number and variance trace of Boolean features of degree at most two.

Out-of-range raw words introduced by a non-tight radix are counted as a
penalty.  These scores are explicitly heuristic: only a subsequent CEGAR
certificate establishes feasibility, and a conflict cannot in general be
transferred between different bases merely because it names the same
semantic products.

For the 3-by-3, 13-visible-variable family the leading candidate is

```
left = (1,1,1,4), right = (1,2,4)
output = (1,2,4,8,9,25).
```

Its most frequent old conflict fiber `(2,5,10)` has six representatives,
compared with two in the previous `(1,1,2,3)` / `(1,2,4,6,12,24)` geometry.
An exact 17-fiber probe closes 19 fibers with maximum coefficient 99.  A
different high-ranked geometry,
`(1,2,2,2)` / `(1,2,4)` / `(1,2,4,7,10,25)`, closes 21 fibers from the same
17 required fibers with maximum coefficient 92; its growth campaign reached
32 fibers in its first short run segment.

For the 4-by-4, 17-visible-variable family the leading conflict-capacity
input is `(1,1,3,3,7)` against binary.  The best initial exact result so far
uses output `(1,2,4,8,16,28,53,113)` and closes 26 fibers from a deliberately
conflict-heavy 23-fiber core, with maximum coefficient 2,338.  In that
geometry the current seam `(4,7,28)` has eight representatives and 105
nonconstant degree-two features.  Exact growth, rather than the ranking
score, will determine whether this increased local freedom survives global
closure.  The ranked lists and checkpoints live under
`research_results/multiplication_tiles/*capacity*20260801`; the reproducible
runner is `scripts/run_ranked_multiplication_cores.py`.

This suggests a two-scale compiler architecture.  Small direct searches
should learn base multiplication tiles, seam fusions, and radix-transition
patches, where QUBO exposure can be cheaper than an ordinary gate circuit.
Beyond the empirical crossover, a circuit compiler supplies a constructive
upper bound proportional to retained wire/state count; Karatsuba, Toom--Cook,
or transform multiplication can then compose the certified local tiles.
That scalable circuit bound does not explain the exceptionally compact small
radix results, so it is a fallback and composition route rather than evidence
that the present 13- or 17-variable searches are solved.

### Solver-free exposed partial-product radix

There is now a complete low-coefficient radix upper bound which avoids the
global solver entirely.  Give every partial product `x[i]*y[j]` one visible
output coordinate `z[i,j]` of radix weight `2**(i+j)`, and sum the standard
nonnegative penalties

```
x[i]*y[j] - 2*x[i]*z[i,j] - 2*y[j]*z[i,j] + 3*z[i,j].
```

The only zero of each summand has `z[i,j] = x[i]*y[j]`, so the decoded output
is exactly the integer product.  This gives `m+n+m*n` total variables, no
hidden auxiliaries, `4*m*n` nonzero terms, and maximum coefficient three.
For 3-by-3 the output radix is `(1,2,2,4,4,4,8,8,16)`: 15 total variables
and 36 terms.  For 3-by-4 it gives 19 variables and 48 terms.  This is not the
desired subquadratic recurrence, but it is already smaller than the known
binary-output four-auxiliary 3-by-3 result and the seven-auxiliary 3-by-4
result, while reducing the coefficient scale sharply.  The implementation is
`partial_product_radix_qubo`; the compact measurements are retained in
`research_results/multiplication_tiles/partial_product_radix_summary.json`.

A second exact local tile absorbs a fresh product directly into an exposed
full-adder transition,

```
p + q + a*b = s + 2*c.
```

`product_full_adder_qubo` uses zero auxiliaries, 19 nonzero terms, and maximum
coefficient ten.  In a binary-output circuit it saves the separate `a*b`
wire compared with an AND followed by a full adder.  The superficially
stronger compressors `a*b+d*e=s+2*c` and
`a*b+d*e+f*g=s+2*c` were exactly infeasible at zero auxiliaries, which
explains why simply folding a whole product diagonal did not work.

### Losslessly normalized direct witness MILP

The one-fiber-at-a-time CEGAR growth method becomes inefficient near its
frontier: a single 3-by-3 extension required 426 master/theory iterations to
move from 36 to 37 fibers.  Small complete relations now use
`scripts/search_radix_multiplication_joint_milp.py` instead.  It selects one
representative of every semantic product and the QUBO coefficients in the
same Gurobi model.

The coefficient bound is not heuristic.  Write any nonzero globally
nonnegative quadratic in spin Fourier coordinates as

```
Q(s) = C + sum_i h_i s_i + sum_{i<j} J_ij s_i s_j.
```

Here `C` is the hypercube average of `Q`, so `C > 0`; moreover
`|h_i| <= C` and `|J_ij| <= C` because each coefficient is an expectation of
`Q` times a sign.  Dividing by `C` therefore fixes the constant to one and
bounds every field and coupling in `[-1,1]` without excluding any ideal QUBO.
The direct MILP maximizes the normalized invalid-row margin.  An optimum of
zero excludes the radix, while a positive incumbent is rationally recovered
as a fixed codebook and exhaustively verified before it is reported.

This formulation solver-eliminated seven previously promising complete 13-variable
3-by-3 candidates in between five seconds and three minutes each, including
the old 41-fiber construction.  The companion
`scripts/run_joint_multiplication_root_filter.py` stops after the root node;
a nonpositive objective upper bound safely discards that radix, while only
survivors receive full branch-and-bound.  Two exhaustive jobs cover all
gap-free four-coordinate first-operand totals `7..15` and all gap-free
six-coordinate product totals `49..63`, with the other operand binary.  The
screen completed all 3,220 triples: all 1,400 candidates whose redundant
input weights sum to `11..15` were eliminated at the root; among totals
`7..10`, 1,223 were eliminated and 595 retained a positive root upper bound.
These are numerical Gurobi certificates, not rational infeasibility proofs;
positive constructions are still accepted only after rational recovery and
exhaustive verification.  This turns basis enumeration into a broad cheap
filter rather than thousands of long partial-core searches.

The 13-variable family adds only one visible radix coordinate to ordinary
3-by-3 multiplication.  The distinct two-extra-coordinate (14-variable)
frontier is searched separately in three allocations: redundant input plus
product coordinate, two redundant input coordinates, and two redundant
product coordinates.  Conflating these allocations had made a difficult
13-variable partial core look more conclusive than it was.

At normalized margin `1e-4`, the first twelve ranked binary-input/eight-output
radices of total weight 49 were all eliminated at the root in 44--67 seconds.
The structurally motivated radix `(1,2,2,4,8,8,8,16)`, obtained by trying to
compress the three central partial products, found no incumbent in 600 seconds
and remains unknown; a timeout is not an impossibility result.  The ranked
input-plus-output frontier similarly produced only eliminations and timeouts.
The direct 17-variable 4-by-4 model also timed out after 1,800 seconds with no
incumbent.  These outcomes are why the solver-free 15-variable 3-by-3 radix
above is retained as the current complete low-coefficient construction.

Partial certificates remain useful as incumbent hints.  Known zero witnesses
are retained, missing fibers receive their minimum-energy representative, and
the partial QUBO is converted to normalized spin coordinates.  These hints do
not constrain the final model and cannot affect correctness.

## Citing

If you use this code or build upon this work, please cite:

```bibtex
@misc{morse2024compact,
  author        = {Morse, Gregory and Kozsik, Tam{\'{a}}s and Mencer, Oskar and Rakyta, Peter},
  title         = {A compact {QUBO} encoding of computational logic formulae demonstrated on cryptography constructions},
  year          = {2024},
  eprint        = {2409.07501},
  archivePrefix = {arXiv},
  primaryClass  = {cs.CR},
  doi           = {10.48550/arXiv.2409.07501},
  url           = {https://arxiv.org/abs/2409.07501}
}
```

For the underlying ILP-based encoding methodology:

```bibtex
@inproceedings{morse2024qubo,
  author    = {Morse, Gregory and Kozsik, Tam{\'{a}}s},
  title     = {On Optimal {QUBO} Encoding of Boolean Logic, ({Max-})3-{SAT} and ({Max-})k-{SAT} with Integer Programming},
  booktitle = {Proceedings of the 7th International Conference on Algorithms, Computing and Systems},
  series    = {ICACS '23},
  pages     = {145--153},
  publisher = {Association for Computing Machinery},
  address   = {New York, NY, USA},
  year      = {2024},
  month     = feb,
  doi       = {10.1145/3631908.3631929},
  isbn      = {9798400709098},
  url       = {https://doi.org/10.1145/3631908.3631929}
}
```

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.
