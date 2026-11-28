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
| `compiler/` | Separate package for solver-free and search-based QUBO compiler research |
| `scripts/` | Reproducible fixed-modulus and compiler research searches and generators |
| `tests/` | Integrated public, fixed-modulus, and compiler regression suites |
| `docs/` | Detailed research notes, practical workflows, and the imported bundle manifest |
| `rsa_paper/` | LaTeX draft and generated theorem tables for the CRT-coordinate multiplication/factoring result |
| `research_results/` | Exact certificates, checkpoints, scans, and summarized research outputs |
| `ready_to_use_formula.md` | Consolidated catalogue of proved formulas, upper bounds, and open boundaries |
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
| `bool_qubo` | Composable multiplication carry interfaces and SAT/Farkas synthesis of shared nonlinear carry-state codes and quadratic transition tiles |
| `multiplication_qubo` | Solver-free 2-by-k carry construction, exposed partial-product radix QUBOs with coefficients bounded by three, and reusable product/compressor tiles |
| `modular_qubo` | Direct linear-congruence, one-hot, and prime exponent-coordinate QUBOs; affine inverse-cube factorization; paired residue-basis search; existential-codebook verification |
| `modular_cache` | Versioned JSON loader/writer for the packaged fixed-product and modular-square certificate database, plus its compact generated text inventory |
| `relation_cell_catalog` | Exhaustively verified 3-input/2-output relation-cell libraries at max-Q 2/4/8/16 plus the complete coefficient-unbounded layer, safe coefficient transport, and phase-aware shared-port folding for window resynthesis |
| `ksat_qubo` | k-SAT → QUBO pipeline (`max_ksat_to_qubo`, `max_three_sat_to_qubo`), random k-SAT benchmarks, QBSolv interface, DIMACS/QUBO file I/O |
| `aes_qubo` | GF(2²)/GF(2⁴)/GF(2⁸) field arithmetic, AES round functions, AES key schedule, AES QUBO generator (`get_aes_qubo`, `aes_qubo`), circuit/LUT minimization (`circuit_min`, `xag_min`) |
| `hash_qubo` | MD5, SHA-1, SHA-256 implementations and QUBO generators (`md5_cnf`, `sha1_cnf`, `sha256_cnf`, `get_hash_instance_qubo`) |
| `factoring_qubo` | Integer multiplication QUBO (grade-school and Karatsuba), CRT-based factoring QUBO (`get_crt_factoring_qubo`, `get_crt_factoring_qubo_sqr`), Montgomery reduction, Barrett reduction |
| `lad_classifier` | `QUBOLADClassifier` — QUBO-based Logical Analysis of Data classifier; `smt_to_sat` SMT-to-SAT bridge |

### Compiler research package

The compiler research modules intentionally live in `compiler/`, rather than
expanding the public `sat_qubo` namespace. Their scripts and tests remain in
the shared top-level `scripts/` and `tests/` directories. Start with
[`ready_to_use_formula.md`](ready_to_use_formula.md),
[`docs/compiler_research.md`](docs/compiler_research.md), and
[`docs/fast_multiplication_qubo_recurrence.md`](docs/fast_multiplication_qubo_recurrence.md),
[`docs/research_bundle_manifest.md`](docs/research_bundle_manifest.md).

For example:

```python
from compiler.gf2_circuit_qubo import aes_sbox_eliminated_xor_qubo
from compiler.gf2_inversion_qubo import modinv_gf2_4_qubo
from compiler import build_crt_tree_multiplication_qubo
```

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

Regenerate both fixed-output and general symbolic-output AES/hash QUBO
instances into a separate output directory:

```
python logic_crypto.py generate --kind all --out-dir generated_qubos
```

Use `--output-mode fixed` or `--output-mode general` to generate only one
construction. Historical fixed-output filenames are preserved; general
instances contain `-general` in the filename and expose digest/ciphertext
output indices in their headers.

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
from sat_qubo.multiplication_qubo import two_by_k_carry_qubo
from sat_qubo.aes_qubo import aes_qubo
from sat_qubo.hash_qubo import get_hash_instance_qubo
```

### Multiplication carry-tile synthesis

The proved 2-by-k construction does not need a solver:

```python
from sat_qubo.multiplication_qubo import two_by_k_carry_qubo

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

Odd-target multiplication modulo powers of two has a direct affine-radix
construction through 12 bits:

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

The verified affine-radix catalog lives in
`sat_qubo/data/qubo_mod_n_eq_k.json`. For a quick human-readable inventory,
see `sat_qubo/data/qubo_mod_n_eq_k.txt`; every cache save regenerates this
compact list of `(n, k)`, radices, variable/auxiliary counts, and maximum
coefficient magnitude.  The active catalog contains only atomic primes and
prime powers.  Relations at moduli with two or more distinct prime factors
are compiled on demand, without a solver, by CRT-composing their prime-power
leaves.  The former explicit composite certificates remain in
`research_results/composite_modular_qubo_archive` for reproducibility.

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
