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
from sat_qubo.aes_qubo import aes_qubo
from sat_qubo.hash_qubo import get_hash_instance_qubo
```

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
