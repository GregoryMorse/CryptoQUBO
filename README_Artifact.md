# Reviewer Artifact

This artifact accompanies the paper:

> A compact QUBO encoding of computational logic formulae demonstrated on cryptography constructions

Depending on how the ZIP was built, it contains either the reference QUBO
instances used in the paper or only the Python source needed to regenerate and
validate the AES, MD5, SHA-1, and SHA-256 instances.

## Contents

- `logic_crypto.py` - reviewer-facing command line entry point
- `QuboTests/` - checked-in reference `.qubo` and `.sol` files, if included
- `sat_qubo/` - minimal source modules needed by `logic_crypto.py`
- `pyproject.toml` - minimal install metadata for this artifact
- `README_Artifact.md`

The artifact intentionally excludes unrelated research utilities and generated
scratch output. Regenerated QUBO files are written to `generated_qubos/` by
default, leaving `QuboTests/` untouched when the reference corpus is present.

## Requirements

- Python 3.10 or newer
- A normal C/C++ build environment may be needed if a wheel is unavailable for
  `pysettrie` on the reviewer's platform.

The default install uses only:

- `numpy`
- `scipy`
- `pycryptodome`
- `pysettrie`

Gurobi is optional. If `gurobipy` is installed, the encoder can use it; otherwise
the code falls back to SciPy's HiGHS MILP solver.

## Installation

From the extracted artifact directory:

```bash
python -m venv .venv
. .venv/bin/activate      # Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e .
```

Optional Gurobi-enabled install:

```bash
python -m pip install -e ".[gurobi]"
```

## Quick Check

If `QuboTests/` is present, validate the included reference corpus:

```bash
python logic_crypto.py validate
```

Expected result: all 12 reference instances report
`energy with correct message = 0`.

This is the fastest reviewer check. It verifies that the included `.sol` files
match the message/password/key metadata and achieve the expected QUBO energy.

If `QuboTests/` is not present, first run generation and then validate the
generated corpus:

```bash
python logic_crypto.py generate --kind all --out-dir generated_qubos
python logic_crypto.py validate --reference-dir generated_qubos
```

## Regenerate Instances

Generate all hash and AES instances into `generated_qubos/`:

```bash
python logic_crypto.py generate --kind all --out-dir generated_qubos
```

Generate only AES:

```bash
python logic_crypto.py generate --kind aes --out-dir generated_qubos
```

Generate a single target:

```bash
python logic_crypto.py generate --kind aes \
  --target AES128-enc-653d6d635e3221212121212121212100-6162636465666768696a6b6c6d6e6f70 \
  --out-dir generated_qubos
```

Validate a single generated target:

```bash
python logic_crypto.py validate --reference-dir generated_qubos \
  --target AES128-enc-653d6d635e3221212121212121212100-6162636465666768696a6b6c6d6e6f70
```

Each generated target prints timing and size statistics, including CNF size,
QUBO variables, linear and quadratic term counts, coefficient range, output file
sizes, and the generated solution energy.

## Validate Regenerated Output

After regeneration:

```bash
python logic_crypto.py validate --reference-dir generated_qubos
```

Expected result: all generated instances report zero energy.

## Compare to Reference Files

Byte-for-byte comparison is available:

```bash
python logic_crypto.py compare --out-dir generated_qubos
```

The generated instances may differ byte-for-byte from `QuboTests/` across solver
stacks and Python versions because several equivalent QUBO encodings and XOR
simplification orders can be selected. The important reproducibility check is
that the generated `.sol` files validate at zero energy. The reference corpus is
kept in `QuboTests/` for exact paper-instance validation.

## Build the ZIP Artifact

From a full repository checkout, rebuild this reviewer ZIP with:

```bash
python logic_crypto.py package-artifact --zip-path anonymous-qubo-artifact.zip
```

This command includes the minimal source files, reference QUBO corpus, install
metadata and this reviewer README. It intentionally omits the public project
README and author-identifying license file because those files are not suitable
for anonymous review.

For a compact source-only artifact that requires reviewers to regenerate the
instances before validation:

```bash
python logic_crypto.py package-artifact \
  --zip-path anonymous-qubo-artifact-compact.zip \
  --no-reference
```

Use `--include-generated` only if you also want to include local regenerated
outputs from `generated_qubos/`.
