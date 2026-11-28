"""Reproduce and validate the paper QUBO instances.

Dependencies used by this file:
  - numpy
  - pysettrie, optional fast set-trie backend imported as settrie
  - pycryptodome, for AES reference encryption/decryption
  - sat_qubo.cnf_tools
  - sat_qubo.ksat_qubo
  - sat_qubo.hash_qubo
  - sat_qubo.aes_qubo

The generator writes to a separate output directory by default. Treat
QuboTests/ as the reference corpus and use ``compare`` before replacing it.
"""

from __future__ import annotations

import argparse
import filecmp
import re
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from sat_qubo.aes_qubo import (
    aes_decrypt,
    aes_encrypt,
    aes_qubo,
    modinv_gf2_4_funcs,
    mul_gf2_2_funcs,
    require_crypto_aes,
    simplify_xor_system,
)
import sat_qubo.cnf_tools as cnf_tools
from sat_qubo.cnf_tools import (
    AFFINEOUTPUTBASIS,
    QUBOLOGICMARKER,
    MULTIXNOR,
    MULTIXOR,
    all_,
    binary_apply,
    check_sat,
    equal_,
    integer_to_bits,
    multi_input_reduce,
    var_to_bits,
    wff_submap_to_sol,
    wff_to_cnf,
)
from sat_qubo.hash_qubo import (
    MD5_hashinfo,
    SHA1_hashinfo,
    SHA256_hashinfo,
    get_hash_instance_qubo,
)
import sat_qubo.ksat_qubo as ksat_qubo
from sat_qubo.ksat_qubo import bqm_to_qubo_file, max_ksat_to_qubo, qubo_submap_to_sol


# ``max_ksat_to_qubo`` looks this up in its own module globals.  The released
# AES generator supplies the implementation, so make the dependency explicit.
ksat_qubo.simplify_xor_system = simplify_xor_system
cnf_tools.mul_gf2_2_funcs = mul_gf2_2_funcs
cnf_tools.modinv_gf2_4_funcs = modinv_gf2_4_funcs


REFERENCE_DIR = Path("QuboTests")
DEFAULT_GENERATED_DIR = Path("generated_qubos")
DEFAULT_ARTIFACT_ZIP = Path("anonymous-qubo-artifact.zip")
PASSWORD = b"e=mc^2"
AES_MESSAGE = bytes.fromhex("653d6d635e3221212121212121212100")
AES_KEY_MATERIAL = bytes.fromhex(
    "6162636465666768696a6b6c6d6e6f706162636465666768696a6b6c6d6e6f70"
)


@dataclass(frozen=True)
class HashTarget:
    hashinfo: tuple
    smallcoeffs: bool = False
    fixed_digest: bool = True

    @property
    def hashname(self) -> str:
        return self.hashinfo[2]

    @property
    def stem(self) -> str:
        qualifiers = []
        if not self.fixed_digest:
            qualifiers.append("general")
        if self.smallcoeffs:
            qualifiers.append("smallcoeffs")
        suffix = "".join(f"-{qualifier}" for qualifier in qualifiers)
        return f"{self.hashname}{suffix}-pw-{PASSWORD.hex()}"

    @property
    def output_mode(self) -> str:
        return "fixed" if self.fixed_digest else "general"

    @property
    def addition_block_size(self) -> int:
        return 1 if self.smallcoeffs else 6

    @property
    def nf_limit(self) -> int | None:
        # Table 3's low-coefficient construction uses B=1 and partitions
        # k-SAT/ANF forms into at most 13 terms.
        return 13 if self.smallcoeffs else None


@dataclass(frozen=True)
class AESTarget:
    keysize: int
    is_enc: bool
    fixed_output: bool = True

    @property
    def mode(self) -> str:
        return "enc" if self.is_enc else "dec"

    @property
    def key(self) -> bytes:
        return AES_KEY_MATERIAL[: self.keysize // 8]

    @property
    def stem(self) -> str:
        qualifier = "" if self.fixed_output else "-general"
        return (
            f"AES{self.keysize}-{self.mode}{qualifier}-"
            f"{AES_MESSAGE.hex()}-{self.key.hex()}"
        )

    @property
    def output_mode(self) -> str:
        return "fixed" if self.fixed_output else "general"

    @property
    def use_output_hints(self) -> bool:
        # AES-256 encryption has two equivalent traversal orders with different
        # sparse-basis outcomes.  Witness polarities improve variables, terms,
        # and coefficient magnitude without constraining the symbolic output.
        return not self.fixed_output and self.keysize == 256 and self.is_enc


@dataclass(frozen=True)
class GeneratedInstance:
    qubo_file: Path
    sol_file: Path
    variable_map: dict[str, int]
    solution: list[int]
    stats: dict[str, int | float | str]


HASH_TARGETS = tuple(
    HashTarget(hashinfo, smallcoeffs=smallcoeffs, fixed_digest=fixed_digest)
    for fixed_digest in (True, False)
    for smallcoeffs in (False, True)
    for hashinfo in (MD5_hashinfo, SHA1_hashinfo, SHA256_hashinfo)
)

AES_TARGETS = tuple(
    AESTarget(keysize, is_enc, fixed_output)
    for fixed_output in (True, False)
    for keysize in (128, 192, 256)
    for is_enc in (True, False)
)
ALL_TARGETS = (*HASH_TARGETS, *AES_TARGETS)
ARTIFACT_MODULES = (
    "bool_exp.py",
    "cnf_tools.py",
    "qubo_encoding.py",
    "ksat_qubo.py",
    "aes_qubo.py",
    "hash_qubo.py",
    "xor_basis.py",
)


def load_qubo_problem(filename: str | Path, sign: int = 1):
    """Load a QUBO matrix and metadata from a DIMACS-like ``.qubo`` file."""
    qubo = None
    C = 0
    sz = None
    max_val = 0
    min_val = 0
    indices = []
    keyindices = []

    with Path(filename).open("r") as f:
        for line in f:
            if line.startswith("p"):
                sz = int(line.split()[3])
                qubo = np.zeros((sz, sz), dtype=np.float64)
            elif line.startswith("c"):
                match = re.match(r"(.*) problem, Optimal Energy: (.*)", line)
                if match is not None:
                    C = -int(match.group(2))

                match = re.match(r".* Message Indices: (.*)", line)
                if match is not None:
                    indices = [int(x) for x in match.group(1).split(", ")]

                match = re.match(r".* Key Indices: (.*)", line)
                if match is not None:
                    keyindices = [int(x) for x in match.group(1).split(", ")]
            else:
                i, j, coeff = line.split()[:3]
                i, j, coeff = int(i), int(j), np.float64(coeff)
                max_val = max(max_val, coeff)
                min_val = min(min_val, coeff)

                if i == j:
                    qubo[i][j] = coeff * sign
                else:
                    qubo[i][j] = coeff / 2.0 * sign
                    qubo[j][i] = coeff / 2.0 * sign

    if qubo is None or sz is None:
        raise ValueError(f"{filename} is not a valid QUBO file")
    return qubo, C, indices, keyindices, sz, min_val, max_val


def qubo_bitstring_to_sol(s: str) -> np.ndarray:
    """Convert a QUBO solution bitstring to a NumPy vector."""
    return np.array([int(x) for x in s.strip()], dtype=np.float64)


def qubo_energy_func_quadratic(q: np.ndarray, Q: np.ndarray, C_qubo: int = 0):
    """Evaluate ``q.T Q q + C_qubo``."""
    return np.sum(q * (Q @ q), axis=0) + C_qubo


def bits_from_bytes(data: bytes) -> list[bool]:
    return [bit for byte in data for bit in integer_to_bits(byte, 8)]


def padded_hash_block(hashname: str, password: bytes = PASSWORD) -> bytes:
    byteorder = "little" if hashname == "md5" else "big"
    return (
        password
        + b"\x80"
        + b"\0" * (55 - len(password))
        + (len(password) * 8).to_bytes(8, byteorder)
    )


def ordered_variable_map(bqm: dict[tuple[str, str], int]) -> dict[str, int]:
    """Reproduce the BQM first-encounter variable ordering used for exports."""
    variable_map: dict[str, int] = {}
    for u, v in bqm:
        if u not in variable_map:
            variable_map[u] = len(variable_map)
        if v not in variable_map:
            variable_map[v] = len(variable_map)
    return variable_map


def qubo_solution_bitstring(solution: list[int] | np.ndarray) -> str:
    return "".join(str(int(x)) for x in solution)


def bit_value_expression(bits, variable_map: dict[str, int]) -> list[bool | str]:
    return [
        x if x in (False, True) else f"x[{variable_map[x[0]]}]"
        for x in bits
    ]


def bqm_energy(bqm: dict[tuple[str, str], int], assignment: dict[str, bool]) -> int:
    return sum(
        coeff * int(assignment[u]) * int(assignment[v])
        for (u, v), coeff in bqm.items()
    )


def cnf_stats(cnf, varmap: dict) -> dict[str, int]:
    return {
        "cnf_clauses": len(cnf),
        "cnf_vars": max((abs(x) for clause in cnf for x in clause), default=0),
        "symbolic_vars": len(varmap),
    }


def bqm_stats(
    bqm: dict[tuple[str, str], int],
    variable_map: dict[str, int],
    const: int,
) -> dict[str, int | float]:
    linear_terms = sum(1 for u, v in bqm if u == v)
    quadratic_terms = len(bqm) - linear_terms
    coeffs = list(bqm.values())
    num_vars = len(variable_map)
    possible_quadratic = num_vars * (num_vars - 1) / 2 if num_vars > 1 else 1
    return {
        "qubo_vars": num_vars,
        "linear_terms": linear_terms,
        "quadratic_terms": quadratic_terms,
        "terms": len(bqm),
        "quadratic_density": quadratic_terms / possible_quadratic,
        "coeff_min": min(coeffs) if coeffs else 0,
        "coeff_max": max(coeffs) if coeffs else 0,
        "coeff_abs_max": max((abs(x) for x in coeffs), default=0),
        "constant": const,
        "optimal_energy": -const,
    }


def write_instance(
    bqm: dict[tuple[str, str], int],
    const: int,
    solmap: dict[str, bool],
    comments: list[str],
    stem: str,
    out_dir: Path,
    extra_stats: dict[str, int | float | str] | None = None,
) -> GeneratedInstance:
    out_dir.mkdir(parents=True, exist_ok=True)
    variable_map = ordered_variable_map(bqm)
    reverse_map = {idx: var for var, idx in variable_map.items()}
    solution = [int(solmap[reverse_map[idx]]) for idx in range(len(reverse_map))]
    energy = bqm_energy(bqm, solmap) + const
    if energy != 0:
        raise AssertionError(f"{stem} solution has energy {energy}, expected 0")

    qubo_file = out_dir / f"{stem}.qubo"
    sol_file = out_dir / f"{stem}.sol"
    bqm_to_qubo_file(bqm, variable_map, qubo_file, comments)
    sol_file.write_text(qubo_solution_bitstring(solution))
    stats = bqm_stats(bqm, variable_map, const)
    if extra_stats is not None:
        stats.update(extra_stats)
    stats.update(
        {
            "solution_weight": int(sum(solution)),
            "solution_energy": energy,
            "qubo_bytes": qubo_file.stat().st_size,
            "sol_bytes": sol_file.stat().st_size,
        }
    )
    return GeneratedInstance(qubo_file, sol_file, variable_map, solution, stats)


def build_hash_target(target: HashTarget, out_dir: Path) -> GeneratedInstance:
    _hashlen, _hashfunc, hashname, oraclefunc = target.hashinfo
    message_bits = var_to_bits("m", 64 * 8)
    digest = oraclefunc(bytearray(PASSWORD))
    digest_bits = bits_from_bytes(bytes.fromhex(digest))
    (
        cnf,
        varmap,
        submap,
        _formmaps,
        bqm,
        const,
        _varmapq,
        submapq,
        result_bits,
    ) = get_hash_instance_qubo(
        target.hashinfo,
        message_bits,
        merkledamgard=False,
        hashbits=digest_bits if target.fixed_digest else None,
        hashhints=None if target.fixed_digest else digest_bits,
        smallcoeffs=target.smallcoeffs,
        block_size=target.addition_block_size,
        nf_limit=target.nf_limit,
    )

    block = padded_hash_block(hashname)
    solmap = {
        x[0]: y
        for x, y in zip(message_bits, bits_from_bytes(block))
        if x not in (True, False)
    }
    if not target.fixed_digest:
        solmap.update(
            {
                x[0]: y
                for x, y in zip(result_bits, digest_bits)
                if x not in (True, False)
            }
        )
    solmap = wff_submap_to_sol(solmap, submap)
    assert check_sat(
        cnf, {varmap[x] if solmap[x] else -varmap[x] for x in solmap if x in varmap}
    )
    solmap = qubo_submap_to_sol(solmap, submapq)

    variable_map = ordered_variable_map(bqm)
    if target.fixed_digest:
        construction = (
            f"{hashname}(Password)=={digest} Password {len(PASSWORD)} characters"
        )
    else:
        construction = (
            f"General {hashname} circuit with symbolic digest; "
            f"witness {hashname}({PASSWORD.decode('ascii')})=={digest}"
        )
    comments = [
        construction,
        f"Password Solution: {PASSWORD.decode('ascii')}",
        f"MIN problem, Optimal Energy: {-const}",
        "Message Indices: "
        + ", ".join(str(variable_map[x[0]]) for x in message_bits),
        "Password Values: "
        + f"bits_to_integer({bit_value_expression(message_bits, variable_map)}).to_bytes({len(PASSWORD)}, 'little')",
        "def bits_to_integer(b): return sum(int(x)*(1<<i) for i, x in enumerate(b))",
    ]
    if not target.fixed_digest:
        comments[5:5] = [
            "Digest Indices: "
            + ", ".join(str(variable_map[x[0]]) for x in result_bits),
            "Digest Values: "
            + f"bits_to_integer({bit_value_expression(result_bits, variable_map)}).to_bytes({_hashlen}, 'little')",
        ]
    extra_stats = cnf_stats(cnf, varmap)
    extra_stats.update(
        {
            "family": "hash",
            "algorithm": hashname,
            "output_mode": target.output_mode,
            "smallcoeffs": int(target.smallcoeffs),
            "qubo_markers": sum(
                1
                for x in submap
                if len(x[1]) == 2
                and x[1][0]
                in (QUBOLOGICMARKER, MULTIXOR, MULTIXNOR, AFFINEOUTPUTBASIS)
            ),
            "qubo_substitutions": len(submapq),
        }
    )
    return write_instance(bqm, const, solmap, comments, target.stem, out_dir, extra_stats)


def build_aes_target(
    target: AESTarget,
    out_dir: Path,
    sbox_mode: str | None = None,
    xor_iterations: int | None = None,
    xor_seed: int | None = None,
) -> GeneratedInstance:
    require_crypto_aes()
    key = target.key
    oracle = aes_encrypt(AES_MESSAGE, key) if target.is_enc else aes_decrypt(AES_MESSAGE, key)
    oracle_bits = bits_from_bytes(oracle)
    (
        bqm,
        const,
        cnf,
        varmap,
        submap,
        submapq,
        key_bits,
        data_bits,
        result_bits,
    ) = aes_qubo(
        target.keysize,
        target.is_enc,
        rescmp=oracle_bits if target.fixed_output else None,
        reshints=oracle_bits if target.use_output_hints else None,
        sbox_mode=sbox_mode,
        xor_iterations=xor_iterations,
        xor_seed=xor_seed,
    )

    solmap = {
        x[0]: y
        for x, y in zip(key_bits, bits_from_bytes(key))
        if x not in (True, False)
    }
    solmap.update(
        {
            x[0]: y
            for x, y in zip(data_bits, bits_from_bytes(AES_MESSAGE))
            if x not in (True, False)
        }
    )
    if not target.fixed_output:
        solmap.update(
            {
                x[0]: y
                for x, y in zip(result_bits, oracle_bits)
                if x not in (True, False)
            }
        )
    solmap = wff_submap_to_sol(solmap, submap)
    assert check_sat(
        cnf, {varmap[x] if solmap[x] else -varmap[x] for x in solmap if x in varmap}
    )
    solmap = qubo_submap_to_sol(solmap, submapq)

    variable_map = ordered_variable_map(bqm)
    if target.fixed_output:
        construction = (
            f"AES{target.keysize}({AES_MESSAGE!r}, key)=={oracle.hex()}"
        )
    else:
        construction = (
            f"General AES{target.keysize} {target.mode} circuit with symbolic output; "
            f"witness output={oracle.hex()}"
        )
    comments = [
        construction,
        f"Key Solution: {key.decode('ascii')}",
        f"MIN problem, Optimal Energy: {-const}",
        "Message Indices: "
        + ", ".join(str(variable_map[x[0]]) for x in data_bits),
        "Key Indices: " + ", ".join(str(variable_map[x[0]]) for x in key_bits),
        "Key Values: "
        + f"bits_to_integer({bit_value_expression(key_bits, variable_map)}).to_bytes({target.keysize // 8}, 'little')",
        "def bits_to_integer(b): return sum(int(x)*(1<<i) for i, x in enumerate(b))",
    ]
    if not target.fixed_output:
        comments[6:6] = [
            "Output Indices: "
            + ", ".join(str(variable_map[x[0]]) for x in result_bits),
            "Output Values: "
            + f"bits_to_integer({bit_value_expression(result_bits, variable_map)}).to_bytes(16, 'little')",
        ]
    extra_stats = cnf_stats(cnf, varmap)
    extra_stats.update(
        {
            "family": "aes",
            "keysize": target.keysize,
            "mode": target.mode,
            "output_mode": target.output_mode,
            "output_hints": int(target.use_output_hints),
            "qubo_substitutions": len(submapq),
        }
    )
    return write_instance(bqm, const, solmap, comments, target.stem, out_dir, extra_stats)


def validate_qubos(
    reference_dir: Path = REFERENCE_DIR,
    kind: str = "all",
    target_names: list[str] | None = None,
    output_mode: str = "fixed",
) -> None:
    """Validate all reference QUBO instances against their checked-in solutions."""
    for _family, target in select_targets(kind, target_names, output_mode):
        qubo_file = reference_dir / f"{target.stem}.qubo"
        sol_file = reference_dir / f"{target.stem}.sol"
        Q, C, indices, keyindices, _sz, _min_val, _max_val = load_qubo_problem(qubo_file)
        sol = qubo_bitstring_to_sol(sol_file.read_text())

        if isinstance(target, AESTarget):
            keybits = bits_from_bytes(target.key)
            for idx, bit in zip(keyindices, keybits):
                assert int(sol[idx]) == bit, (target.stem, idx)
            secret = bits_from_bytes(AES_MESSAGE)
        else:
            secret = bits_from_bytes(padded_hash_block(target.hashname))

        for idx, bit in zip(indices, secret):
            assert int(sol[idx]) == bit, (target.stem, idx)

        energy = qubo_energy_func_quadratic(sol, Q, C)
        print(f"{target.stem}: energy with correct message = {energy:g}")


def select_targets(
    kind: str,
    target_names: list[str] | None = None,
    output_mode: str = "both",
):
    targets = []
    if kind in ("all", "hash"):
        targets.extend(("hash", target) for target in HASH_TARGETS)
    if kind in ("all", "aes"):
        targets.extend(("aes", target) for target in AES_TARGETS)
    if output_mode != "both":
        targets = [
            (target_kind, target)
            for target_kind, target in targets
            if target.output_mode == output_mode
        ]
    if target_names:
        names = set(target_names)
        targets = [(target_kind, target) for target_kind, target in targets if target.stem in names]
        missing = names - {target.stem for _target_kind, target in targets}
        if missing:
            raise ValueError("unknown target(s): " + ", ".join(sorted(missing)))
    return targets


def generate_targets(
    kind: str,
    out_dir: Path,
    target_names: list[str] | None = None,
    output_mode: str = "both",
    aes_sbox_mode: str | None = None,
    xor_iterations: int | None = None,
    xor_seed: int | None = None,
) -> list[GeneratedInstance]:
    targets = select_targets(kind, target_names, output_mode)
    outputs = []
    for target_kind, target in targets:
        print(f"generating {target.stem}", flush=True)
        started = time.perf_counter()
        if target_kind == "hash":
            generated = build_hash_target(target, out_dir)
        else:
            generated = build_aes_target(
                target,
                out_dir,
                sbox_mode=aes_sbox_mode,
                xor_iterations=xor_iterations,
                xor_seed=xor_seed,
            )
        elapsed = time.perf_counter() - started
        generated.stats["seconds"] = elapsed
        outputs.append(generated)
        print_generation_report(target.stem, generated.stats)
    return outputs


def print_generation_report(stem: str, stats: dict[str, int | float | str]) -> None:
    density = float(stats["quadratic_density"])
    print(
        "generated "
        f"{stem}: "
        f"time={float(stats['seconds']):.2f}s, "
        f"cnf={stats['cnf_clauses']} clauses/{stats['cnf_vars']} vars, "
        f"qubo={stats['qubo_vars']} vars/"
        f"{stats['linear_terms']} linear/"
        f"{stats['quadratic_terms']} quadratic, "
        f"density={density:.6f}, "
        f"coeff=[{stats['coeff_min']}, {stats['coeff_max']}], "
        f"|coeff|max={stats['coeff_abs_max']}, "
        f"optimal_energy={stats['optimal_energy']}, "
        f"solution_energy={stats['solution_energy']}, "
        f"solution_weight={stats['solution_weight']}, "
        f"files={stats['qubo_bytes']}+{stats['sol_bytes']} bytes",
        flush=True,
    )


def compare_generated(
    out_dir: Path,
    reference_dir: Path = REFERENCE_DIR,
    kind: str = "all",
    target_names: list[str] | None = None,
    output_mode: str = "fixed",
) -> bool:
    ok = True
    for _target_kind, target in select_targets(kind, target_names, output_mode):
        for suffix in (".qubo", ".sol"):
            generated = out_dir / f"{target.stem}{suffix}"
            reference = reference_dir / f"{target.stem}{suffix}"
            if not generated.exists():
                print(f"missing generated file: {generated}")
                ok = False
            elif not filecmp.cmp(generated, reference, shallow=False):
                print(f"DIFF {generated} != {reference}")
                ok = False
            else:
                print(f"OK   {generated} == {reference}")
    return ok


def artifact_pyproject_text() -> str:
    return """[build-system]
requires = ["setuptools>=68"]
build-backend = "setuptools.build_meta"

[project]
name = "qubo-artifact"
version = "0.1.0"
description = "Reviewer artifact for compact QUBO encodings of cryptographic constructions."
readme = "README_Artifact.md"
requires-python = ">=3.10"
dependencies = [
  "numpy",
  "scipy",
  "pycryptodome",
  "pysettrie",
]

[project.optional-dependencies]
gurobi = [
  "gurobipy",
]

[tool.setuptools]
packages = ["sat_qubo"]
"""


def add_file_to_zip(
    zf: zipfile.ZipFile,
    source: Path,
    archive_root: str,
    archive_name: str | None = None,
) -> None:
    archive_name = source.name if archive_name is None else archive_name
    zf.write(source, f"{archive_root}/{archive_name}")


def package_artifact(
    zip_path: Path = DEFAULT_ARTIFACT_ZIP,
    archive_root: str = "qubo-artifact",
    include_generated: bool = False,
    include_reference: bool = True,
    generated_dirs: list[Path] | None = None,
) -> Path:
    """Build a reviewer artifact ZIP from the minimal reproducibility surface."""
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for filename in ("README_Artifact.md", "logic_crypto.py"):
            add_file_to_zip(zf, Path(filename), archive_root)

        zf.writestr(f"{archive_root}/pyproject.toml", artifact_pyproject_text())
        zf.writestr(
            f"{archive_root}/sat_qubo/__init__.py",
            "# Minimal package initializer for the reviewer artifact.\n",
        )
        for module in ARTIFACT_MODULES:
            add_file_to_zip(zf, Path("sat_qubo") / module, f"{archive_root}/sat_qubo")

        if include_reference:
            for path in sorted(REFERENCE_DIR.glob("*")):
                if path.is_file():
                    add_file_to_zip(zf, path, f"{archive_root}/{REFERENCE_DIR.as_posix()}")

        if include_generated:
            source_dirs = generated_dirs or [DEFAULT_GENERATED_DIR]
            generated_files = {}
            for source_dir in source_dirs:
                if source_dir.exists():
                    for path in sorted(source_dir.glob("*")):
                        if path.is_file():
                            generated_files[path.name] = path
            for name, path in sorted(generated_files.items()):
                add_file_to_zip(
                    zf,
                    path,
                    f"{archive_root}/{DEFAULT_GENERATED_DIR.as_posix()}",
                    archive_name=name,
                )

    print(f"wrote artifact ZIP: {zip_path}")
    return zip_path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command")

    validate = subparsers.add_parser("validate", help="validate checked-in QuboTests")
    validate.add_argument("--reference-dir", type=Path, default=REFERENCE_DIR)
    validate.add_argument("--kind", choices=("all", "hash", "aes"), default="all")
    validate.add_argument("--target", action="append", dest="targets")
    validate.add_argument(
        "--output-mode",
        choices=("fixed", "general", "both"),
        default="fixed",
    )

    generate = subparsers.add_parser("generate", help="generate QUBO files")
    generate.add_argument("--kind", choices=("all", "hash", "aes"), default="all")
    generate.add_argument("--target", action="append", dest="targets")
    generate.add_argument("--out-dir", type=Path, default=DEFAULT_GENERATED_DIR)
    generate.add_argument(
        "--output-mode",
        choices=("fixed", "general", "both"),
        default="both",
    )
    generate.add_argument(
        "--aes-sbox-mode",
        choices=(
            "auto",
            "direct",
            "output_basis",
            *(f"frobenius{power}" for power in range(8)),
            *(
                f"frobenius{forward}_inverse{inverse}"
                for forward in range(8)
                for inverse in range(8)
            ),
            "compiler",
            "xag",
            "direct_inverse_compiler",
            "frobenius4_inverse_compiler",
            "compiler_core",
            "compiler_core_output_basis",
        ),
        help="override the AES S-box implementation for generation",
    )
    generate.add_argument("--xor-iterations", type=int)
    generate.add_argument("--xor-seed", type=int)

    compare = subparsers.add_parser("compare", help="compare generated files to QuboTests")
    compare.add_argument("--kind", choices=("all", "hash", "aes"), default="all")
    compare.add_argument("--target", action="append", dest="targets")
    compare.add_argument("--out-dir", type=Path, default=DEFAULT_GENERATED_DIR)
    compare.add_argument("--reference-dir", type=Path, default=REFERENCE_DIR)
    compare.add_argument(
        "--output-mode",
        choices=("fixed", "general", "both"),
        default="fixed",
    )

    reproduce = subparsers.add_parser("reproduce", help="generate, then compare")
    reproduce.add_argument("--kind", choices=("all", "hash", "aes"), default="all")
    reproduce.add_argument("--target", action="append", dest="targets")
    reproduce.add_argument("--out-dir", type=Path, default=DEFAULT_GENERATED_DIR)
    reproduce.add_argument("--reference-dir", type=Path, default=REFERENCE_DIR)
    reproduce.add_argument(
        "--output-mode",
        choices=("fixed", "general", "both"),
        default="fixed",
    )
    reproduce.add_argument(
        "--aes-sbox-mode",
        choices=(
            "auto",
            "direct",
            "output_basis",
            *(f"frobenius{power}" for power in range(8)),
            *(
                f"frobenius{forward}_inverse{inverse}"
                for forward in range(8)
                for inverse in range(8)
            ),
            "compiler",
            "xag",
            "direct_inverse_compiler",
            "frobenius4_inverse_compiler",
            "compiler_core",
            "compiler_core_output_basis",
        ),
        help="override the AES S-box implementation for generation",
    )
    reproduce.add_argument("--xor-iterations", type=int)
    reproduce.add_argument("--xor-seed", type=int)

    artifact = subparsers.add_parser("package-artifact", help="build reviewer ZIP")
    artifact.add_argument("--zip-path", type=Path, default=DEFAULT_ARTIFACT_ZIP)
    artifact.add_argument("--archive-root", default="qubo-artifact")
    artifact.add_argument("--include-generated", action="store_true")
    artifact.add_argument(
        "--generated-dir",
        action="append",
        type=Path,
        dest="generated_dirs",
        help=(
            "source directory for generated files; repeat to merge corpora "
            "(later directories replace duplicate names)"
        ),
    )
    artifact.add_argument(
        "--no-reference",
        action="store_true",
        help="omit QuboTests and require reviewers to regenerate before validating",
    )

    args = parser.parse_args()
    if args.command is None:
        args.command = "validate"
        args.reference_dir = REFERENCE_DIR
        args.output_mode = "fixed"
    return args


def main() -> int:
    args = parse_args()
    if args.command == "validate":
        validate_qubos(args.reference_dir, args.kind, args.targets, args.output_mode)
        return 0
    if args.command == "generate":
        generate_targets(
            args.kind,
            args.out_dir,
            args.targets,
            args.output_mode,
            args.aes_sbox_mode,
            args.xor_iterations,
            args.xor_seed,
        )
        return 0
    if args.command == "compare":
        return (
            0
            if compare_generated(
                args.out_dir,
                args.reference_dir,
                args.kind,
                args.targets,
                args.output_mode,
            )
            else 1
        )
    if args.command == "reproduce":
        generate_targets(
            args.kind,
            args.out_dir,
            args.targets,
            args.output_mode,
            args.aes_sbox_mode,
            args.xor_iterations,
            args.xor_seed,
        )
        return (
            0
            if compare_generated(
                args.out_dir,
                args.reference_dir,
                args.kind,
                args.targets,
                args.output_mode,
            )
            else 1
        )
    if args.command == "package-artifact":
        package_artifact(
            args.zip_path,
            args.archive_root,
            args.include_generated,
            include_reference=not args.no_reference,
            generated_dirs=args.generated_dirs,
        )
        return 0
    raise AssertionError(args.command)


if __name__ == "__main__":
    raise SystemExit(main())
