"""Generate the directly usable premium modular-leaf paper appendix."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Iterable, Mapping


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CACHE = REPOSITORY_ROOT / "sat_qubo" / "data" / "qubo_mod_n_eq_k.json"
DEFAULT_OUTPUT = REPOSITORY_ROOT / "rsa_paper" / "generated_catalog_formulas.txt"


def premium_entries(records: Iterable[Mapping]) -> list[Mapping]:
    """Return squares and nonzero-target products in deterministic order."""
    selected = [
        record
        for record in records
        if record["relation"] == "square" or int(record["target"]) != 0
    ]
    return sorted(
        selected,
        key=lambda record: (
            record["relation"] != "fixed_product",
            int(record["modulus"]),
            -1 if record["target"] is None else int(record["target"]),
        ),
    )


def compact(values: Iterable[int]) -> str:
    return "[" + ", ".join(str(int(value)) for value in values) + "]"


def format_entry(record: Mapping) -> str:
    semantic_count = (
        int(record["left_bits"])
        + int(record["right_bits"])
        + len(record["output_basis"])
    )
    auxiliary_count = len(record["auxiliary_one_sets"])
    if record["relation"] == "fixed_product":
        relation = (
            f"product n={int(record['modulus'])} k={int(record['target'])}; "
            f"L={compact(record['left_basis'])}; "
            f"R={compact(record['right_basis'])}"
        )
    else:
        relation = (
            f"square n={int(record['modulus'])}; "
            f"X={compact(record['left_basis'])}; "
            f"Y={compact(record['output_basis'])}"
        )
    return (
        f"{relation}; s={semantic_count}; a={auxiliary_count}; "
        f"maxQ={max(abs(int(value)) for value in record['coefficients'])}; "
        f"nnz={sum(int(value) != 0 for value in record['coefficients'])}; "
        f"q={compact(record['coefficients'])}"
    )


def generate(records: Iterable[Mapping]) -> str:
    entries = premium_entries(records)
    product_count = sum(e["relation"] == "fixed_product" for e in entries)
    square_count = len(entries) - product_count
    lines = [
        "# Generated from sat_qubo/data/qubo_mod_n_eq_k.json; do not edit.",
        f"# premium entries={len(entries)} products={product_count} squares={square_count}",
        "# q ordering for s semantic variables z and a auxiliaries u:",
        "# semantic linear h_i; semantic pairs J_ij (i<j, lexicographic);",
        "# semantic-auxiliary K_ij (auxiliary-major); auxiliary linear g_j;",
        "# auxiliary pairs H_jk (j<k, lexicographic); constant c.",
        "# Q(z,u)=c+sum_i h_i*z_i+sum_{i<j} J_ij*z_i*z_j",
        "#        +sum_j sum_i K_ij*z_i*u_j+sum_j g_j*u_j",
        "#        +sum_{j<k} H_jk*u_j*u_k.",
        "# Product semantic order: z=(l_0,...,l_|L|-1,r_0,...,r_|R|-1).",
        "# Square semantic order: z=(x_0,...,x_|X|-1,y_0,...,y_|Y|-1).",
        "# Every listed Q is nonnegative and has minimum zero exactly on the",
        "# represented relation after minimizing over u.",
        "",
        "# FIXED NONZERO PRODUCTS",
    ]
    lines.extend(
        format_entry(entry)
        for entry in entries
        if entry["relation"] == "fixed_product"
    )
    lines.extend(("", "# VARIABLE-OUTPUT SQUARES"))
    lines.extend(
        format_entry(entry)
        for entry in entries
        if entry["relation"] == "square"
    )
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    payload = json.loads(args.cache.read_text(encoding="utf-8"))
    output = generate(payload["entries"])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(output, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
