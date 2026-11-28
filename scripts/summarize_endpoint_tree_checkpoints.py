#!/usr/bin/env python3
"""Print compact progress metrics for append-gap tree checkpoints."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path


def summarize(path: Path) -> dict:
    payload = json.loads(path.read_text(encoding="utf-8"))
    nodes = payload.get("nodes", ())
    edges = payload.get("edges", ())
    moduli = Counter(int(node.get("modulus", -1)) for node in nodes)
    maximum_modulus = max(moduli, default=-1)
    requested_target = None
    if path.parent.name.startswith("n") and path.parent.name[1:].isdigit():
        requested_target = int(path.parent.name[1:])
    return {
        "campaign": path.parent.name,
        "checkpoint_mb": round(path.stat().st_size / 1_000_000, 3),
        "nodes": len(nodes),
        "edges": len(edges),
        "maximum_modulus_reached": maximum_modulus,
        "requested_target": requested_target,
        "reached_requested_target": (
            requested_target is not None and maximum_modulus >= requested_target
        ),
        "covered_moduli": len(moduli),
        "q2_nodes": sum(
            int(node.get("max_abs_coefficient", 10**30)) <= 2
            for node in nodes
        ),
        "edge_statuses": dict(sorted(Counter(
            edge.get("status", "missing") for edge in edges
        ).items())),
    }


def certificate_score(node: dict) -> tuple:
    left = tuple(map(int, node["left_basis"]))
    right = tuple(map(int, node["right_basis"]))
    coefficients = tuple(map(int, node["coefficients"]))
    return (
        len(left) + len(right) + int(node.get("auxiliary_bits", 0)),
        int(node.get("auxiliary_bits", 0)),
        max(map(abs, coefficients), default=0),
        int(tuple(sorted(left)) != tuple(sorted(right))),
        sum(value != 0 for value in coefficients),
        sum(map(abs, coefficients)),
        max(len(left), len(right)),
        left,
        right,
    )


def best_nodes(paths: list[Path]) -> dict[int, tuple[dict, Path]]:
    best: dict[int, tuple[dict, Path]] = {}
    for path in paths:
        payload = json.loads(path.read_text(encoding="utf-8"))
        for node in payload.get("nodes", ()):
            if node.get("status") != "sat" or not node.get("coefficients"):
                continue
            modulus = int(node["modulus"])
            current = best.get(modulus)
            if current is None or certificate_score(node) < certificate_score(
                current[0]
            ):
                best[modulus] = (node, path)
    return best


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("paths", nargs="+", type=Path)
    parser.add_argument("--best", action="store_true")
    parser.add_argument("--export-dir", type=Path)
    args = parser.parse_args()
    paths = []
    for pattern in args.paths:
        matches = sorted(Path().glob(str(pattern))) if "*" in str(pattern) else [pattern]
        for path in matches:
            if path.exists():
                paths.append(path)
                print(json.dumps(summarize(path), sort_keys=True))
    if not args.best and args.export_dir is None:
        return
    selected = best_nodes(paths)
    if args.export_dir is not None:
        args.export_dir.mkdir(parents=True, exist_ok=True)
    for modulus, (node, source) in sorted(selected.items()):
        row = {
            key: value for key, value in node.items()
            if key not in {"id", "parent", "depth", "certificate"}
        }
        row["source_checkpoint"] = str(source)
        row["selection_score"] = list(certificate_score(node))
        if args.export_dir is not None:
            output = args.export_dir / f"n{modulus}_best.json"
            output.write_text(
                json.dumps(row, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
        if args.best:
            print(json.dumps({
                "best_modulus": modulus,
                "left_basis": row["left_basis"],
                "right_basis": row["right_basis"],
                "score": row["selection_score"],
                "source_checkpoint": str(source),
            }, sort_keys=True))


if __name__ == "__main__":
    main()
