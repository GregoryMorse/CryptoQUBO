#!/usr/bin/env python3
"""Run independent compact endpoint-tree targets with bounded concurrency."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys
import threading
import time


def atomic_json(path: Path, payload: dict) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    temporary.replace(path)


def run_target(args, target: int) -> dict:
    target_dir = args.output_dir / f"n{target}"
    target_dir.mkdir(parents=True, exist_ok=True)
    command = [
        sys.executable,
        "scripts/construct_leaf_gap_tree.py",
        "--balanced-target", str(target),
        "--append-policy", args.append_policy,
        "--beam-per-modulus", str(args.beam_per_modulus),
        "--separator-seconds", str(args.separator_seconds),
        "--feasibility-benders-iterations", "0",
        "--one-shot-fallback",
        "--one-shot-bound", str(args.one_shot_bound),
        "--threads", "1",
        "--seed", str(args.seed + target * 1009),
        "--output-dir", str(target_dir),
    ]
    started = time.time()
    with (target_dir / "campaign.log").open("w", encoding="utf-8") as log:
        completed = subprocess.run(
            command,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return {
        "target": target,
        "returncode": completed.returncode,
        "elapsed_seconds": time.time() - started,
        "tree": str(target_dir / "tree.json"),
        "partial": str(target_dir / "tree.partial.json"),
        "log": str(target_dir / "campaign.log"),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--minimum-target", type=int, required=True)
    parser.add_argument("--maximum-target", type=int, required=True)
    parser.add_argument("--workers", type=int, default=32)
    parser.add_argument("--append-policy", choices=("gap", "endpoints", "complete"), default="endpoints")
    parser.add_argument("--beam-per-modulus", type=int, default=8)
    parser.add_argument("--separator-seconds", type=float, default=2.0)
    parser.add_argument("--one-shot-bound", type=int, default=4096)
    parser.add_argument("--seed", type=int, default=20260815)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if not (2 <= args.minimum_target <= args.maximum_target):
        parser.error("invalid target interval")
    if args.workers < 1:
        parser.error("--workers must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    state = {
        "status": "running",
        "minimum_target": args.minimum_target,
        "maximum_target": args.maximum_target,
        "workers": args.workers,
        "results": [],
    }
    state_path = args.output_dir / "campaign.json"
    atomic_json(state_path, state)
    lock = threading.Lock()
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = {
            executor.submit(run_target, args, target): target
            for target in range(args.minimum_target, args.maximum_target + 1)
        }
        for future in as_completed(futures):
            result = future.result()
            with lock:
                state["results"].append(result)
                state["results"].sort(key=lambda row: row["target"])
                atomic_json(state_path, state)
            print(json.dumps(result, sort_keys=True), flush=True)
    state["status"] = "complete"
    atomic_json(state_path, state)


if __name__ == "__main__":
    main()
