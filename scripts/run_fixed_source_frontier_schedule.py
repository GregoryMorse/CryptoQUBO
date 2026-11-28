#!/usr/bin/env python3
"""Run exact fixed-source screens alongside the mixed-codebook campaign."""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "research_results" / "fixed_modular_qubo"
RUNNER = ROOT / "scripts" / "run_restricted_ensemble_frontier.py"


def main() -> None:
  targets = (
    (71, 1, "ranked-p71-w9-top256.json", "p71"),
    (73, 1, "ranked-n73-k1-w9-top128.json", "p73"),
    (81, 3, "ranked-n81-k3-w9-top128.json", "n81k3"),
    (81, 9, "ranked-n81-k9-w9-top128.json", "n81k9"),
  )
  jobs = []
  for source_index in (0, 1):
    for modulus, target, ranking, tag in targets:
      name = f"fixed_source_{tag}_s{source_index}_20260727"
      output = RESULTS / name
      log = (RESULTS / f"{name}.log").open(
        "a", encoding="utf-8"
      )
      command = [
        sys.executable, str(RUNNER), str(modulus),
        "--target", str(target),
        "--ranking", str(RESULTS / ranking),
        "--limit", "128",
        "--source-moduli", "67,59,61",
        "--fixed-source-index", str(source_index),
        "--top-k", "8",
        "--backend", "normalized",
        "--selector-formulation", "indicator",
        "--initial-global-rows", "256",
        "--workers", "2",
        "--threads-per-worker", "2",
        "--timeout", "90",
        "--soft-memory-limit-gb", "4",
        "--seed", str(
          67_000 + modulus * 10 + target + source_index * 1_000
        ),
        "--output-directory", str(output),
      ]
      process = subprocess.Popen(
        command,
        cwd=ROOT,
        stdout=log,
        stderr=subprocess.STDOUT,
        text=True,
      )
      jobs.append((name, process, log))
      print(json.dumps({
        "event": "started", "campaign": name, "pid": process.pid
      }), flush=True)

  completed = []
  for name, process, log in jobs:
    returncode = process.wait()
    log.close()
    completed.append({
      "campaign": name,
      "returncode": returncode,
    })
    print(json.dumps({
      "event": "completed", **completed[-1]
    }), flush=True)
  (RESULTS / "fixed_source_schedule_20260727.json").write_text(
    json.dumps({
      "search": "fixed-source-normalized-frontier-schedule",
      "completed_at": time.time(),
      "campaigns": completed,
    }, indent=2) + "\n",
    encoding="utf-8",
  )


if __name__ == "__main__":
  main()
