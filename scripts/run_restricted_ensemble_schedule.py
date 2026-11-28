#!/usr/bin/env python3
"""Run resumable phases of exact ensemble-restricted aux=0 searches."""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "research_results" / "fixed_modular_qubo"
RUNNER = ROOT / "scripts" / "run_restricted_ensemble_frontier.py"
RANKER = ROOT / "scripts" / "rank_quadratic_radices.py"


def ranking(modulus: int, target: int, width: int) -> Path:
  if (modulus, target, width) == (71, 1, 9):
    return RESULTS / "ranked-p71-w9-top256.json"
  path = RESULTS / (
    f"ranked-n{modulus}-k{target}-w{width}-top128.json"
  )
  try:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if len(payload.get("radices", ())) >= 128:
      return path
  except (OSError, json.JSONDecodeError):
    pass
  subprocess.run([
    sys.executable, str(RANKER), str(modulus),
    "--target", str(target),
    "--width", str(width),
    "--limit", "128",
    "--prefilter-limit", "4096",
    "--output", str(path),
  ], cwd=ROOT, check=True)
  return path


def command(spec: dict) -> list[str]:
  return [
    sys.executable, str(RUNNER), str(spec["modulus"]),
    "--target", str(spec["target"]),
    "--ranking", str(ranking(
      spec["modulus"], spec["target"], spec["width"]
    )),
    "--limit", str(spec["limit"]),
    "--source-moduli", spec["sources"],
    "--source-target", "1",
    "--top-k", str(spec["top_k"]),
    "--coefficient-bound", str(spec["bound"]),
    "--workers", str(spec["workers"]),
    "--threads-per-worker", str(spec["threads"]),
    "--timeout", str(spec["timeout"]),
    "--soft-memory-limit-gb", str(spec["memory"]),
    "--seed", str(spec["seed"]),
    "--output-directory", str(RESULTS / spec["name"]),
  ]


def run_phase(number: int, specs: list[dict]) -> dict:
  jobs = []
  started = time.time()
  for spec in specs:
    log = (RESULTS / f"{spec['name']}.log").open(
      "a", encoding="utf-8"
    )
    process = subprocess.Popen(
      command(spec),
      cwd=ROOT,
      stdout=log,
      stderr=subprocess.STDOUT,
      text=True,
    )
    jobs.append((spec, process, log))
    print(json.dumps({
      "event": "started", "phase": number,
      "campaign": spec["name"], "pid": process.pid,
    }), flush=True)
  records = []
  for spec, process, log in jobs:
    returncode = process.wait()
    log.close()
    records.append({
      "campaign": spec["name"], "returncode": returncode
    })
    print(json.dumps({
      "event": "completed", "phase": number, **records[-1]
    }), flush=True)
  return {
    "phase": number,
    "seconds": time.time() - started,
    "campaigns": records,
  }


def spec(
    name: str,
    modulus: int,
    target: int,
    *,
    width: int = 9,
    limit: int = 128,
    sources: str = "67,59,61",
    top_k: int = 8,
    bound: int = 8192,
    timeout: int = 180,
    workers: int = 3,
    threads: int = 4,
    memory: int = 8,
    seed: int,
) -> dict:
  return locals()


def main() -> None:
  phases = [
    [
      spec("ensemble_p71_k8_20260727", 71, 1, seed=96071),
      spec("ensemble_p73_k8_20260727", 73, 1, seed=96073),
      spec("ensemble_n81_k3_k8_20260727", 81, 3, seed=96083),
      spec("ensemble_n81_k9_k8_20260727", 81, 9, seed=96089),
    ],
    [
      spec(
        "ensemble_p71_k32_20260727", 71, 1,
        limit=64, top_k=32, timeout=600, seed=97071,
      ),
      spec(
        "ensemble_p73_k32_20260727", 73, 1,
        limit=64, top_k=32, timeout=600, seed=97073,
      ),
      spec(
        "ensemble_n81_k3_k32_20260727", 81, 3,
        limit=64, top_k=32, timeout=600, seed=97083,
      ),
      spec(
        "ensemble_n81_k9_k32_20260727", 81, 9,
        limit=64, top_k=32, timeout=600, seed=97089,
      ),
    ],
    [
      *[
        spec(
          f"ensemble_p{prime}_k8_20260727",
          prime, 1, seed=98000 + prime,
        )
        for prime in (79, 83, 89, 97)
      ],
    ],
    [
      *[
        spec(
          f"ensemble_n128_k{target}_k8_20260727",
          128, target,
          width=8, limit=32, sources="53",
          timeout=600, seed=99000 + target,
        )
        for target in (2, 4, 8, 16)
      ],
    ],
  ]
  summary = {
    "search": "restricted-ensemble-zero-auxiliary-schedule",
    "started": time.time(),
    "phases": [],
  }
  output = RESULTS / "restricted_ensemble_schedule_20260727.json"
  for number, phase in enumerate(phases, 1):
    summary["phases"].append(run_phase(number, phase))
    output.write_text(
      json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
  summary["completed"] = time.time()
  output.write_text(
    json.dumps(summary, indent=2) + "\n", encoding="utf-8"
  )


if __name__ == "__main__":
  main()
