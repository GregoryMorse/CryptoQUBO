#!/usr/bin/env python3
"""Run a resumable, resource-bounded schedule of exact aux=0 campaigns."""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "research_results" / "fixed_modular_qubo"
RUNNER = ROOT / "scripts" / "run_direct_zero_aux_frontier.py"
RANKER = ROOT / "scripts" / "rank_quadratic_radices.py"


def ranking_path(modulus: int, target: int, width: int) -> Path:
  return RESULTS / (
    f"ranked-n{modulus}-k{target}-w{width}-top128.json"
  )


def ensure_ranking(modulus: int, target: int, width: int) -> Path:
  path = ranking_path(modulus, target, width)
  try:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if len(payload.get("radices", ())) >= 128:
      return path
  except (OSError, json.JSONDecodeError):
    pass
  subprocess.run([
    sys.executable,
    str(RANKER),
    str(modulus),
    "--target", str(target),
    "--width", str(width),
    "--limit", "128",
    "--prefilter-limit", "4096",
    "--output", str(path),
  ], cwd=ROOT, check=True)
  return path


def campaign_command(spec: dict) -> list[str]:
  ranking = (
    RESULTS / "ranked-p71-w9-top256.json"
    if spec.get("ranking") == "p71"
    else ensure_ranking(
      spec["modulus"], spec["target"], spec["width"]
    )
  )
  output = RESULTS / spec["name"]
  return [
    sys.executable,
    str(RUNNER),
    str(spec["modulus"]),
    "--target", str(spec["target"]),
    "--ranking", str(ranking),
    "--limit", str(spec["limit"]),
    "--source-modulus", str(spec["source_modulus"]),
    "--source-target", str(spec.get("source_target", 1)),
    "--coefficient-bound", str(spec["coefficient_bound"]),
    "--selector-formulation", "mobius-energy",
    "--workers", str(spec["workers"]),
    "--threads-per-worker", str(spec["threads"]),
    "--timeout", str(spec["timeout"]),
    "--soft-memory-limit-gb", str(spec["memory_gb"]),
    "--seed", str(spec["seed"]),
    "--output-directory", str(output),
  ]


def run_phase(number: int, specs: list[dict]) -> dict:
  processes = []
  started = time.time()
  for spec in specs:
    log_path = RESULTS / f"{spec['name']}.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log = log_path.open("a", encoding="utf-8")
    process = subprocess.Popen(
      campaign_command(spec),
      cwd=ROOT,
      stdout=log,
      stderr=subprocess.STDOUT,
      text=True,
    )
    processes.append((spec, process, log))
    print(
      json.dumps({
        "event": "started",
        "phase": number,
        "campaign": spec["name"],
        "pid": process.pid,
      }),
      flush=True,
    )
  records = []
  for spec, process, log in processes:
    returncode = process.wait()
    log.close()
    records.append({
      "campaign": spec["name"],
      "returncode": returncode,
    })
    print(
      json.dumps({
        "event": "completed",
        "phase": number,
        **records[-1],
      }),
      flush=True,
    )
  return {
    "phase": number,
    "seconds": time.time() - started,
    "campaigns": records,
  }


def main() -> None:
  phases = [
    [
      {
        "name": "mobius_deep_p71_20260727",
        "modulus": 71, "target": 1, "width": 9, "ranking": "p71",
        "limit": 32, "source_modulus": 67,
        "coefficient_bound": 8192, "timeout": 900,
        "workers": 4, "threads": 4, "memory_gb": 8, "seed": 84000,
      },
      {
        "name": "mobius_p73_20260727",
        "modulus": 73, "target": 1, "width": 9,
        "limit": 64, "source_modulus": 67,
        "coefficient_bound": 8192, "timeout": 300,
        "workers": 3, "threads": 4, "memory_gb": 8, "seed": 85000,
      },
      {
        "name": "mobius_n81_k3_20260727",
        "modulus": 81, "target": 3, "width": 9,
        "limit": 64, "source_modulus": 67,
        "coefficient_bound": 8192, "timeout": 300,
        "workers": 3, "threads": 4, "memory_gb": 8, "seed": 86000,
      },
      {
        "name": "mobius_n81_k9_20260727",
        "modulus": 81, "target": 9, "width": 9,
        "limit": 64, "source_modulus": 67,
        "coefficient_bound": 8192, "timeout": 300,
        "workers": 2, "threads": 4, "memory_gb": 8, "seed": 87000,
      },
    ],
    [
      {
        "name": "mobius_p79_20260727",
        "modulus": 79, "target": 1, "width": 9,
        "limit": 64, "source_modulus": 67,
        "coefficient_bound": 8192, "timeout": 300,
        "workers": 3, "threads": 3, "memory_gb": 8, "seed": 88000,
      },
      {
        "name": "mobius_p83_20260727",
        "modulus": 83, "target": 1, "width": 9,
        "limit": 64, "source_modulus": 67,
        "coefficient_bound": 8192, "timeout": 300,
        "workers": 3, "threads": 3, "memory_gb": 8, "seed": 89000,
      },
      *[
        {
          "name": f"mobius_n128_k{target}_20260727",
          "modulus": 128, "target": target, "width": 8,
          "limit": 32, "source_modulus": 53,
          "coefficient_bound": 8192, "timeout": 600,
          "workers": 2, "threads": 3, "memory_gb": 8,
          "seed": 90000 + target,
        }
        for target in (2, 4, 8, 16)
      ],
    ],
    [
      *[
        {
          "name": f"mobius_p{prime}_20260727",
          "modulus": prime, "target": 1, "width": 9,
          "limit": 64, "source_modulus": 67,
          "coefficient_bound": 8192, "timeout": 300,
          "workers": 3, "threads": 4, "memory_gb": 8,
          "seed": 91000 + prime,
        }
        for prime in (89, 97, 101, 103)
      ],
    ],
    [
      {
        "name": "mobius_deeper_p71_20260727",
        "modulus": 71, "target": 1, "width": 9, "ranking": "p71",
        "limit": 16, "source_modulus": 67,
        "coefficient_bound": 32768, "timeout": 1800,
        "workers": 4, "threads": 4, "memory_gb": 10, "seed": 92000,
      },
      {
        "name": "mobius_deeper_n81_k3_20260727",
        "modulus": 81, "target": 3, "width": 9,
        "limit": 16, "source_modulus": 67,
        "coefficient_bound": 32768, "timeout": 1800,
        "workers": 4, "threads": 4, "memory_gb": 10, "seed": 93000,
      },
      {
        "name": "mobius_deeper_n81_k9_20260727",
        "modulus": 81, "target": 9, "width": 9,
        "limit": 16, "source_modulus": 67,
        "coefficient_bound": 32768, "timeout": 1800,
        "workers": 4, "threads": 4, "memory_gb": 10, "seed": 94000,
      },
    ],
  ]
  summary = {
    "search": "mobius-zero-auxiliary-schedule",
    "started": time.time(),
    "phases": [],
  }
  summary_path = RESULTS / "mobius_schedule_20260727.json"
  for number, phase in enumerate(phases, 1):
    summary["phases"].append(run_phase(number, phase))
    summary_path.write_text(
      json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
  summary["completed"] = time.time()
  summary_path.write_text(
    json.dumps(summary, indent=2) + "\n", encoding="utf-8"
  )


if __name__ == "__main__":
  main()
