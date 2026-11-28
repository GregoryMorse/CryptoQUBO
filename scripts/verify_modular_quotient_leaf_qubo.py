#!/usr/bin/env python3
"""Exhaustively verify stored quotient/log modular-leaf certificates."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.modular_quotient_leaf import (
  load_modular_quotient_leaf_certificate,
  verify_modular_quotient_leaf_certificate,
)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificates", type=Path, nargs="+")
  args = parser.parse_args()
  failed = False
  for path in args.certificates:
    payload = load_modular_quotient_leaf_certificate(path)
    valid, message = verify_modular_quotient_leaf_certificate(payload)
    print(f"{path}: {'PASS' if valid else 'FAIL'}: {message}", flush=True)
    failed |= not valid
  if failed:
    raise SystemExit(1)


if __name__ == "__main__":
  main()
