#!/usr/bin/env python3
"""Measure exact and numerical Fourier sparsity of constructed mothers.

The antipodal law forces every even Fourier frequency to vanish.  Those zeros
are reported separately from additional exact zeros, which are certified by
cyclotomic divisibility of the integer sign polynomial.  Energy concentration
and entropy are compared with deterministic random antipodal sequences so a
forced half-spectrum is not mistaken for compression.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import sys

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))


def exact_zero_frequencies(signs: tuple[int, ...]) -> tuple[int, ...]:
  x = sp.Symbol("x")
  polynomial = sp.Poly(sum(value * x**index for index, value in enumerate(signs)), x)
  length = len(signs)
  zeros = []
  for frequency in range(length):
    order = 1 if frequency == 0 else length // math.gcd(length, frequency)
    if polynomial.rem(sp.Poly(sp.cyclotomic_poly(order, x), x)).is_zero:
      zeros.append(frequency)
  return tuple(zeros)


def numerical_metrics(signs: tuple[int, ...]) -> dict:
  spectrum = np.fft.fft(np.asarray(signs, dtype=float))
  power = np.abs(spectrum) ** 2
  total = float(power.sum())
  probabilities = power / total
  positive = probabilities[probabilities > 1e-15]
  entropy = -float(np.sum(positive * np.log(positive)))
  allowed = len(signs) // 2
  ordered = np.sort(probabilities)[::-1]
  return {
    "top_energy_fractions": {
      str(count): float(ordered[:count].sum())
      for count in (1, 2, 4, 8)
      if count <= len(ordered)
    },
    "normalized_entropy_over_antipodal_support": (
      entropy / math.log(allowed) if allowed > 1 else 0.0
    ),
    "effective_support": math.exp(entropy),
    "maximum_magnitude": float(np.abs(spectrum).max()),
  }


def analyze(path: Path, samples: int, seed: int) -> dict:
  payload = json.loads(path.read_text(encoding="utf-8"))
  period = int(payload["prime"]) - 1
  tied = tuple(map(int, payload["tied_coordinates"]))
  offsets = tuple(map(int, payload["offsets"]))
  if not tied or offsets[0] != 0:
    raise ValueError("the first tied coordinate must expose the mother at shift zero")
  words = tuple(tuple(map(int, word)) for word in payload["left_codewords_by_exponent"])
  if len(words) != period:
    raise ValueError("codeword table does not span the multiplicative cycle")
  bits = tuple(word[tied[0]] for word in words)
  signs = tuple(1 if bit == 0 else -1 for bit in bits)
  half = period // 2
  if any(signs[index + half] != -signs[index] for index in range(half)):
    raise ValueError("mother does not satisfy the antipodal half-period law")
  for coordinate, offset in zip(tied, offsets):
    if any(
        words[phase][coordinate] != bits[(phase + offset) % period]
        for phase in range(period)
    ):
      raise ValueError("tied coordinate is not the declared mother shift")

  zeros = exact_zero_frequencies(signs)
  forced = tuple(range(0, period, 2))
  additional = tuple(frequency for frequency in zeros if frequency % 2)
  metrics = numerical_metrics(signs)

  generator = random.Random(seed)
  null_top4 = []
  null_entropy = []
  for _ in range(samples):
    first = tuple(generator.choice((-1, 1)) for _ in range(half))
    random_signs = first + tuple(-value for value in first)
    random_metrics = numerical_metrics(random_signs)
    null_top4.append(random_metrics["top_energy_fractions"]["4"])
    null_entropy.append(
      random_metrics["normalized_entropy_over_antipodal_support"]
    )

  def percentile(values, observed):
    return sum(value <= observed for value in values) / len(values)

  return {
    "source": path.as_posix(),
    "prime": payload["prime"],
    "basis": payload["basis"],
    "tied_coordinates": tied,
    "offsets": offsets,
    "period": period,
    "mother_bits": bits,
    "mother_sha256": hashlib.sha256(bytes(bits)).hexdigest(),
    "binary_linear_complexity": None,
    "exact_zero_frequencies": zeros,
    "forced_even_zero_frequencies": forced,
    "additional_exact_odd_zero_frequencies": additional,
    "additional_exact_zero_count": len(additional),
    **metrics,
    "random_antipodal_null": {
      "samples": samples,
      "seed": seed,
      "top4_energy_percentile": percentile(
        null_top4, metrics["top_energy_fractions"]["4"]
      ),
      "entropy_percentile": percentile(
        null_entropy, metrics["normalized_entropy_over_antipodal_support"]
      ),
      "top4_energy_mean": float(np.mean(null_top4)),
      "entropy_mean": float(np.mean(null_entropy)),
    },
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("inputs", type=Path, nargs="+")
  parser.add_argument("--samples", type=int, default=10000)
  parser.add_argument("--seed", type=int, default=37001)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.samples < 1:
    raise ValueError("samples must be positive")
  records = [
    analyze(path, args.samples, args.seed + index)
    for index, path in enumerate(args.inputs)
  ]
  # Import here to keep the exact sequence audit's implementation canonical.
  from scripts.analyze_inverse_pair_codebooks import berlekamp_massey
  for record in records:
    record["binary_linear_complexity"] = berlekamp_massey(
      record["mother_bits"]
    )
  result = {
    "format": "cryptoqubo.cyclic-mother-spectrum.v1",
    "records": records,
    "unique_mother_count": len({
      record["mother_sha256"] for record in records
    }),
    "interpretation": (
      "Even-frequency zeros are forced by antipodality. Additional exact odd "
      "zeros or unusually concentrated allowed-frequency energy would be "
      "evidence for further spectral compression; their absence only rejects "
      "this probe, not all compact descriptions."
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
