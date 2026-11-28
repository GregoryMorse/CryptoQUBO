"""Matched offline tests of residue projection and tied-copy adapter folding."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.shared_crt import (
    carry_save_shared_crt_factoring_bqm, carry_save_shared_crt_witness,
)
from scripts.analyze_dwave_crt_factoring import _logical_metrics, _record
from scripts.analyze_dwave_single_leaf_factoring import _ideal_graph
from scripts.benchmark_dwave_matched_margins import certified_result
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.polish_streaming_fixed_leaf import atomic_json


PORTFOLIO = {
    24: (5, 59, 67, 1024),
    26: (5, 59, 67, 4096),
    32: (19, 59, 67, 81, 1024),
    40: (29, 47, 59, 67, 81, 4096),
    48: (17, 19, 29, 47, 59, 67, 81, 4096),
}
MODES = {
    "full_factor_unfolded": dict(fold_copies=False, project_factors=False, row_search=False),
    "full_factor_folded": dict(fold_copies=True, project_factors=False, row_search=False),
    "projected_folded": dict(fold_copies=True, project_factors=True, row_search=False),
    "projected_gauged": dict(fold_copies=True, project_factors=True, row_search=True),
    "projected_signed_carry": dict(fold_copies=True, project_factors=True, row_search=True,
                                   binding="signed-carry"),
    "projected_balanced_carry": dict(fold_copies=True, project_factors=True, row_search=True,
                                     binding="balanced-carry"),
    "projected_hybrid_carry": dict(fold_copies=True, project_factors=True, row_search=True,
                                   binding="hybrid-carry"),
}


def summarize(leaf):
    return {k: leaf[k] for k in ("modulus", "folded_pairs", "adapter_port_indices",
                                "neutral_taps", "leaf_degree")} | {
        "leaf_variables": len(leaf["code"]),
        "quotient_width": {side: len(p["quotient"]) for side, p in leaf["bindings"].items()},
        "row_multiplier": {side: p["multiplier"] for side, p in leaf["bindings"].items()},
        "signed_carry": {side: p.get("signed_carry") for side, p in leaf["bindings"].items()},
        "binding_choice": {side: p.get("signed_binding_choice") for side, p in leaf["bindings"].items()},
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bits", type=int, nargs="+", choices=PORTFOLIO, default=list(PORTFOLIO))
    p.add_argument("--seed", type=int, default=0xC0DEC0DE)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--embed", type=int, nargs="*", choices=PORTFOLIO, default=())
    p.add_argument("--modes", nargs="+", choices=MODES, default=list(MODES))
    p.add_argument("--timeout", type=int, choices=range(1, 16), default=7)
    args = p.parse_args()
    if args.output.exists() or not set(args.embed) <= set(args.bits):
        p.error("use a fresh output path and embed only built widths")
    graph, profile = _ideal_graph()
    report = dict(format="cryptoqubo.shared-crt-bound-adapter-comparison.v1",
                  sampling_submitted=False, hardware=asdict(profile),
                  target_seed=args.seed, records=[])
    for bits in args.bits:
        factors = deterministic_prime_pair(bits, args.seed)
        widths = tuple(v.bit_length() for v in factors)
        n = math.prod(factors)
        if any(math.gcd(n, m) != 1 for m in PORTFOLIO[bits]):
            raise ValueError("deterministic trial target is not a unit for this portfolio")
        for mode in args.modes:
            config = MODES[mode]
            bqm, meta = carry_save_shared_crt_factoring_bqm(n, *widths, PORTFOLIO[bits], **config)
            witness = carry_save_shared_crt_witness(meta, *factors)
            if set(witness) != set(bqm.variables) or bqm.energy(witness) != 0:
                raise AssertionError("complete factor witness failed")
            spin = bqm.spin
            row = dict(bits=bits, target=n, mode=mode, moduli=PORTFOLIO[bits], witness_verified=True,
                       max_ising_field=max(map(abs, spin.linear.values()), default=0),
                       max_ising_coupling=max(map(abs, spin.quadratic.values()), default=0),
                       leaves=[summarize(leaf) for leaf in meta["leaves"]], **_logical_metrics(bqm))
            if bits in args.embed and mode in ("full_factor_unfolded", "projected_gauged",
                                               "projected_signed_carry", "projected_balanced_carry",
                                               "projected_hybrid_carry"):
                trials = []
                for seed in (bits * 1000 + 11, bits * 1000 + 47):
                    trial = _record(bits, *factors, PORTFOLIO[bits], bqm, len(bqm.variables),
                                    graph, profile, seed=seed, timeout=args.timeout,
                                    threads=1, tries=2, chainlength_patience=17,
                                    max_no_improvement=12)
                    if trial["valid_embedding"] and trial["maximum_chain"] <= 11:
                        cert = certified_result(spin, trial["embedding"], graph, profile)
                        trial["certified_normalized_gap_floor"] = cert["normalized_certified_gap_floor"]
                    trials.append(trial)
                row["embedding_trials"] = trials
            report["records"].append(row)
            atomic_json(args.output, report)
            print(bits, mode, row["logical_variables"], row["logical_couplers"],
                  row["logical_maximum_degree"], row["maximum_abs_h"], row["maximum_abs_j"],
                  [(t["physical_qubits_used"], t["maximum_chain"],
                    t.get("certified_normalized_gap_floor")) for t in row.get("embedding_trials", [])],
                  flush=True)


if __name__ == "__main__":
    main()
