"""Measure shared signed factor folds for CRT leaves of compatible orders."""

import argparse
from functools import lru_cache
from itertools import combinations
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.shared_crt import (
    _build, carry_save_shared_crt_witness,
    possible_residue_packets,
)
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.analyze_dwave_crt_factoring import _logical_metrics
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.polish_streaming_fixed_leaf import atomic_json


def choose(proposals, moduli):
    keys = {m: 1 << i for i, m in enumerate(moduli)}
    menu = tuple((sum(keys[m] for m in p["group"]), p)
                 for p in proposals if p["saving"] > 0)

    @lru_cache(None)
    def reach(i, used):
        if i == len(menu):
            return 0, ()
        mask, entry = menu[i]
        best = reach(i+1, used)
        if mask & used:
            return best
        tail, rest = reach(i+1, used | mask)
        rival = tail + entry["saving"], (i, *rest)
        return rival if rival[0] > best[0] else best

    _, ids = reach(0, 0)
    return tuple((menu[i][1]["stride"], menu[i][1]["sign"], menu[i][1]["group"]) for i in ids)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--max-stride", type=int, default=18)
    p.add_argument("--limit", type=int, default=20, choices=range(1, 41))
    p.add_argument("--binding", choices=("carry-save", "hybrid-carry"), default="hybrid-carry")
    a = p.parse_args()
    source = json.loads(a.reference.read_bytes())
    if len(source["records"]) != 1 or a.output.exists():
        p.error("single reference row and fresh artifact required")
    row = source["records"][0]
    bits, moduli = row["bits"], row["moduli"]
    factors = deterministic_prime_pair(bits, 0xC0DEC0DE)
    target, widths = math.prod(factors), tuple(v.bit_length() for v in factors)
    if target != row["target"]:
        raise ValueError("expected a matched deterministic target")
    opts = dict(coefficient_cap=64, fold_copies=True, project_factors=True, row_search=True,
                binding=a.binding)
    loader = lru_cache(maxsize=len(moduli))(compile_shared_inverse_leaf)
    opts["unit_loader"] = loader
    candidates = {}
    for stride, sign, group in possible_residue_packets(moduli, a.max_stride):
        for count in range(len(group), 1, -1):
            for subset in combinations(group, count):
                candidates.setdefault(subset, (stride, sign))
    order = sorted(candidates, key=lambda group: (candidates[group][0] / (len(group)-1), group))
    order = order[:a.limit]
    costs = {m: len(_build(target, *widths, (m,), require_full_coverage=False,
                          index_witnesses=False, **opts)[0].variables)
             for m in sorted({m for group in order for m in group})}
    trials = []
    for group in order:
        stride, sign = candidates[group]
        bqm, _ = _build(target, *widths, group, require_full_coverage=False,
                        residue_packets=((stride, sign, group),), index_witnesses=False, **opts)
        trial = dict(group=group, stride=stride, sign=sign, ungrouped=sum(costs[m] for m in group),
                     grouped=len(bqm.variables))
        trial["saving"] = trial["ungrouped"] - trial["grouped"]
        trials.append(trial)
        print("TRIAL", stride, sign, group, trial["saving"], flush=True)
    selected = choose(trials, moduli)
    report = dict(target=target, bits=bits, moduli=moduli, binding=a.binding, trials=trials,
                  stride_limit=a.max_stride, trial_limit=a.limit, selected=selected,
                  sampling_submitted=False)
    for label, packets in (("baseline", ()), ("grouped", selected)):
        bqm, meta = _build(target, *widths, moduli, residue_packets=packets,
                           require_full_coverage=True, **opts)
        witness = carry_save_shared_crt_witness(meta, *factors)
        if set(witness) != set(bqm.variables) or bqm.energy(witness) != 0:
            raise ValueError("shared packet factor witness failed")
        report[label] = _logical_metrics(bqm)
        report[label]["witness_verified"] = True
    atomic_json(a.output, report)
    print(bits, len(trials), selected, report["baseline"]["logical_variables"],
          report["grouped"]["logical_variables"], flush=True)


if __name__ == "__main__":
    main()
