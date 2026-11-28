"""Small genuine-catalog control for reserve, cut carryover and start retention."""
from pathlib import Path
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import polish, physical_score, atomic_json


def run(cache, output):
    entry = load_modular_cache(cache)[3, 1, False]
    result = polish(3, 1, entry, output.with_suffix('.point.json'), timeout=8, threads=1, seed=1318)
    phases = result['attempts']
    integer = next(p for p in phases if p['integer'])
    relaxed = next(p for p in phases if not p['integer'])
    if (not result['score_excludes_constant'] or tuple(result['score']) != physical_score(result['coefficients'])
            or not integer.get('complete_verified_MIP_start_supplied_after_rows')
            or not integer.get('incumbent_saved_before_verification')
            or integer['initial_active_rows'] < relaxed['active_rows']
            or result['verification']['status'] != 'verified'):
        raise ValueError('repaired streaming-polisher control failed')
    atomic_json(output, dict(status='repaired_polisher_budget_physical_objective_cut_carry_and_start_controls_passed', point=result))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.cache, a.output)
