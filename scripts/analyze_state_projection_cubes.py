"""Replay current finite state projections with native three-bit cube trades.

This is an exact, sufficient obstruction to quadratic separation with the
specified required zeros. It is NOT a Sidon condition or a lower bound for
all representative choices. No numerical optimization is used here.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.search_counted_half_state_merges import (
    contracted_case, parity_case, quarter_window_cases, find_parity_cube_obstruction,
)
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source_report, output):
    saved=json.loads(source_report.read_text()); base=contracted_case(source=saved['source'])
    cases=[parity_case(base, group) for size in (2,3) for group in combinations((16,17,18),size)]
    for digits in ((1,2),(1,1,2),(1,1,2,2)):
        cases.extend(quarter_window_cases(base, digits))
    records=[]; started=time.monotonic()
    for case in cases:
        before=time.monotonic(); proof=find_parity_cube_obstruction(case)
        records.append(dict(merged_axes=case['merged_axes'], quarter_output_digits=case.get('quarter_output_digits'),
                            quarter_code=case.get('quarter_code'), core_variables=case['width'],
                            target_disjoint_variables=16+case['width'], exact_cube_proof=proof,
                            recognition_seconds=time.monotonic()-before))
    result=dict(format='cryptoqubo.current4096-native-parity-cube-census.v1', records=records,
                exact_cube_obstructions=sum(r['exact_cube_proof'] is not None for r in records),
                tested=len(records), seconds=time.monotonic()-started,
                source=saved['source'], source_report=str(source_report),
                no_optimization_solver_used=True, public_catalog_mutated=False,
                all_transversal_UNSAT_claimed=False, uniform_linear_recurrence_proved=False,
                scope='Only these fixed projected teachers. Every certificate checks disjoint coordinate blocks, '
                      'four required zeros, and four arithmetic-invalid opposite vertices. No naked Sidon/affine collision prunes.')
    atomic_json(output,result)
    print({k:result[k] for k in ('tested','exact_cube_obstructions','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-report',type=Path,required=True); p.add_argument('--output',type=Path,required=True)
    a=p.parse_args(); run(a.source_report,a.output)
