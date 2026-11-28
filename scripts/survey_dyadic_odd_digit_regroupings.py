"""Finite arithmetic census of changed ANY-unit partitions at width ten.

Odd multiples of the repeated m/8 digit have identical quadratic features
and carry predicates, but not identical unit partitions. This is not a
separator construction: partial numeric points are never catalog entries.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_dyadic_controller_coupled_sat_lp import make_all_physical_case,all_physical_seed
from scripts.generate_dyadic_parity_cube_cuts import cube_context
from scripts.probe_dyadic_repeated_input_lift import required
from scripts.polish_streaming_fixed_leaf import atomic_json


def survey(parent,source):
    if parent['modulus']!=512 or parent['variables']!=12:
        raise ValueError('bounded width-nine twelve-coordinate parent required')
    started=time.monotonic();base=make_all_physical_case(parent,1,False);rows=[]
    for multiplier in range(1,16,2):
        case=make_all_physical_case(parent,1,False,digit_multiplier=multiplier);g=case['g']
        if not (np.array_equal(g['matrix'],base['g']['matrix']) and
                np.array_equal(g['parent_rows'],base['g']['parent_rows']) and
                np.array_equal(case['transition'],base['transition'])):
            raise AssertionError('unchanged coefficient cone claim failed')
        context=cube_context(case);available=context['admissible']
        partition=tuple(tuple(map(int,group)) for group in case['groups'].values())
        row=dict(multiplier=multiplier,new_digit=case['additions'][0],
            physical_variables=14,quadratic_features=106,unit_groups=512,
            arithmetic_admissible_phases=available.bit_count(),
            group_partition_sha256=hashlib.sha256(repr(partition).encode()).hexdigest(),
            identical_quadratic_features_and_carry=True)
        if available:
            q,phase,rhs,groups,selected,covered=all_physical_seed(case,source)
            energy=g['matrix'].astype(float) @ q
            invalid=case['case']['reduced']['invalid_matrix'].astype(float) @ q
            feasible=bool(np.all(energy>=rhs-1e-7) and np.all(invalid>=1-1e-7))
            row.update(seed_phase=phase,seed_numeric_covered_groups=int(covered.sum()),
                seed_feasible_in_current_phase=feasible,
                seed_phase_regrouping_was_required=case['seed_phase_regrouping_was_required'],
                minimum_semantic_slack=float(np.min(energy-required(case,phase))),
                minimum_invalid_slack=float(np.min(invalid-1)))
        rows.append(row)
        del context,case
    return dict(format='cryptoqubo.odd-digit-unit-partition-survey.v1',results=rows,
        odd_multiplier_period=16,complete_odd_multiplier_census=True,
        public_catalog_mutated=False,partial_numeric_points_are_not_catalog_entries=True,
        coefficient_solver_invoked=False,uniform_linear_recurrence_proved=False,
        seconds=time.monotonic()-started)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path,required=True)
    parser.add_argument('--index',type=int,required=True)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    parent=json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate']
    record=survey(parent,json.loads(args.source.read_text()));atomic_json(args.output,record)
    print({k:record[k] for k in ('results','seconds')},flush=True)
