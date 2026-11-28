"""Finite context-dependent replacement of six4096 states by three digits.

One RETAINED native bit selects a Z/4 code table. This is 33 counted
disjoint variables, no hidden removed-state control and no coefficient
cap in feasibility. Exact native-cube rejections precede any LP. A new
positive still needs integer recovery and a full restored shared audit.
"""
import argparse
from pathlib import Path
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.search_counted_half_state_merges import (
    contracted_case, contextual_quarter_cases, find_parity_cube_obstruction, search,
)
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source_report, output, seconds=150):
    if not 2 <= seconds <= 300:
        raise ValueError('finite contextual window deadline required')
    saved=json.loads(source_report.read_text()); base=contracted_case(source=saved['source'])
    removed={11,13,15,16,17,18}; controls=tuple(i for i in range(20) if i not in removed)
    started=time.monotonic(); deadline=started+seconds; records=[]; seen={}; duplicates=0
    best=None; stop='finite_grammar_exhausted'; completed_controls=[]; solver_calls=0
    def report():
        return dict(format='cryptoqubo.current4096-one-bit-context-quarter-codes.v1',
                    source=saved['source'], records=records, proposed_code_tables=128*len(controls),
                    completed_controls=completed_controls, controls=controls,
                    distinct_teachers_tested=len(records), duplicate_teachers_skipped=duplicates,
                    exact_cube_rejections=sum(r.get('cube_proof') is not None for r in records),
                    LP_search_calls=solver_calls, best_verified_shared_leaf=best,
                    stop_reason=stop, seconds=time.monotonic()-started,
                    target_disjoint_variables=33, public_catalog_mutated=False,
                    uniform_linear_recurrence_proved=False, all_representatives_UNSAT_claimed=False,
                    scope='Only a uniform residue-code table conditioned on one already retained native bit. '
                          'Other Boolean context functions and other state windows remain open.')
    for control in controls:
        for case in contextual_quarter_cases(base, control):
            if time.monotonic() >= deadline:
                stop='deadline'; break
            key=case['selected']
            if key in seen:
                duplicates+=1; continue
            index=len(records); seen[key]=index
            proof=find_parity_cube_obstruction(case)
            row=dict(control_source_axis=control, quarter_code=case['quarter_code'], cube_proof=proof)
            records.append(row)
            if proof is None:
                solver_calls+=1
                trial=search(case,min(8., max(.05,deadline-time.monotonic())))
                row['coefficient_search']=trial
                if trial['verified_shared_leaf']:
                    best=trial['verified_shared_leaf']; stop='verified_smaller_shared_leaf'; break
            if len(records) % 64 == 0:
                atomic_json(output,report())
        if stop != 'finite_grammar_exhausted':
            break
        completed_controls.append(control)
        print(dict(control=control, distinct_teachers=len(records), exact_cube_rejections=sum(r['cube_proof'] is not None for r in records),
                   LP_calls=solver_calls, seconds=time.monotonic()-started),flush=True)
    result=report(); atomic_json(output,result)
    print({k:result[k] for k in ('stop_reason','distinct_teachers_tested','duplicate_teachers_skipped','exact_cube_rejections','LP_search_calls','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-report',type=Path,required=True); p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=150); a=p.parse_args()
    run(a.source_report,a.output,a.seconds)
