"""Feasibility-first complete normalized uniform Z/4 window-code grammar.

All nonzero quarter weights at output widths2..4 normalize to weights1/2
with an affine phase. Enumerate those phases and all uniform residue codes
up to permutations of equal weights. Keep all offsets counted. Native-cube
obstructions precede LP; no coefficient bound precedes feasibility.
"""
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.search_counted_half_state_merges import (
    contracted_case, quarter_window_cases, normalized_quarter_grammar, find_parity_cube_obstruction, search,
)
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source_report,output,seconds=180):
    if not 2 <= seconds <= 300:
        raise ValueError('finite complete-grammar deadline required')
    saved=json.loads(source_report.read_text()); base=contracted_case(source=saved['source'])
    grammar=list(normalized_quarter_grammar()); records=[]; completed=[]; best=None; lp_calls=0
    started=time.monotonic(); deadline=started+seconds; reason='finite_grammar_exhausted'
    def report():
        return dict(format='cryptoqubo.complete-uniform-quarter-window-grammar.v1',source=saved['source'],
                    records=records, completed_radix_phases=completed, proposed_radix_phases=grammar,
                    tested_uniform_teachers=len(records), exact_cube_rejections=sum(r['cube_proof'] is not None for r in records),
                    LP_search_calls=lp_calls,best_verified_shared_leaf=best,stop_reason=reason,
                    seconds=time.monotonic()-started, public_catalog_mutated=False,
                    all_radix_UNSAT_claimed=False, uniform_linear_recurrence_proved=False,
                    scope='Only this six-state source window and uniform four-residue code tables. '
                          'All nonzero quarter output weights at widths2..4 are covered up to output complements/permutations '
                          'if every proposed radix/phase is completed. Other representatives and retained-state changes remain open.')
    for digits,phase in grammar:
        count=0
        for case in quarter_window_cases(base,digits,affine_phase=phase):
            if time.monotonic()>=deadline:
                reason='deadline';break
            proof=find_parity_cube_obstruction(case)
            row=dict(output_digits=digits,affine_phase=phase,quarter_code=case['quarter_code'],
                     target_disjoint_variables=16+case['width'],cube_proof=proof)
            records.append(row);count+=1
            if proof is None:
                lp_calls+=1
                trial=search(case,min(8.,max(.05,deadline-time.monotonic())))
                row['coefficient_search']=trial
                if trial['verified_shared_leaf']:
                    best=trial['verified_shared_leaf'];reason='verified_smaller_shared_leaf';break
        if reason!='finite_grammar_exhausted':
            break
        completed.append(dict(digits=digits,phase=phase,uniform_codes_tested=count))
        atomic_json(output,report())
        print(dict(digits=digits,phase=phase,tested=count,total=len(records),LP_calls=lp_calls,
                   seconds=time.monotonic()-started),flush=True)
    result=report();atomic_json(output,result)
    print({k:result[k] for k in ('stop_reason','tested_uniform_teachers','exact_cube_rejections','LP_search_calls','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source-report',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=180);a=p.parse_args()
    run(a.source_report,a.output,a.seconds)
