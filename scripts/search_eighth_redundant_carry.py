"""Finite feasibility-first tests of source-aware redundant carry charts."""
from itertools import product
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.eighth_redundant_carry_charts import redundant_carry_case
from scripts.search_counted_half_state_merges import contracted_case,search
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source_report,output,shard,seconds=150):
    if shard not in (0,1) or not 5<=seconds<=180:raise ValueError('finite carry-code shard required')
    saved=json.loads(source_report.read_text());base=contracted_case(source=saved['source'])
    proposals=[(weights,context) for weights in product((1,3),repeat=2) for context in range(20)][shard::2]
    started=time.monotonic();deadline=started+seconds;records=[];best=None;reason='finite_structured_carry_set_exhausted'
    def report():
        return dict(format='cryptoqubo.eighth-redundant-carry-search.v1',source=saved['source'],shard=shard,
                    proposals=proposals,records=records,best_verified_shared_leaf=best,
                    stop_reason=reason,seconds=time.monotonic()-started,public_catalog_mutated=False,
                    uniform_linear_compiler_proved=False,global_radix_UNSAT_claimed=False,
                    scope='Only these explicitly constructed source-aware carry charts; '
                          'no old unretained states are emitted and no coefficient cap precedes feasibility.')
    for weights,context in proposals:
        if deadline-time.monotonic()<1:reason='deadline';break
        case=redundant_carry_case(base,context,weights)
        trial=search(case,min(15.,deadline-time.monotonic()),exact_ray_kernel=True)
        records.append(dict(odd_weights=weights,context_axis=context,chart_folding=case['state_chart_folding'],
                            selected_words=case['selected'],trial=trial))
        if trial['verified_shared_leaf']:
            best=dict(trial['verified_shared_leaf'],eighth_carry_context_source_axis=context,
                      eighth_carry_odd_weights=weights,eighth_carry_roles=case['eighth_carry_roles'])
            reason='verified_smaller_shared_leaf'
        atomic_json(output,report())
        print(dict(odd_weights=weights,context=context,target=trial['target_disjoint_variables'],
                   status=trial['status'],seconds=trial['seconds']),flush=True)
        if best:break
    result=report();atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--shard',type=int,choices=(0,1),required=True)
    p.add_argument('--seconds',type=float,default=150);a=p.parse_args();run(a.source_report,a.output,a.shard,a.seconds)
