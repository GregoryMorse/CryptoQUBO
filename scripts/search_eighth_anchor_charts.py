"""Finite LP-first tests of structurally seeded Z/8 state-compression charts."""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.eighth_state_geometry import EIGHTH_AXES
from scripts.eighth_anchor_charts import anchored_case
from scripts.search_counted_half_state_merges import contracted_case,search
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source_report,output,shard,seconds=150):
    if shard not in (0,1) or not 5<=seconds<=180:raise ValueError('finite two-shard anchor experiment required')
    saved=json.loads(source_report.read_text());base=contracted_case(source=saved['source'])
    proposals=[p for size in (1,2) for p in combinations(EIGHTH_AXES,size)][shard::2]
    started=time.monotonic();deadline=started+seconds;records=[];best=None;reason='finite_anchor_set_exhausted'
    def report():
        return dict(format='cryptoqubo.eighth-anchor-chart-search.v1',source=saved['source'],shard=shard,
                    proposals=proposals,records=records,best_verified_shared_leaf=best,
                    stop_reason=reason,seconds=time.monotonic()-started,public_catalog_mutated=False,
                    all_chart_UNSAT_claimed=False,uniform_linear_compiler_proved=False,
                    scope='Only these fully specified anchored source charts. No hidden old states retained. '
                          'No coefficient cap before feasibility; every new positive independently audited.')
    for anchors in proposals:
        if deadline-time.monotonic()<1:reason='deadline';break
        case=anchored_case(base,anchors)
        trial=search(case,min(15.,deadline-time.monotonic()),exact_ray_kernel=True)
        records.append(dict(anchors=anchors,digits=case.get('proposal_eighth_output_digits',case.get('eighth_output_digits')),
                            phase=case.get('proposal_eighth_affine_phase',case.get('eighth_affine_phase')),
                            chart_folding=case.get('state_chart_folding'),
                            selected_words=case['selected'],trial=trial))
        if trial['verified_shared_leaf']:
            best=dict(trial['verified_shared_leaf'],eighth_anchor_source_axes=tuple(anchors),
                      eighth_anchor_roles=case['eighth_anchor_roles'])
            reason='verified_smaller_shared_leaf'
        atomic_json(output,report())
        print(dict(anchors=anchors,target=trial['target_disjoint_variables'],status=trial['status'],
                   seconds=trial['seconds']),flush=True)
        if best:break
    result=report();atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--shard',type=int,choices=(0,1),required=True)
    p.add_argument('--seconds',type=float,default=150);a=p.parse_args();run(a.source_report,a.output,a.shard,a.seconds)
