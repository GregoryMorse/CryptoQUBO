"""Rebuild the finite four-output projection with an exact parent ratio."""
from copy import deepcopy
from pathlib import Path
import argparse
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import metrics


def run(source,output):
    data=json.loads(source.read_text());case=data['best_case'];record=deepcopy(case['cell'])
    if record['outputs']!=4:raise ValueError('explicit four-output projection required')
    record['exact_parent_ratio_repair']=True
    built=compile_record(record,exact_local_minimum=True);f=built['disjoint_leaf'];l=f['left_basis'];r=f['right_basis']
    physical=dict(variables=f['existing_variables'],coefficients=f['coefficients'],
        left_weights=(*l,*([0]*len(r))),right_weights=(*([0]*len(l)),*r))
    result=dict(format='cryptoqubo.ratio-repaired-six-star-projection.v1',source=source.as_posix(),
        status='verified_exact_ratio_repair',cell=record,compiled=built,disjoint_metrics=metrics(physical),
        old_multiplier=case['compiled']['parent_penalty_multiplier'],new_multiplier=built['parent_penalty_multiplier'],
        uniform_linear_compiler_proved=False,public_catalog_mutated=False)
    atomic_json(output,result)
    print(dict(variables=f['existing_variables'],old_multiplier=result['old_multiplier'],new_multiplier=result['new_multiplier'],**result['disjoint_metrics']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source,a.output)
