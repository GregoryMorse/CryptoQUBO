"""Seek strict coefficient improvements only after existing integer feasibility."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.lazy_coefficient_polish import polish
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh strict incumbent refinement required')
    started=time.monotonic();report=dict(status='strict_verified_incumbent_polish_running',
        source_catalog_sha256=EXPECTED,records=[],verified_candidates=[],catalog_mutated=False,
        coefficient_cap_before_feasibility=False,
        scope='Current verified integer zero faces only. Strict post-feasibility targets; timeouts are not optimality proofs.')
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for m in(43,49,59,61):
            parent=copy.deepcopy(compile_shared_inverse_leaf(m));parent['verification'],parent['independent_scalar_audit']=audit(parent)
            old=metrics(parent);result=polish(parent,env,seconds=35,coefficient_target=old['maxQ']-1)
            point=result['candidate'];point['verification'],point['independent_scalar_audit']=audit(point)
            row=dict(modulus=m,parent_fingerprint=inverse_leaf_fingerprint(parent),source_metrics=old,
                     strict_post_feasibility_target=old['maxQ']-1,result=result)
            report['records'].append(row)
            if shared_leaf_rank(point)<shared_leaf_rank(parent):
                path=output.parent/f'private_polish_{m}.json';atomic_json(path,point)
                report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                    variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                    independent_admission_STILL_required=True))
            print('STRICT_INCUMBENT_POLISH',m,old['maxQ'],metrics(point)['maxQ'],result['status'],flush=True)
            atomic_json(output,report)
    report.update(status='strict_verified_incumbent_polish_finished',seconds=time.monotonic()-started)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
