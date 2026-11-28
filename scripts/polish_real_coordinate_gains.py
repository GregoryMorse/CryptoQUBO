"""Polish newly VERIFIED17-port prime59/61 projection leaves, never fake seeds."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.lazy_coefficient_polish import polish
from scripts.refreshed_count_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    import gurobipy as gp
    source=ROOT/'research_results/compact_campaign_20261001/round2432/exact_vertices.json';data=json.loads(source.read_bytes())
    if output.exists() or sha(SHARED_CATALOG)!=EXPECTED or data['source_catalog_sha256']!=EXPECTED:
        raise ValueError('fresh epoch and source-bound verified integer candidates required')
    selected=[]
    for modulus in sorted({r['modulus'] for r in data['verified_candidates']}):
        rows=sorted([r for r in data['verified_candidates'] if r['modulus']==modulus],key=lambda r:(r['metrics']['maxQ'],r['metrics']['nnz'],r['metrics']['L1']))
        selected.extend(rows[:3])
    if not selected:raise ValueError('verified positive seeds required before coefficient polishing')
    started=time.monotonic();report=dict(status='new_variable_gain_coefficient_polish_running',source_catalog_sha256=EXPECTED,
        source_recovery_sha256=sha(source),records=[],best_private_by_modulus={},verified_candidates=[],catalog_mutated=False)
    best={};atomic_json(output,report)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        for row in selected:
            path=ROOT/row['path'];seed=json.loads(path.read_bytes())
            if inverse_leaf_fingerprint(seed)!=row['fingerprint']:raise ValueError('verified seed material changed')
            result=polish(seed,env,seconds=25);report['records'].append(dict(source_path=row['path'],source_sha256=sha(path),result=result))
            point=result['candidate'];m=point['modulus'];candidate=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(candidate,point)
            item=dict(path=candidate.relative_to(ROOT).as_posix(),modulus=m,variables=point['variables'],
                fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),independent_admission_STILL_required=True)
            report['verified_candidates'].append(item)
            if m not in best or shared_leaf_rank(point)<shared_leaf_rank(best[m]):best[m]=point;report['best_private_by_modulus'][str(m)]=item
            atomic_json(output,report)
            print('NEW_COORDINATE_POLISH',m,result['source_metrics']['maxQ'],metrics(point)['maxQ'],flush=True)
    report.update(status='verified_new_coordinate_points_polished_NEED_admission',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private polish changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
