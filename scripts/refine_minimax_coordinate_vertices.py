"""Recover exact low-norm vertices before further bounded integer polishing."""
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
    source=ROOT/'research_results/compact_campaign_20261001/round2434/polish.json';data=json.loads(source.read_bytes())
    if output.exists() or sha(SHARED_CATALOG)!=EXPECTED or data['source_catalog_sha256']!=EXPECTED:
        raise ValueError('source-bound integer incumbents and fresh epoch required')
    selected=[]
    for m in (59,61):
        rows=sorted([r for r in data['verified_candidates'] if r['modulus']==m],key=lambda r:(r['metrics']['maxQ'],r['metrics']['L1']))
        selected.extend(rows[:1] if m==59 else rows[:3])
    started=time.monotonic();best={};report=dict(status='exact_minimax_recovery_running',source_catalog_sha256=EXPECTED,
        source_polish_sha256=sha(source),records=[],verified_candidates=[],best_private_by_modulus={},catalog_mutated=False)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        for row in selected:
            sourcepoint=ROOT/row['path'];point=json.loads(sourcepoint.read_bytes())
            if inverse_leaf_fingerprint(point)!=row['fingerprint']:raise ValueError('verified incumbent changed')
            result=polish(point,env,seconds=25);report['records'].append(dict(source_path=row['path'],source_sha256=sha(sourcepoint),result=result))
            candidate=result['candidate'];m=candidate['modulus'];path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,candidate)
            item=dict(path=path.relative_to(ROOT).as_posix(),modulus=m,variables=candidate['variables'],
                fingerprint=inverse_leaf_fingerprint(candidate),metrics=metrics(candidate),independent_admission_STILL_required=True)
            report['verified_candidates'].append(item)
            if m not in best or shared_leaf_rank(candidate)<shared_leaf_rank(best[m]):best[m]=candidate;report['best_private_by_modulus'][str(m)]=item
            atomic_json(output,report)
            print('EXACT_MINIMAX_COORDINATE',m,result['source_metrics']['maxQ'],metrics(candidate)['maxQ'],flush=True)
    report.update(status='verified_minimax_coordinate_points_NEED_admission',seconds=time.monotonic()-started)
    if sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('private minimax recovery changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
