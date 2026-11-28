"""After exact feasibility, target the best new witness sections below incumbents."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.lazy_coefficient_polish import polish
from scripts.coordinate_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable post-feasibility targeted polish required')
    source=ROOT/'research_results/compact_campaign_20261001/round2460/orbits.json';saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or saved['status']!='seeded_orbit_private_gains_NEED_admission':
        raise ValueError('completed source-bound integer-feasible orbit candidates required')
    best={59:compile_shared_inverse_leaf(59)}
    records=[r for r in saved['verified_candidates']if r['modulus']==61]
    chosen=min(records,key=lambda r:(r['metrics']['maxQ'],r['metrics']['nnz'],r['metrics']['L1']))
    point=json.loads((ROOT/chosen['path']).read_bytes());audit(point)
    if inverse_leaf_fingerprint(point)!=chosen['fingerprint']:raise ValueError('best integer61 source changed')
    best[61]=point;portfolio=[]
    for row in saved['records']:
        if row['result']['candidate']is None:continue
        point=row.get('polish',{}).get('candidate',row['result']['candidate']);m=point['modulus']
        scout=row.get('polish',{}).get('LP',[])
        norm=scout[-1].get('numeric_norm')if scout and scout[-1].get('full_numeric_cube_feasible')else None
        if norm is not None and norm>=metrics(best[m])['maxQ']:continue
        portfolio.append((norm is None,norm if norm is not None else 0,row['mutation_index'],m,point))
    portfolio.sort(key=lambda r:r[:4]);portfolio=portfolio[:10]
    started=time.monotonic();deadline=started+140
    report=dict(status='targeted_orbit_coefficient_polish_running',source_catalog_sha256=EXPECTED,
        source_orbits_sha256=sha(source),records=[],verified_candidates=[],best_private_by_modulus={},catalog_mutated=False,
        source_incumbent_metrics={str(m):metrics(p)for m,p in best.items()},
        scope='AlreadyEXACTinteger-feasiblesectionsONLY. LPscoutthenboundedintegerimprovementtarget. '
              'Nocapusedtodiscoverfeasibility,numericalscoutskipsNOTproofs,allpositivesintegercubeaudited.')
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for _,norm,index,m,point in portfolio:
            remaining=deadline-time.monotonic()
            if remaining<5:break
            target=metrics(best[m])['maxQ']-1
            if target<1:continue
            result=polish(point,env,seconds=min(16,remaining),coefficient_target=target)
            candidate=result['candidate'];row=dict(modulus=m,mutation_index=index,source_numeric_scout=norm,
                requested_target=target,result=result);report['records'].append(row)
            if shared_leaf_rank(candidate)<shared_leaf_rank(best[m]):
                candidate['verification'],candidate['independent_scalar_audit']=audit(candidate);candidate['metrics']=metrics(candidate)
                path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,candidate)
                item=dict(path=path.relative_to(ROOT).as_posix(),modulus=m,variables=candidate['variables'],
                    fingerprint=inverse_leaf_fingerprint(candidate),metrics=metrics(candidate),independent_admission_STILL_required=True)
                report['verified_candidates'].append(item);best[m]=candidate
            atomic_json(output,report)
            print('TARGETED_ORBIT_POLISH',m,index,target,metrics(candidate)['maxQ'],metrics(best[m])['maxQ'],flush=True)
    for m,point in best.items():
        path=output.parent/f'best{m}.json';atomic_json(path,point)
        report['best_private_by_modulus'][str(m)]=dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
            variables=point['variables'],fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),
            independent_admission_STILL_required=True)
    report.update(status='verified_orbit_frontier_NEEDS_independent_admission',seconds=time.monotonic()-started)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
