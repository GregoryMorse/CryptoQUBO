"""Change one complementary pair of unit witnesses, keeping the solved rest."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.complement_witness_mutations import orbit_mutations
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_coefficient_polish import polish
from scripts.coordinate_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh seeded orbit-mutation destination required')
    base=ROOT/'research_results/compact_campaign_20261001'
    first=compile_shared_inverse_leaf(59);source61=json.loads((base/'round2436/minimax.json').read_bytes())['best_private_by_modulus']['61']
    second=json.loads((ROOT/source61['path']).read_bytes());audit(second)
    if inverse_leaf_fingerprint(second)!=source61['fingerprint']:raise ValueError('private61 parent changed')
    floor=json.loads((base/'round2448/fixed_face_floor.json').read_bytes());leverage={}
    for word,weight in zip(floor['exact_farkas']['zero_rows'],floor['exact_farkas']['zero_weights']):
        a=(first['left_offset']+sum(v*(word>>i&1)for i,v in enumerate(first['left_weights'])))%59
        leverage[a]=leverage.get(a,0)+abs(weight)
    parents={59:first,61:second};best=copy.deepcopy(parents);portfolio=[]
    report=dict(status='seeded_complement_witness_mutations_running',source_catalog_sha256=EXPECTED,
        source_parent_fingerprints={str(m):inverse_leaf_fingerprint(p)for m,p in parents.items()},
        neighborhoods={},records=[],verified_candidates=[],catalog_mutated=False,
        scope='OnecomplementaryUNITpairatime;allotherunitwitnesseskept. '
              'UnboundedLPfeasibilitythenEXACTintegerrecoveryBEFOREcoefficientpolish. '
              'FailureONLYthismutatedfixedsection,notANY/globalminimality.')
    for m,p in parents.items():
        neighborhood=orbit_mutations(p,maximum_per_orbit=3,leverage=leverage if m==59 else None)
        report['neighborhoods'][str(m)]=neighborhood
        for i,move in enumerate(neighborhood['mutations']):portfolio.append((i%3,i,m,move))
    portfolio.sort(key=lambda item:(item[0],item[1],item[2]))
    started=time.monotonic();deadline=started+180;polished={59:0,61:0}
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for _,index,m,move in portfolio:
            remaining=deadline-time.monotonic()
            if remaining<.3:break
            chart=copy.deepcopy(parents[m])
            result=solve_chart(chart,env,seconds=min(2,remaining),care=move['care_words'],exact_vertex=True)
            row=dict(modulus=m,mutation_index=index,unit_pair=move['unit_pair'],result=result);report['records'].append(row)
            point=result['candidate']
            if point is not None:
                # Original source zeros are ancestry/preferences, not an
                # obligation for a newly chosen ANY witness section.
                point.update(ancestral_zero_chart_NOT_required=True,ANY_witnesses_selected_by_complement_orbit_mutation=True,
                    complement_witness_orbit_mutation=move,source_polynomial_restriction_claimed=False)
                remaining=deadline-time.monotonic()
                if remaining>=8 and polished[m]<4:
                    refined=polish(point,env,seconds=min(18,remaining));row['polish']=refined;point=refined['candidate'];polished[m]+=1
                if shared_leaf_rank(point)<shared_leaf_rank(best[m]):
                    point['verification'],point['independent_scalar_audit']=audit(point);point['metrics']=metrics(point)
                    path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
                    record=dict(path=path.relative_to(ROOT).as_posix(),modulus=m,variables=point['variables'],
                        fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),independent_admission_STILL_required=True)
                    report['verified_candidates'].append(record);best[m]=point
            if len(report['records'])%8==0 or point is not None:atomic_json(output,report)
            print('ORBIT_MUTATION',m,index,result['status'],metrics(best[m])['maxQ'],flush=True)
    report.update(status='seeded_orbit_private_gains_NEED_admission'if report['verified_candidates']else
        'seeded_orbit_finite_sections_checked_no_verified_gain',seconds=time.monotonic()-started,
        declared_mutations=len(portfolio),tested_mutations=len(report['records']),
        all_declared_mutations_tested=len(report['records'])==len(portfolio),
        best_private_by_modulus={str(m):dict(fingerprint=inverse_leaf_fingerprint(p),metrics=metrics(p))for m,p in best.items()})
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
