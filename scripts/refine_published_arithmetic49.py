"""Continue coordinate retirement from the NEW 13-port 49 leaf, then polish.

The earlier beam stopped after reaching <=17 ports, so it did not run this
second retirement on its successful 13-port descendant. Search arithmetic
charts first; only integer whole-cube verified points count as results.
"""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.inverse_witness_groups import census
from compiler.arithmetic_unit_sections import paired_section
from compiler.rational_boolean_coordinates import enumerate_forms,project_wide_numerator
from compiler.complement_witness_mutations import orbit_mutations
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_coefficient_polish import polish
from scripts.arithmetic_lineage_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,shared_leaf_rank,metrics


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh bounded descendant refinement required')
    root=compile_shared_inverse_leaf(49);root['verification'],root['independent_scalar_audit']=audit(root)
    if(root['variables'],metrics(root)['maxQ'])!=(13,59):raise ValueError('explicit new13/Q59 root required')
    groups=census(root);pool={};best=root;started=time.monotonic();deadline=started+210
    report=dict(status='new49_descendant_refinement_running',source_catalog_sha256=EXPECTED,
        native_root=root,source_root_fingerprint=inverse_leaf_fingerprint(root),seeds=[],proposals=[],
        retirement_records=[],polish_records=[],orbit_records=[],verified_candidates=[],catalog_mutated=False,
        scope='NEW13-port49root;allone-wireBoolean-numeratorretirementsfromfourdeterministicsections. '
              'Thenfinitepost-integerfeasibilitypolish/orbitneighborhood. NOTglobalminimumoruniformcompiler.')
    for rule in('verified_zero_section','paired_lex','paired_low_weight','paired_balanced'):
        seed=paired_section(root,groups,rule);report['seeds'].append(dict(id=rule,chart=seed))
        n=seed['variables'];words=seed['mapped_source_zero_words']
        B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
        try:forms=enumerate_forms(B)
        except ValueError as error:
            if 'full-rank exact minor'not in str(error):raise
            report.setdefault('dependent_seeds',[]).append(rule);continue
        for form in forms['forms']:
            for proposal in project_wide_numerator(seed,words,form):
                child=canonical_medium_chart(proposal);key=chart_key(child)
                if key not in pool:pool[key]=dict(seed_id=rule,proposal=proposal,chart=child,chart_id=key)
        report['seeds'][-1]['census_complete']=forms['complete']
        report['seeds'][-1]['Boolean_readout_forms']=len(forms['forms'])
    report['proposals']=list(pool.values());atomic_json(output,report)
    def retain(point,kind):
        nonlocal best
        point['verification'],point['independent_scalar_audit']=audit(point);point['metrics']=metrics(point)
        if shared_leaf_rank(point)<shared_leaf_rank(best):
            path=output.parent/f'private49_{len(report["verified_candidates"])}.json';atomic_json(path,point)
            report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=49,
                variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                kind=kind,independent_admission_STILL_required=True));best=point
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for item in sorted(pool.values(),key=lambda i:(i['chart']['variables'],i['chart_id'])):
            remaining=deadline-time.monotonic()
            if remaining<60:break
            chart=item['chart'];chart.update(new_coordinate_native_parent_fingerprint=inverse_leaf_fingerprint(root),
                arithmetic_coordinate_seed_id=item['seed_id'],arithmetic_coordinate_lineage=[dict(proposal=item['proposal'])])
            result=solve_chart(chart,env,seconds=min(2,remaining),exact_vertex=True)
            report['retirement_records'].append(dict(chart_id=item['chart_id'],result=result))
            if result['candidate']is not None:retain(result['candidate'],'new49_descendant')
        print('NEW49_RETIREMENTS',len(report['retirement_records']),len(pool),best['variables'],flush=True)
        # The earlier experiment polished only its first two feasible charts.
        source=ROOT/'research_results/compact_campaign_20261001/round2472/beams.json';original=json.loads(source.read_bytes())
        for row in original['records']:
            point=row['result'].get('candidate')
            if point is None or row.get('polish')is not None:continue
            if deadline-time.monotonic()<45:break
            result=polish(point,env,seconds=7,coefficient_target=58)
            report['polish_records'].append(dict(chart_id=row['chart_id'],result=result));retain(result['candidate'],'previously_unpolished_13port')
        moves=orbit_mutations(root,maximum_per_orbit=2)
        report['declared_orbit_moves']=len(moves['mutations'])
        polished=0
        for i,move in enumerate(moves['mutations']):
            remaining=deadline-time.monotonic()
            if remaining<1:break
            result=solve_chart(copy.deepcopy(root),env,seconds=min(2,remaining),care=move['care_words'],exact_vertex=True)
            row=dict(index=i,move=move,result=result);report['orbit_records'].append(row)
            if result['candidate']is not None:
                point=result['candidate'];point.update(ancestral_zero_chart_NOT_required=True,
                    complement_witness_orbit_mutation=move,source_polynomial_restriction_claimed=False)
                if deadline-time.monotonic()>9 and polished<3:
                    refined=polish(point,env,seconds=8,coefficient_target=58);row['polish']=refined;point=refined['candidate'];polished+=1
                retain(point,'paired_witness_mutation')
            if i%8==0:atomic_json(output,report)
        report.update(status='new49_refinement_private_gains_NEED_admission'if report['verified_candidates']else
            'new49_finite_refinement_no_verified_gain',seconds=time.monotonic()-started,
            declared_retirement_charts=len(pool),tested_retirement_charts=len(report['retirement_records']),
            all_declared_retirements_tested=len(pool)==len(report['retirement_records']),
            tested_orbit_moves=len(report['orbit_records']),all_declared_orbit_moves_tested=len(moves['mutations'])==len(report['orbit_records']))
    validate_current_catalog();atomic_json(output,report)
    print('NEW49_REFINEMENT_DONE',best['variables'],metrics(best)['maxQ'],len(report['verified_candidates']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
