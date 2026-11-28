"""Promote the finite solver-free unit729 circuit after independent evidence replay."""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_unit_chart import _unit729_unverified_record,_unit729_coupled_unverified_record,encode_unit729
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,metrics,verify_shared_leaf,inverse_leaf_fingerprint,complement_shared_leaf,residues,shared_leaf_rank)
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output):
    if output.exists():raise ValueError('fresh immutable unit729 promotion required')
    r=json.loads(source.read_bytes());leaf=copy.deepcopy(r['candidate'])
    if(leaf['modulus'],leaf['variables'],leaf['auxiliary_bits'])!=(729,22,0):
        raise ValueError('reviewed compact finite unit729 candidate required')
    raw=(_unit729_coupled_unverified_record if r.get('technology')=='coupled'else _unit729_unverified_record)()
    expected=complement_shared_leaf(raw,leaf['selected_complement_gauge_word'])
    if inverse_leaf_fingerprint(expected)!=inverse_leaf_fingerprint(leaf):
        raise ValueError('finite algebraic compiler does not reproduce this candidate')
    vector=verify_shared_leaf(leaf);scalar=r['scalar']
    if(scalar['status']!='independent_integer_Gray_cube_verified'or scalar['assignments']!=4194304
            or scalar['all_zero_words']!=vector['all_zero_words']or scalar['unit_pairs']!=486
            or scalar['minimum_invalid_energy']!=vector['invalid_semantic_gap']):
        raise ValueError('independent scalar and local vector cube audits disagree')
    expected_maxQ=5 if r.get('technology')=='coupled'else 8
    if len(vector['all_zero_words'])!=648 or metrics(leaf)['maxQ']!=expected_maxQ:
        raise ValueError('finite unit729 circuit cardinality or raw coefficient bound changed')
    zeros=set(vector['all_zero_words'])
    for value in range(729):
        if value%3==0:continue
        b=encode_unit729(value,gauge_word=leaf['selected_complement_gauge_word'])
        if sum(z<<i for i,z in enumerate(b))not in zeros or residues(leaf,b)!=(value,pow(value,-1,729)):
            raise ValueError('solver-free witness encoder failed')
    leaf.update(verification=vector,metrics=metrics(leaf),source_campaign=source.relative_to(ROOT).as_posix(),
        source_campaign_sha256=sha(source),independent_scalar_replay_receipt=output.relative_to(ROOT).as_posix(),
        source_polynomial_restriction_claimed=False,
        maximum_coefficient_minimal_over_complement_gauges_of_this_energy_proved=True,
        invariant_coupler_lower_bound=expected_maxQ,global_coefficient_minimality_proved=False,
        nonunit_target_classes_NOT_covered_by_this_entry=True)
    shared=json.loads(SHARED_CATALOG.read_bytes())
    previous=next((e for e in shared['entries']if e['modulus']==729),None)
    if previous is not None and not shared_leaf_rank(leaf)<shared_leaf_rank(previous):
        raise ValueError('unit729 replacement is not a lexicographic improvement')
    protected=[SHARED_CATALOG.with_name(name)for name in(
        'qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json','qubo_mod_n_eq_k_shared_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt')]
    hashes={p.name:sha(p)for p in protected};before={e['modulus']:inverse_leaf_fingerprint(e)for e in shared['entries']if e['modulus']!=729}
    oldhash=sha(SHARED_CATALOG);backup=output.parent/'catalog_before_constructive729';backup.mkdir(parents=True,exist_ok=False)
    for p in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):shutil.copy2(p,backup/p.name)
    shared['entries']=sorted([*[e for e in shared['entries']if e['modulus']!=729],leaf],key=lambda e:e['modulus'])
    shared.setdefault('subsequent_verified_promotions',[]).append(dict(modulus=729,
        construction='finite_signed_product_and_one_MAJ3_square_product_carry',
        new_metrics=metrics(leaf),variables=22,source_sha256=sha(source),
        receipt=output.relative_to(ROOT).as_posix(),uniform_linear_recurrence_proved=False))
    atomic_json(SHARED_CATALOG,shared);write_shared_summary(shared)
    if before!={e['modulus']:inverse_leaf_fingerprint(e)for e in shared['entries']if e['modulus']!=729}:
        raise ValueError('unrelated shared leaf changed')
    if hashes!={p.name:sha(p)for p in protected}:raise ValueError('protected catalog changed')
    atomic_json(output,dict(status='new_finite_solver_free_unit729_circuit_published',variables=22,
        metrics=metrics(leaf),old_metrics=metrics(previous)if previous else None,
        technology=r.get('technology','separate'),unit_pairs=486,zero_words=648,full_cube_assignments=4194304,
        independent_scalar_report=scalar,local_vector_report=vector,
        finite_compiler_fingerprint_matches=True,all486_witnesses_constructively_replayed=True,
        adapter_costs_included=False,uniform_linear_recurrence_proved=False,
        global_variable_or_coefficient_minimality_proved=False,
        protected_catalog_hashes_unchanged=hashes,old_shared_sha256=oldhash,new_shared_sha256=sha(SHARED_CATALOG),
        source_campaign_sha256=sha(source)))
    print('PUBLISHED new unit729',22,metrics(leaf),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source.resolve(),a.output.resolve())
