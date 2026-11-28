"""Publish the21-port carry compression, preserving the22-port Q5 frontier."""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_unit_chart import (
    _unit729_precision21_unverified_record,collective_ternary_precision_cell,encode_unit729_precision21)
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,metrics,verify_shared_leaf,inverse_leaf_fingerprint,complement_shared_leaf,
    residues,shared_leaf_rank,compile_shared_inverse_leaf)
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output):
    if output.exists():raise ValueError('fresh immutable collective729 promotion required')
    r=json.loads(source.read_bytes());leaf=copy.deepcopy(r['candidate'])
    if(leaf['modulus'],leaf['variables'],leaf['auxiliary_bits'])!=(729,21,0):
        raise ValueError('reviewed21-port zero-hidden-auxiliary unit729 candidate required')
    cell=collective_ternary_precision_cell()
    expected=complement_shared_leaf(_unit729_precision21_unverified_record(cell),leaf['selected_complement_gauge_word'])
    if inverse_leaf_fingerprint(expected)!=inverse_leaf_fingerprint(leaf):
        raise ValueError('finite compiler differs from proposed polynomial or affine decoders')
    vector=verify_shared_leaf(leaf);scalar=r['scalar']
    if(scalar['assignments']!=2097152 or scalar['all_zero_words']!=vector['all_zero_words']
            or scalar['unit_pairs']!=486 or scalar['minimum_invalid_energy']!=vector['invalid_semantic_gap']):
        raise ValueError('independent scalar and local vector full-cube oracles disagree')
    if len(vector['all_zero_words'])!=648 or metrics(leaf)['maxQ']!=8 or metrics(leaf)['maxh']!=0:
        raise ValueError('reviewed compact729 metrics changed')
    zeros=set(vector['all_zero_words'])
    for value in range(729):
        if value%3==0:continue
        bits=encode_unit729_precision21(value,cell,gauge_word=leaf['selected_complement_gauge_word'])
        if sum(b<<i for i,b in enumerate(bits))not in zeros or residues(leaf,bits)!=(value,pow(value,-1,729)):
            raise ValueError('solver-free21-port witness encoder failed')
    leaf.update(verification=vector,metrics=metrics(leaf),source_campaign=source.relative_to(ROOT).as_posix(),
        source_campaign_sha256=sha(source),independent_scalar_replay_receipt=output.relative_to(ROOT).as_posix(),
        source_polynomial_restriction_claimed=False,
        maximum_coefficient_minimal_over_complement_gauges_of_this_energy_proved=True,
        invariant_coupler_lower_bound=8,global_coefficient_minimality_proved=False,
        nonunit_target_classes_NOT_covered_by_this_entry=True)
    shared=json.loads(SHARED_CATALOG.read_bytes());previous=next(e for e in shared['entries']if e['modulus']==729)
    if previous['variables']!=22 or metrics(previous)['maxQ']!=5 or not shared_leaf_rank(leaf)<shared_leaf_rank(previous):
        raise ValueError('expected22-port Q5 source and a variable-first improvement')
    old_vector=verify_shared_leaf(previous)
    variant=copy.deepcopy(previous);variant.update(verification=old_vector,metrics=metrics(previous),
        coefficient_frontier_variant=True,selected_by_explicit_coefficient_cap_only=True)
    protected=[SHARED_CATALOG.with_name(name)for name in(
        'qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json','qubo_mod_n_eq_k_shared_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt')]
    hashes={p.name:sha(p)for p in protected}
    before={e['modulus']:inverse_leaf_fingerprint(e)for e in shared['entries']if e['modulus']!=729}
    controllers=copy.deepcopy(shared.get('binary_controller_variants',[]))
    other_variants=copy.deepcopy(shared.get('coefficient_frontier_variants',[]))
    oldhash=sha(SHARED_CATALOG);backup=output.parent/'catalog_before_collective729';backup.mkdir(parents=True,exist_ok=False)
    for p in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):shutil.copy2(p,backup/p.name)
    shared['entries']=[leaf if e['modulus']==729 else e for e in shared['entries']]
    variants={inverse_leaf_fingerprint(e):e for e in other_variants}
    variants[inverse_leaf_fingerprint(variant)]=variant
    shared['coefficient_frontier_variants']=sorted(variants.values(),key=lambda e:(e['modulus'],shared_leaf_rank(e)))
    shared.setdefault('subsequent_verified_promotions',[]).append(dict(modulus=729,
        construction='collective_three_to_two_precision_carry_compression',
        old_metrics=metrics(previous),new_metrics=metrics(leaf),old_variables=22,new_variables=21,
        lower_coefficient_22port_variant_preserved=True,receipt=output.relative_to(ROOT).as_posix(),
        uniform_linear_recurrence_proved=False))
    atomic_json(SHARED_CATALOG,shared);write_shared_summary(shared)
    if before!={e['modulus']:inverse_leaf_fingerprint(e)for e in shared['entries']if e['modulus']!=729}:
        raise ValueError('unrelated primary shared entry changed')
    if controllers!=shared.get('binary_controller_variants',[]):raise ValueError('binary controller variant changed')
    if hashes!={p.name:sha(p)for p in protected}:raise ValueError('protected catalog changed')
    primary=compile_shared_inverse_leaf(729);capped=compile_shared_inverse_leaf(729,coefficient_cap=5)
    if primary['variables']!=21 or capped['variables']!=22 or metrics(capped)['maxQ']!=5:
        raise ValueError('variable-first or explicit-cap API selection failed')
    if inverse_leaf_fingerprint(capped)!=inverse_leaf_fingerprint(previous):raise ValueError('old Q5 point was not exactly preserved')
    atomic_json(output,dict(status='verified21_port_unit729_published_with22_port_Q5_frontier_preserved',
        old_variables=22,new_variables=21,old_metrics=metrics(previous),new_metrics=metrics(leaf),
        independent_scalar=scalar,local_vector=vector,unit_pairs=486,zero_words=648,
        all486_witnesses_constructively_replayed=True,old_Q5_variant_fingerprint=inverse_leaf_fingerprint(previous),
        default_API_variables=21,coefficient_cap5_API_variables=22,
        protected_catalog_hashes_unchanged=hashes,old_shared_sha256=oldhash,new_shared_sha256=sha(SHARED_CATALOG),
        source_campaign_sha256=sha(source),adapter_costs_included=False,uniform_linear_recurrence_proved=False))
    print('PUBLISHED unit729 default21/Q8 and retained cap5 variant22/Q5',metrics(leaf),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source.resolve(),a.output.resolve())
