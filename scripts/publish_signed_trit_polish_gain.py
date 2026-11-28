"""Promote a polished mod243 separator without claiming the old energy identity."""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank)
from sat_qubo.ternary_unit_chart import midpoint_unit243_leaf,encode_unit243
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output):
    if output.exists():raise ValueError('fresh immutable polish promotion receipt required')
    r=json.loads(source.read_bytes());shared=json.loads(SHARED_CATALOG.read_bytes())
    old=next(e for e in shared['entries']if e['modulus']==243)
    if inverse_leaf_fingerprint(old)!=inverse_leaf_fingerprint(r['source_record']):
        raise ValueError('polish is not bound to the currently published source')
    candidate=copy.deepcopy(r['best_certificate'])
    if candidate['modulus']!=243:raise ValueError('reviewed finite mod243 candidate required')
    for field in('variables','auxiliary_bits','left_offset','left_weights','right_offset','right_weights'):
        if candidate[field]!=r['source_record'][field]:raise ValueError('polish changed decoder geometry')
    scalar,vector=independent_check(candidate)
    circuit=midpoint_unit243_leaf();same_zero_relation=(
        vector['all_zero_words']==circuit['verification']['all_zero_words'])
    if not same_zero_relation:raise ValueError('this finite promotion requires the complete declared circuit zero relation')
    zeros=set(vector['all_zero_words'])
    for value in range(243):
        if value%3 and sum(b<<i for i,b in enumerate(encode_unit243(value)))not in zeros:
            raise ValueError('solver-free witness encoder is not preserved')
    if not shared_leaf_rank(candidate)<shared_leaf_rank(old):raise ValueError('not a coefficient-first catalog improvement')
    # The decoder/witness DAG survives exactly; its original positive-cell
    # ENERGY decomposition does not survive arbitrary coefficient polishing.
    source_program={}
    for name in('product_cell_ports','carry_cell_ports','shared_prefix_ports',
            'prefix_residual_nonnegative_assignments_checked','constructive_gate_counts',
            'energy_free_high_input_ports','circuit_and_cell_coordinates_are_before_selected_complement'):
        if name in candidate:source_program[name]=candidate.pop(name)
    candidate.update(source_finite_circuit_program=source_program,
        construction_type='LP_reweighted_finite_signed_trit_inverse_circuit',
        energy_is_NOT_claimed_to_be_the_source_cell_sum=True,
        entire_source_circuit_zero_relation_preserved=True,
        source_polynomial_restriction_claimed=False,
        source_campaign=source.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(source),
        independent_scalar_replay_receipt=output.relative_to(ROOT).as_posix(),
        verification=vector,metrics=metrics(candidate))
    candidate.pop('construction_module',None)
    protected=[SHARED_CATALOG.with_name(name)for name in(
        'qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt',
        'qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json','qubo_mod_n_eq_k_shared_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt')]
    hashes={p.name:sha(p)for p in protected};oldhash=sha(SHARED_CATALOG)
    before={e['modulus']:inverse_leaf_fingerprint(e)for e in shared['entries']if e['modulus']!=243}
    backup=output.parent/'catalog_before_signed_trit_polish';backup.mkdir(parents=True,exist_ok=False)
    for p in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):shutil.copy2(p,backup/p.name)
    shared['entries']=[candidate if e['modulus']==243 else e for e in shared['entries']]
    shared.setdefault('subsequent_verified_promotions',[]).append(dict(modulus=243,
        construction='known_feasible_circuit_LP_coefficient_polish',
        old_metrics=metrics(old),new_metrics=metrics(candidate),
        source_sha256=sha(source),receipt=output.relative_to(ROOT).as_posix()))
    atomic_json(SHARED_CATALOG,shared);write_shared_summary(shared)
    if before!={e['modulus']:inverse_leaf_fingerprint(e)for e in shared['entries']if e['modulus']!=243}:
        raise ValueError('unrelated shared entries changed')
    if hashes!={p.name:sha(p)for p in protected}:raise ValueError('protected catalog changed')
    atomic_json(output,dict(status='exact_Q3_finite_unit243_polish_published',
        old_metrics=metrics(old),new_metrics=metrics(candidate),variables=candidate['variables'],
        independent_scalar=scalar,independent_vector=vector,
        entire_216_word_source_circuit_relation_preserved=same_zero_relation,
        solver_free_witness_encoder_preserved=True,old_energy_decomposition_NOT_claimed=True,
        global_maxQ_optimality_NOT_claimed=True,uniform_linear_recurrence_NOT_proved=True,
        modular_adapter_costs_included=False,source_campaign_sha256=sha(source),
        old_shared_sha256=oldhash,new_shared_sha256=sha(SHARED_CATALOG),
        protected_catalog_hashes_unchanged=hashes))
    print('PUBLISHED mod243 LP polish',metrics(old),'->',metrics(candidate),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source.resolve(),a.output.resolve())
