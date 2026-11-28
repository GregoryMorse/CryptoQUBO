"""Independently replay and publish the finite five-gate mod243 constructor.

Only the shared-decoder catalog is changed. Counts exclude binary adapters;
the new finite construction is NOT an arbitrary-exponent linear recurrence.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import json
import shutil
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank,residues,
    complement_shared_leaf)
from sat_qubo.ternary_unit_chart import (
    midpoint_unit243_leaf,encode_unit243,signed_trit_product_cell)
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run(output):
    if output.exists():raise ValueError('fresh immutable promotion receipt required')
    shared=json.loads(SHARED_CATALOG.read_bytes())
    previous=next(e for e in shared['entries']if e['modulus']==243)
    candidate=midpoint_unit243_leaf()
    scalar,vector=independent_check(candidate)
    raw=midpoint_unit243_leaf(gauge=False)
    if inverse_leaf_fingerprint(complement_shared_leaf(raw,4096))!=inverse_leaf_fingerprint(candidate):
        raise ValueError('declared circuit complement gauge does not reproduce the published energy and decoders')
    zeros=set(vector['all_zero_words']);witnesses=set()
    for value in range(243):
        if value%3==0:continue
        bits=encode_unit243(value);word=sum(b<<i for i,b in enumerate(bits))
        if word not in zeros or residues(candidate,bits)!=(value,pow(value,-1,243)):
            raise ValueError('finite solver-free witness encoder failed')
        witnesses.add(word)
    if len(witnesses)!=162:raise ValueError('finite witness encoder lost unit coverage')
    if not shared_leaf_rank(candidate)<shared_leaf_rank(previous):
        raise ValueError('finite circuit is not a catalog improvement')
    candidate.update(verification=vector,metrics=metrics(candidate),
        independent_scalar_replay_receipt=output.relative_to(ROOT).as_posix(),
        source_polynomial_restriction_claimed=False,
        construction_module='sat_qubo.ternary_unit_chart.midpoint_unit243_leaf',
        witness_encoder='sat_qubo.ternary_unit_chart.encode_unit243')
    protected=[SHARED_CATALOG.with_name(name)for name in(
        'qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt',
        'qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json','qubo_mod_n_eq_k_shared_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt')]
    hashes={p.name:sha(p)for p in protected};oldhash=sha(SHARED_CATALOG)
    before={e['modulus']:inverse_leaf_fingerprint(e)for e in shared['entries']if e['modulus']!=243}
    backup=output.parent/'catalog_before_signed_trit_program'
    backup.mkdir(parents=True,exist_ok=False)
    for p in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):shutil.copy2(p,backup/p.name)
    shared['entries']=[candidate if e['modulus']==243 else e for e in shared['entries']]
    shared.setdefault('subsequent_verified_promotions',[]).append(dict(
        modulus=243,construction='finite_four_MAJ5_one_MAJ3_signed_product_circuit',
        old_metrics=metrics(previous),new_metrics=metrics(candidate),
        old_fingerprint=inverse_leaf_fingerprint(previous),new_fingerprint=inverse_leaf_fingerprint(candidate),
        receipt=output.relative_to(ROOT).as_posix(),uniform_linear_compiler_proved=False))
    atomic_json(SHARED_CATALOG,shared);write_shared_summary(shared)
    after=json.loads(SHARED_CATALOG.read_bytes())
    if before!={e['modulus']:inverse_leaf_fingerprint(e)for e in after['entries']if e['modulus']!=243}:
        raise ValueError('unrelated shared entries changed')
    if hashes!={p.name:sha(p)for p in protected}:raise ValueError('protected catalog changed')
    atomic_json(output,dict(status='independently_verified_finite_signed_trit_circuit243_published',
        old_metrics=metrics(previous),new_metrics=metrics(candidate),variables=14,
        old_zero_words=len(previous['verification']['all_zero_words']),new_zero_words=len(zeros),
        unit_pairs=162,solver_free_witnesses_constructed=162,
        independent_scalar=scalar,independent_vector=vector,
        signed_trit_product_cell=signed_trit_product_cell(),
        complement_gauge_polynomial_and_decoder_identity_verified=True,
        old_shared_sha256=oldhash,new_shared_sha256=sha(SHARED_CATALOG),
        protected_catalog_hashes_unchanged=hashes,unrelated_shared_entries_unchanged=True,
        modular_adapter_costs_included=False,allwidth_compiler_proved=False))
    print('PUBLISHED mod243',metrics(previous),'->',metrics(candidate),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output.resolve())
