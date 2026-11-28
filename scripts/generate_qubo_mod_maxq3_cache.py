#!/usr/bin/env python3
"""Maintain aux-free maxQ<=3 unit leaves without replacing vars-first incumbents.

Existing authoritative catalog rows retain their prior proofs. NEW ternary
wrappers receive independent source and entire-wrapper integer audits before
selection. This is a separate bounded-coefficient tradeoff table, not a claim
that more variables are better under the main catalog's ordering.
"""
import argparse
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache,modular_cache_payload
from scripts.generate_qubo_mod_maxq2_cache import candidate_score,prime_power,unit_leaf_information_bound,_atomic_write
from scripts.generate_ternary_unit_catalog import generate as generate_ternary
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_streaming_leaf import verified_streaming_entry
from scripts.wrap_affine_unit_leaf import compile_wrapped_affine_leaf

DEFAULT_OUTPUT=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ3.json'


def generate(output=DEFAULT_OUTPUT,proof_directory=None):
    candidates={}
    def offer(key,entry,metadata):
        p,k,square=key
        if square or k!=1 or entry[7] or not prime_power(p) or max(map(abs,entry[6]))>3:return
        if entry[0]+entry[1]>3*(p-1).bit_length():return
        candidate=dict(left_basis=entry[2],right_basis=entry[3],coefficients=entry[6],source=metadata['source'])
        rank=candidate_score(candidate)
        if key not in candidates or rank<candidates[key][0]:candidates[key]=(rank,entry,metadata)
    for name in ('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k_maxQ2.json'):
        path=ROOT/'sat_qubo/data'/name
        payload=json.loads(path.read_text(encoding='utf-8'))
        rows={(row['modulus'], -1 if row['relation']=='square' else row['target'],
               row['relation']=='square'):row for row in payload['entries']}
        for key,entry in load_modular_cache(path).items():
            previous=rows[key]
            offer(key,entry,dict(source=f'verified-catalog:{name}',
                original_source=previous.get('source'),
                verification='unchanged authoritative catalog certificate; no new audit claim'))
    ternary=generate_ternary()
    for row in ternary['entries']:
        row=row.get('adapter_ready_alternative',row)
        wrapped=compile_wrapped_affine_leaf(row,independent_source_oracle=True)
        key,entry,audit=verified_streaming_entry(wrapped)
        if set(audit['all_zero_words'])!=set(wrapped['verification']['all_zero_words']):
            raise AssertionError('independent entire-wrapper zeros disagree')
        source=row['source']+'+exact-two-port-adapter'
        offer(key,entry,dict(source=source,verification=wrapped['verification'],
            entire_wrapper_integer_audit=dict(assignments=1<<wrapped['existing_variables'],
                covered_semantics=audit['covered_semantics'],minimum_invalid_energy=audit['minimum_invalid_energy']),
            uniform_recurrence_proved=False))
        if proof_directory is not None:
            wrapped['source']=source
            wrapped['verification']['independent_entire_wrapper_integer_verified']=True
            atomic_json(proof_directory/f"ternary{row['modulus']}_zero_offset_certificate.json",wrapped)
    entries={key:values[1] for key,values in candidates.items()}
    payload=modular_cache_payload(entries)
    payload.update(description='Best registered zero-auxiliary unit-target leaves under literal max|Q|<=3',
        scope=dict(target=1,auxiliary_bits=0,maximum_absolute_coefficient=3,
            density_cap='total_variables <= 3*ceil(log2(modulus))',moduli='primes and prime powers only'),
        optimality_warning='Best among registered verified sources; not a complete radix census or global optimum')
    lines=['# Verified atomic unit leaves, aux=0, literal max|Q|<=3 (generated)',
           '# Separate coefficient-capped tradeoff table; main vars-first catalog unchanged.']
    for row in payload['entries']:
        key=(row['modulus'],1,False);entry=entries[key];n=entry[0]+entry[1];q=entry[6]
        row.update(candidates[key][2])
        row['quality']=dict(total_variables=n,max_abs_coefficient=max(map(abs,q)),
            nonzero_coefficients=sum(v!=0 for v in q),coefficient_l1=sum(map(abs,q)),
            symmetric_radices=sorted(entry[2])==sorted(entry[3]),
            unit_information_lower_bound=unit_leaf_information_bound(key[0]))
        lines.append(f"n={key[0]} k=1 L={entry[2]} R={entry[3]} vars={n} aux=0 "
            f"max|Q|={max(map(abs,q))} nnz={sum(v!=0 for v in q)} L1={sum(map(abs,q))} "
            f"status=best-registered-verified source={row['source']}")
    atomic_json(output,payload);_atomic_write(output.with_suffix('.txt'),'\n'.join(lines)+'\n')
    return payload


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,default=DEFAULT_OUTPUT)
    parser.add_argument('--proof-directory',type=Path)
    args=parser.parse_args();payload=generate(args.output,args.proof_directory)
    print([(r['modulus'],r['quality']['total_variables'],r['quality']['max_abs_coefficient']) for r in payload['entries']])
