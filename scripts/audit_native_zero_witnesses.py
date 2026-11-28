"""Distinguish allowed extra arithmetic zeros from genuine semantic failures."""
from pathlib import Path
from functools import reduce
from math import gcd
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_conditional_parent_ratio import evaluate
from scripts.audit_small_parent_repair_floor import derive
from scripts.polish_streaming_fixed_leaf import atomic_json


def semantic_failure(energy,products,target=1):
    return energy<0 or (energy==0 and any(v!=target for v in products))


def run(recovery,parent,decoder,global_report,output):
    r=json.loads(recovery.read_text());p=json.loads(parent.read_text());d=json.loads(decoder.read_text());g=json.loads(global_report.read_text())
    if(output.exists()or g['recovery_sha256']!=hashlib.sha256(recovery.read_bytes()).hexdigest()
       or r['source_sha256']['kernel']!=d['kernel_sha256']or p['proof_sha256']!=d['source_reference_sha256']
       or r['source_query']!=d['source_query']):raise ValueError('source-bound same-phase native decoder and global witnesses required')
    P=tuple(p['parent_coefficients']);D=d['decoder'];n=d['core_bits'];m=D['modulus'];records=[]
    for case in g['cases']:
        v=case['query']
        if v.get('word')is None:continue
        word=v['word'];Q=tuple(r['records'][case['record_index']]['coefficients']);multiplier=case['parent_multiplier']
        T=tuple(a+multiplier*b for a,b in zip(Q,P));energy=evaluate(T,word,n);pe=evaluate(P,word,n)
        if energy!=v['candidate_energy']or pe!=v['parent_energy']:raise ValueError('oracle energy differs from literal native replay')
        pairs=[];products=[]
        for high in range(1<<d['free_high_bits']):
            full=word|(high<<n)
            values=[(D[side+'_offset']+sum(a*(full>>i&1)for i,a in enumerate(D[side+'_weights'])))%m for side in('left','right')]
            pairs.append(values);products.append(values[0]*values[1]%m)
        valid=all(v==1 for v in products);bad=semantic_failure(energy,products)
        record=dict(record_index=case['record_index'],parent_multiplier=multiplier,word=word,energy=energy,parent_energy=pe,
                    all_free_high_decoded_pairs=pairs,all_free_high_products=products,arithmetic_valid_on_every_free_orbit=valid,
                    genuine_semantic_failure=bad,allowed_extra_zero=energy==0 and valid)
        if bad and evaluate(Q,word,n)<(0 if valid else 1):
            floor=derive(P,Q,word,n,128,0 if valid else 1)
            floor['scope']='Fixed scalar parent-repair pair with the required normalized energy at this arithmetic-labelled word;not other quadratic separators.'
            floor['parent_nonconstant_gcd']=reduce(gcd,P[:-1]);floor['integer_coefficient_family_requires_integer_multiplier']=floor['parent_nonconstant_gcd']==1
            record['normalized_scalar_repair_floor']=floor
        records.append(record)
    result=dict(status='native_global_zero_witnesses_independently_decoded_and_replayed',records=records,
                source_decoder_sha256=hashlib.sha256(decoder.read_bytes()).hexdigest(),source_recovery_sha256=hashlib.sha256(recovery.read_bytes()).hexdigest(),
                source_global_report_sha256=hashlib.sha256(global_report.read_bytes()).hexdigest(),catalog_mutated=False)
    atomic_json(output,result);print(result['status'],[(r['parent_multiplier'],r['energy'],r['all_free_high_products'][0],r['genuine_semantic_failure'])for r in records],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('recovery','parent','decoder','global-report','output'):p.add_argument('--'+name,type=Path,required=True)
    v=p.parse_args();run(v.recovery,v.parent,v.decoder,v.global_report,v.output)
